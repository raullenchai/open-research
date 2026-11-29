#!/usr/bin/env python3
"""SHA-256 v4 (next-gen algebraic) Boolean circuit generator and vector verifier.

New verified algebraic optimizations beyond v3:
1. Unit-shifted T1 with free +1 absorption into BOTH e_{t+1} = d_t + T1' + 1 = ~(~d_t + ~T1')
   (31 ANDs) and a_{t+1} = T1' + Sigma0 + Maj + 1 (61 ANDs), plus free +1 in T1's final CPA.
2. W_62 and W_63 7-operand carry-save fusion directly into T1_62 and T1_63 (neither word
   feeds sigma0, sigma1, or any later schedule word).
3. Fixed-IV Round-0 T1_0 bypass: compute e_1 = W_0 + c_e1 and a_1 = W_0 + c_a1 directly (-27 ANDs).
4. Fixed-IV Round-63 T1_63 + IV_4 constant-shift absorption (-24 ANDs sequentially).
5. Fixed-IV Rounds 1-3 constant-bit extraction (from partially constant Ch_1/Maj_1 and IV h/d)
   and d_t constant-shift absorption.
"""
from __future__ import annotations
import argparse
import gzip
import hashlib
import json
import random
from pathlib import Path
import sha256_opt as s
import sha256_verify as independent

M = s.MASK
DEST = s.ROOT / 'reports/track-a/sha256-v4'
ROOT = Path(__file__).resolve().parents[1]
MECHANISMS = ('unit_shift', 'w6263', 'r0_bypass', 'r63_iv4', 'const_extract')
METRIC_KEYS = ('AND', 'XOR', 'XNOR', 'NOT', 'Gates', 'AND-depth', 'Gate-depth')


def add_plus1(d, a, b):
    """Exact (a + b + 1) mod 2^32 in 31 ANDs (0 extra ANDs)."""
    return [x ^ 1 for x in d.add([[x ^ 1 for x in a], [x ^ 1 for x in b]], 'ripple', dickson=False)]


def add3_plus1(d, a, b, c):
    """Exact (a + b + c + 1) mod 2^32 in 61 ANDs (0 extra ANDs when r1[0]==0)."""
    r0, r1 = d.rails([a, b, c])
    if r1[0] == 0:
        return d.add([r0, [1] + r1[1:]], 'ripple', dickson=False)
    return d.add([a, b, c, s.word(1)], 'ripple', dickson=False)


def split_const_bits(ws):
    """Extract constant words and constant 1-bits from partially-constant words."""
    const = 0
    var_ws = []
    for w in ws:
        if all(x < 2 for x in w):
            const = (const + sum(x << i for i, x in enumerate(w))) & M
        else:
            nw = []
            for i, x in enumerate(w):
                if x == 1:
                    const = (const + (1 << i)) & M
                    nw.append(0)
                else:
                    nw.append(x)
            if any(x != 0 for x in nw):
                var_ws.append(nw)
    return var_ws, const


def best_add_const(d, ws, k_const, cutoff, const_extract=True, unit_shift=True):
    """Heuristic low-AND adder menu for (sum(ws) + k_const) mod 2^32."""
    if const_extract:
        var_ws, extra_c = split_const_bits(ws)
    else:
        var_ws, extra_c = ws, 0
    k = (k_const + extra_c) & M
    if not var_ws:
        return s.word(k)
    if k == 0:
        return d.add(var_ws, 'ripple', dickson=False)
    if len(var_ws) == 1:
        return d.add([var_ws[0], s.word(k)], 'ripple', dickson=False)

    n_ops = len(var_ws)
    cands = []
    for neg in (0, 1):
        ops = [[x ^ neg for x in ww] for ww in var_ws]
        k_base = ((n_ops - 1 - k) if neg else k) & M
        tt = d.add(ops + ([s.word(k_base)] if k_base else []), 'ripple', dickson=False)
        if neg:
            tt = [x ^ 1 for x in tt]
        cands.append(tt)
        for inj2 in ((0, 1) if unit_shift else (0,)):
            kk = (k_base - inj2) & M
            r0, r1 = d.rails(ops)
            r1k = d.add([r1, s.word(kk)], 'ripple', dickson=False) if kk else r1
            tt = add_plus1(d, r0, r1k) if inj2 else d.add([r0, r1k], 'ripple', dickson=False)
            if neg:
                tt = [x ^ 1 for x in tt]
            cands.append(tt)
            if not const_extract:
                continue
            r0k = d.add([r0, s.word(kk)], 'ripple', dickson=False) if kk else r0
            tt2 = add_plus1(d, r0k, r1) if inj2 else d.add([r0k, r1], 'ripple', dickson=False)
            if neg:
                tt2 = [x ^ 1 for x in tt2]
            cands.append(tt2)

    def key(tt):
        cone = d.cone(tt, cutoff)
        return (
            sum(d.nodes[n][0] == 'AND' for n in cone),
            max(d.ad[x // 2] for x in tt),
            len(cone),
            max(d.gd[x // 2] for x in tt),
        )

    return min(cands, key=key)


def build_v4(variable: bool = False, unit_shift: bool = True, w6263: bool = True,
             r0_bypass: bool = True, r63_iv4: bool = True, const_extract: bool = True):
    """Build the archived v4 circuit, or an explicit mechanism ablation.

    All-off is v4-base, not archived v3. const_extract preserves the historical
    bundle: bit extraction, d shifts, sum-rail constant injection, and the
    expanded final Fixed-IV adder menu. Its menu also affects Variable-IV.
    Polarity optimization and the (AND, AD, nodes, GD) policy are always on.
    """
    def add_const(d, ws, k, cutoff):
        return best_add_const(d, ws, k, cutoff, const_extract, unit_shift)

    def final_add(d, ws, k, cutoff):
        if const_extract:
            return add_const(d, ws, k, cutoff)
        return d.add(ws + ([s.word(k)] if k else []), 'ripple', dickson=False)

    names = ([f'iv{i}' for i in range(1, 257)] if variable else []) + [f'x{i}' for i in range(1, 513)]
    d = s.DAG(names)
    inp = [2 * (i + 1) for i in range(len(names))]
    initial = [inp[32 * i:32 * i + 32] for i in range(8)] if variable else [s.word(x) for x in s.IV]
    msg = inp[256:] if variable else inp
    w = [msg[32 * i:32 * i + 32] for i in range(16)]
    w_ops = {}
    for t in range(16, 64):
        d.component = 'sigma0'
        small0 = s.sigma(d, w[t - 15], (7, 18), 3)
        d.component = 'sigma1'
        small1 = s.sigma(d, w[t - 2], (17, 19), 10)
        if w6263 and t in (62, 63):
            w_ops[t] = [w[t - 16], small0, w[t - 7], small1]
            w.append(None)
        else:
            d.component = 'W adders'
            w.append(d.add([w[t - 16], small0, w[t - 7], small1], 'ripple', dickson=False))

    a, b, c, dd, e, f, g, h = initial
    fused = {}
    for t in range(64):
        d.component = 'Sigma1'
        s1 = s.sigma(d, e, (6, 11, 25))
        d.component = 'Ch'
        ch = [d.ch(x, y, z) for x, y, z in zip(e, f, g)]
        d.component = 'Sigma0'
        s0 = s.sigma(d, a, (2, 13, 22))
        d.component = 'Maj'
        maj = [d.maj(x, y, z) for x, y, z in zip(a, b, c)]

        if r0_bypass and not variable and t == 0:
            d.component = 'T2 + T1 fused adders'
            _, c_t1 = split_const_bits([h, s1, ch])
            c_t1 = (c_t1 + s.K[0]) & M
            _, c_dd = split_const_bits([dd])
            _, c_t2 = split_const_bits([s0, maj])
            newe = d.add([w[0], s.word((c_dd + c_t1) & M)], 'ripple', dickson=False)
            newa = d.add([w[0], s.word((c_t2 + c_t1) & M)], 'ripple', dickson=False)
            a, b, c, dd, e, f, g, h = newa, a, b, c, newe, e, f, g
            continue

        base_ops = [h, s1, ch] + (w_ops[t] if t in w_ops else [w[t]])
        dd_is_const = all(x < 2 for x in dd)
        dd_val = sum(x << i for i, x in enumerate(dd)) if dd_is_const else None

        ext_choices = [0, 1] if unit_shift else [0]
        if const_extract and not variable and dd_is_const:
            ext_choices.append((-dd_val) & M)
        if r63_iv4 and not variable and t == 63:
            ext_choices.extend([(-s.IV[4]) & M, (-s.IV[0]) & M, (1 - s.IV[4]) & M, (1 - s.IV[0]) & M])

        cutoff = len(d.nodes)
        best = None
        for ext in ext_choices:
            d.component = 'T1 adders'
            k_eff = (s.K[t] - ext) & M
            tt = add_const(d, base_ops, k_eff, cutoff)
            if t == 63:
                d.component = 'feed-forward fused'
                if not variable:
                    c4 = (ext + s.IV[4]) & M
                    c0 = (ext + s.IV[0]) & M
                    o4 = add_plus1(d, tt, dd) if c4 == 1 else final_add(d, [tt, dd], c4, cutoff)
                    o0 = add3_plus1(d, tt, s0, maj) if c0 == 1 else final_add(d, [tt, s0, maj], c0, cutoff)
                else:
                    if ext == 0:
                        o4 = d.add([tt, dd, initial[4]], 'ripple', dickson=False)
                        o0 = d.add([tt, s0, maj, initial[0]], 'ripple', dickson=False)
                    else:
                        o4 = add3_plus1(d, tt, dd, initial[4])
                        r0a, r1a = d.rails([tt, s0, maj, initial[0]])
                        o0 = add_plus1(d, r0a, r1a)
                cone = d.cone(o4 + o0, cutoff)
                score = (
                    sum(d.nodes[n][0] == 'AND' for n in cone),
                    max(d.ad[x // 2] for x in o4 + o0),
                    len(cone),
                    max(d.gd[x // 2] for x in o4 + o0),
                )
                if best is None or score < best[0]:
                    best = (score, o0, o4)
            else:
                if ext == 0:
                    d.component = 'd + T1 adders'
                    newe = d.add([tt, dd], 'ripple', dickson=False)
                    d.component = 'T2 + T1 fused adders'
                    newa = add_const(d, [tt, s0, maj], 0, cutoff)
                elif ext == 1:
                    d.component = 'd + T1 adders'
                    newe = add_plus1(d, tt, dd)
                    d.component = 'T2 + T1 fused adders'
                    newa = (add3_plus1(d, tt, s0, maj)
                            if not const_extract or not any(all(x < 2 for x in ww) for ww in (s0, maj))
                            else add_const(d, [tt, s0, maj], 1, cutoff))
                else:
                    d.component = 'd + T1 adders'
                    newe = tt
                    d.component = 'T2 + T1 fused adders'
                    newa = add_const(d, [tt, s0, maj], ext, cutoff)
                cone = d.cone(newe + newa, cutoff)
                score = (
                    sum(d.nodes[n][0] == 'AND' for n in cone),
                    max(d.ad[x // 2] for x in newe + newa),
                    len(cone),
                    max(d.gd[x // 2] for x in newe + newa),
                )
                if best is None or score < best[0]:
                    best = (score, newa, newe)

        _, newa, newe = best
        if t == 63:
            fused[0] = newa
            fused[4] = newe
        a, b, c, dd, e, f, g, h = newa, a, b, c, newe, e, f, g

    state = [a, b, c, dd, e, f, g, h]
    d.component = 'feed-forward adders'
    outputs = [fused[i] if i in fused else d.add([initial[i], state[i]], 'ripple', dickson=False) for i in range(8)]
    roots = [x for w0 in outputs for x in w0]
    roots = [roots[i] for i in s.OUTPUT_ORDER[variable]]
    d, roots = d.optimize_polarity(roots)
    assert len({x // 2 for x in roots}) == 256
    assert all(x // 2 > len(d.names) for x in roots)
    return d.export(roots, s.KINDS[variable], 'ripple-v4-nextgen')


def verify_ablation_text(text, variable):
    """Independently parse/evaluate 256 reproducible vectors, with no SAT.

    Fixed-IV uses one-block padded messages so hashlib is a direct oracle.
    Variable-IV uses arbitrary blocks/IVs and the independent compression
    implementation (hashlib does not expose an arbitrary-IV compression API).
    """
    seed = 0x5A2562026 + int(variable)
    rng = random.Random(seed)
    inputs, outputs = [], []
    corpus = bytearray()
    for i in range(256):
        message = rng.randbytes(i % 56)
        padded = independent.padded(message)
        digest_words = independent.compression(padded, independent.IV)
        assert b''.join(w.to_bytes(4, 'big') for w in digest_words) == hashlib.sha256(message).digest()
        block = rng.randbytes(64) if variable else padded
        iv = tuple(rng.getrandbits(32) for _ in range(8)) if variable else independent.IV
        expected = independent.compression(block, iv) if variable else digest_words
        # A second scalar compression implementation cross-checks every vector.
        assert list(s.compress(block, iv)) == expected
        inputs.append(list(iv if variable else ()) +
                      [int.from_bytes(block[j:j+4], 'big') for j in range(0, 64, 4)])
        outputs.append(expected)
        corpus.extend(b''.join(w.to_bytes(4, 'big') for w in iv) + block)
    parsed = s.verifier.parse_text(text)
    expected_bits = s.pack_words(outputs)
    values = parsed.evaluate(s.pack_words(inputs), (1 << 256) - 1)
    assert [values[w] for w in parsed.outputs] == [expected_bits[i] for i in s.OUTPUT_ORDER[variable]]
    return dict(status='PASS', vectors=256, seed=seed,
                corpus_sha256=hashlib.sha256(corpus).hexdigest(),
                oracle='sha256_verify.compression + sha256_opt.compress' if variable else 'hashlib.sha256',
                compression_hashlib_cross_checks=256), independent.raw_metrics(text, parsed.inputs)


def check_archive(text, variable):
    directory = ROOT / 'circuits/track8_sha256'
    short = 'sha256_var768_a22246' if variable else 'sha256_fixed512_a21776'
    path = directory / (short + '.slp.gz')
    if not path.exists():
        matches = sorted(directory.glob(f'{s.KINDS[variable]}-ripple-v4-nextgen-*.slp.gz'))
        if len(matches) != 1:
            raise RuntimeError(f'Expected one archived circuit for {short}: {matches}')
        path = matches[0]
    assert gzip.decompress(path.read_bytes()) == text.encode(), f'Archive mismatch: {path}'
    return dict(file=str(path.relative_to(ROOT)), slp_byte_for_byte='PASS',
                sha256=hashlib.sha256(text.encode()).hexdigest())


def run_ablation():
    # Immutable regression expectations from the pre-v7 report, in METRIC_KEYS order.
    expected = [
        (21902, 67715, 21689, 160, 111466, 1604, 5075),
        (21870, 67626, 21756, 140, 111392, 1604, 5073),
        (21864, 67617, 21763, 140, 111384, 1604, 5073),
        (21837, 67585, 21758, 112, 111292, 1604, 5069),
        (21813, 67605, 21717, 109, 111244, 1604, 5068),
        (21776, 67118, 22220, 94, 111208, 1604, 5104),
        (22270, 70435, 21638, 93, 114436, 1607, 5198),
        (22252, 70480, 21577, 78, 114387, 1607, 5198),
        (22246, 70487, 21566, 78, 114377, 1607, 5198),
        (22246, 70487, 21566, 78, 114377, 1607, 5198),
        (22246, 70487, 21566, 78, 114377, 1607, 5198),
        (22246, 70077, 21976, 77, 114376, 1607, 5165),
    ]
    generator_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    rows, supplementary, archives = [], [], []
    steps = ('v4_base', '+unit_shift', '+w62_63', '+r0_bypass', '+r63_iv4', '+const_extract (full v4)')
    for variable in (False, True):
        previous = None
        for n, step in enumerate(steps):
            flags = {name: i < n for i, name in enumerate(MECHANISMS)}
            circ = build_v4(variable, **flags)
            metrics = circ.metrics()
            assert tuple(metrics[k] for k in METRIC_KEYS) == expected[6 * int(variable) + n], (variable, step, metrics)
            text = s.slp(circ)
            verification, raw_metrics = verify_ablation_text(text, variable)
            assert metrics == raw_metrics == s.independent_metrics(circ)
            delta = {k: metrics[k] - previous[k] if previous else 0 for k in METRIC_KEYS}
            row = dict(variable=variable, step=step, mechanisms=flags, metrics=metrics,
                       delta_and=delta['AND'], incremental_deltas=delta,
                       slp_sha256=hashlib.sha256(text.encode()).hexdigest(),
                       generator_sha256=generator_sha256, verification=verification)
            (supplementary if variable and n > 2 else rows).append(row)
            previous = metrics
            if n == 5:
                archives.append(check_archive(text, variable))
            print(f'PASS {s.KINDS[variable]} {step}: {metrics}', flush=True)
    report = dict(
        schema_version=7, generator_sha256=generator_sha256,
        dependency_sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in (Path(s.__file__), Path(independent.__file__), Path(s.verifier.__file__))},
        metric_order=list(METRIC_KEYS),
        attribution_notes=[
            'Rows contain six sequential Fixed-IV and three sequential Variable-IV mechanism ablations; deltas are order-dependent, not standalone savings.',
            'Supplementary Variable-IV rows preserve every historical row: r0_bypass and r63_iv4 are no-ops, but const_extract expands the adder menu and changes XOR/XNOR/NOT/depth even with zero AND delta.',
            'const_extract bundles partial constant-bit extraction, constant-d shifts, sum-rail constant injection, and the expanded Fixed-IV final adder menu; its savings cannot be attributed to bit extraction alone.',
            'All rows use polarity optimization. Gates counts all AND, XOR, XNOR and NOT instructions. Hashes and archive equality cover exact uncompressed UTF-8 SLP bytes, including headers and final newline.',
            'Vector checks are reproducible evidence, not an exhaustive equivalence proof; no SAT is used.',
        ],
        v3_to_v4_base_reconciliation=dict(
            explanation='The historical v3_base label was incorrect: all-off is a separately rebuilt v4-base. Archived v3 uses (AND, nodes, AD); v4-base uses (AND, AD, nodes, GD) and polarity optimization. These are baseline construction/export differences, not savings from the five switches. The net changes below reconcile the archived counts; they do not isolate policy and polarity contributions.',
            archived_v3_policy=['AND', 'nodes', 'AD'],
            v4_base_policy=['AND', 'AD', 'nodes', 'GD'],
            v4_base_polarity_optimization=True,
            fixed=dict(archived_v3=dict(AND=21899, Gates=111790),
                       v4_base=dict(AND=21902, Gates=111466), delta=dict(AND=3, Gates=-324)),
            variable=dict(archived_v3=dict(AND=22270, Gates=114782),
                          v4_base=dict(AND=22270, Gates=114436), delta=dict(AND=0, Gates=-346))),
        rows=rows, supplementary_variable_rows=supplementary, archive_comparisons=archives)
    path = ROOT / 'reports/v4_ablation.json'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2) + '\n')
    print(f'PASS all historical metrics, vectors and archived SLP bytes -> {path}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in MECHANISMS:
        parser.add_argument('--no-' + name.replace('_', '-'), dest=name,
                            action='store_false', help=f'Disable {name}')
    parser.add_argument('--ablation', action='store_true', help='Verify and regenerate the complete deterministic ablation report')
    args = parser.parse_args()
    flags = {name: getattr(args, name) for name in MECHANISMS}
    if args.ablation:
        if not all(flags.values()):
            parser.error('--ablation runs the complete matrix; do not combine it with --no-* flags')
        run_ablation()
        return
    DEST.mkdir(parents=True, exist_ok=True)
    saved = []
    for v in (0, 1):
        circ = build_v4(v, **flags)
        m = s.independent_metrics(circ)
        assert m == circ.metrics()
        tests = s.batches(s.vectors(v), v)
        s.check_vectors(circ, tests)
        slp_text = s.slp(circ)
        path = DEST / f'{circ.name}.slp.gz'
        with gzip.GzipFile(path, 'wb', mtime=0) as f:
            f.write(slp_text.encode())
        # Independent parse & verify
        ins, want, n = independent.make_vectors(v)
        parsed = s.verifier.parse_text(gzip.decompress(path.read_bytes()).decode())
        vals = parsed.evaluate(ins, (1 << n) - 1)
        assert [vals[w] for w in parsed.outputs] == want
        assert independent.raw_metrics(slp_text, parsed.inputs) == m
        saved.append(dict(kind=s.KINDS[v], file=str(path), sha256=hashlib.sha256(slp_text.encode()).hexdigest(), metrics=m))
        print(f'PASS {s.KINDS[v]}: {m} -> {path.name}', flush=True)
    (DEST / 'summary.json').write_text(json.dumps(saved, indent=2) + '\n')


if __name__ == '__main__':
    main()
