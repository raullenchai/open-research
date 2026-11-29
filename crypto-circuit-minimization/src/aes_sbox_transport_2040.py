#!/usr/bin/env python3
"""Transport forward or inverse NIST AES circuits to the forward AES S-box.

Screen both cone synthesizers for all 2,040 scalar/Frobenius embeddings.
Polish top-six gates and top-three depth independently for each source.
Every saved circuit is verified as forward AES, constant-free, exact (AND, AD).
Run: python3 -B aes_sbox_transport_2040.py
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import aes_invsbox_2040 as transport
import verifier

ca, ar = transport.ca, transport.ar
ROOT = Path(__file__).resolve().parent
DEFAULT_TAGS = (
    'a47-ad3-g186-gd22-xx139-7', 'a47-ad3-g225-gd15-xx178-4',
    'a46-ad3-g250-gd15-xx204-4', 'a35-ad3-g139-gd27-xx104-38',
)


def default_sources():
    paths = [ca.SOURCES/f'aes-sbox-{tag}.circ.txt' for tag in DEFAULT_TAGS]
    for tag in ('a39-ad4-g125', 'a48-ad4-g139'):
        matches = sorted((ca.SOURCES.parent/'aes-invsbox').glob(f'aes-invsbox-{tag}*.circ.txt'))
        if len(matches) != 1:
            raise ValueError(f'Expected one source for {tag}, found {matches}')
        paths.extend(matches)
    return paths


def independent_algebra():
    """Independent polynomial arithmetic, with no transport field helpers.

    AES modulus is x^8+x^4+x^3+x+1. Also validate the forward reference
    table from inversion and the bitwise AES affine formula.
    """
    def mul(a, b):
        product = 0
        for bit in range(8):
            if (b >> bit) & 1:
                product ^= a << bit
        for bit in range(14, 7, -1):
            if (product >> bit) & 1:
                product ^= 0x11b << (bit-8)
        return product

    def power(a, n):
        result = 1
        while n:
            if n & 1:
                result = mul(result, a)
            a = mul(a, a)
            n >>= 1
        return result

    inverse = [power(x, 254) for x in range(256)]
    frobenius = [[power(x, 1 << k) for x in range(256)] for k in range(8)]
    for x, y in enumerate(inverse):
        affine = y ^ 0x63
        for shift in range(1, 5):
            affine ^= ((y << shift) | (y >> (8-shift))) & 255
        if affine != verifier.SBOX[x]:
            raise ValueError(f'Independent AES formula mismatch at {x}')
    checked = 0
    for k in range(8):
        for c in range(1, 256):
            for z in range(256):
                value = frobenius[-k % 8][mul(c, inverse[mul(c, frobenius[k][z])])]
                if value != inverse[z]:
                    raise ValueError(f'Field identity failed: {c=}, {k=}, {z=}')
                checked += 1
    return dict(status='PASS', pairs=checked, forward_table_inputs=256)


def audit(circuit, category=None, kind='sbox'):
    proof = verifier.verify(circuit, kind)
    metrics = circuit.metrics()
    const_uses = sum(a in ('0', '1') for g in circuit.gates for a in g.args)
    if category is not None:
        if const_uses != 0:
            raise ValueError(f'Literal constant operands: {const_uses}')
        if (metrics['AND'], metrics['AND-depth']) != tuple(category):
            raise ValueError(f'Nonlinear category changed: {metrics}')
    return dict(metrics=metrics, verification=proof, const_uses=const_uses)


def file_record(path, category=None, kind='sbox'):
    return dict(audit(verifier.parse(path), category, kind), file=str(path.resolve()),
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def point(record):
    return record['metrics']['Gates'], record['metrics']['Gate-depth']


def dominates(x, y):
    return all(a <= b for a, b in zip(x, y)) and x != y


def comparison(record, references):
    p = point(record)
    return dict(min_gates_improvement=min(point(r)[0] for r in references)-p[0],
                dominates=[r['file'] for r in references if dominates(p, point(r))],
                dominated_by=[r['file'] for r in references if dominates(point(r), p)],
                equal_to=[r['file'] for r in references if point(r) == p])


def is_winner(comp):
    return comp['min_gates_improvement'] > 0 or bool(comp['dominates'])


def init_worker(source, embeddings, category):
    global MODEL, EMBEDDINGS, CATEGORY
    MODEL = ca.extract(verifier.parse(source))
    EMBEDDINGS, CATEGORY = embeddings, category


def screen(index):
    e = EMBEDDINGS[index]
    results = []
    for name, synth in (('levels', ca.synthesize_levels), ('preserved', ca.synthesize_preserved)):
        circuit = synth(MODEL, e)
        record = dict(audit(circuit, CATEGORY), embedding=index, c=e['c'], k=e['k'],
                      synthesis=name, stage='screen')
        results.append((record, circuit))
    return results


def save_candidate(folder, record, circuit, category):
    if 'file' not in record:
        path = folder / (record['id'] + '.circ.txt')
        circuit.name = 'aes-sbox-transport-2040'
        ca.write_circuit(circuit, path)
        record.update(file_record(path, category))
    return record


def eliminate_literal_operands(circuit):
    """Fold XOR/XNOR literals; materialize any other constants without literals.

    Metrics are recomputed afterwards. No AND gate is removed or introduced.
    """
    gates = []
    used = set(circuit.inputs + circuit.outputs + circuit.internal)
    constants = {}

    def constant(value):
        if value not in constants:
            wire = 'transport_const_' + value
            while wire in used:
                wire += '_'
            used.add(wire)
            gates.append(verifier.Gate('XOR' if value == '0' else 'XNOR', wire,
                                       (circuit.inputs[0], circuit.inputs[0])))
            constants[value] = wire
        return constants[value]

    for gate in circuit.gates:
        literals = [a for a in gate.args if a in ('0', '1')]
        if gate.op in ('XOR', 'XNOR') and len(literals) == 1:
            other = next(a for a in gate.args if a not in ('0', '1'))
            flip = int(literals[0]) ^ (gate.op == 'XNOR')
            if flip:
                gates.append(verifier.Gate('NOT', gate.out, (other,)))
                continue
        args = tuple(constant(a) if a in ('0', '1') else a for a in gate.args)
        gates.append(verifier.Gate(gate.op, gate.out, args))
    return verifier.Circuit(circuit.name, circuit.inputs, circuit.outputs,
                            [g.out for g in gates if g.out not in circuit.outputs], gates)


def polish(seed, folder, objective, rank, args, category, source_index):
    dst = folder / f's{source_index}-polish-{objective}-{rank:02d}.circ.txt'
    cmd = [str(transport.BIN), 'circopt', seed['file'], str(dst), '--mode', 'lns',
           '--objective', objective, '--threads', str(args.threads),
           '--seconds', str(args.polish_seconds), '--and-depth', str(category[1]),
           '--seed', str(2040 + rank)]
    start = time.monotonic()
    # Raw optimizer output is temporary; only audited constant-free circuits persist.
    with tempfile.TemporaryDirectory(prefix='aes-sbox-polish-') as temporary:
        raw = Path(temporary)/'raw.circ.txt'
        cmd[3] = str(raw)
        run = subprocess.run(cmd, capture_output=True, text=True,
                             timeout=args.polish_seconds + 180)
        dst.with_suffix('.log').write_text(run.stdout + '\n' + run.stderr)
        if run.returncode or not raw.exists():
            raise RuntimeError(f'Optimizer failed ({run.returncode}): {run.stderr}')
        circuit = verifier.parse(raw)
        raw_audit = audit(circuit)
        circuit = eliminate_literal_operands(circuit)
        audit(circuit, category)
        ca.write_circuit(circuit, dst)
    result = file_record(dst, category)
    result['raw_optimizer'] = raw_audit
    result.update(stage='polish', objective=objective, seed=seed['file'], command=cmd,
                  elapsed_seconds=time.monotonic()-start)
    return result


def write_summary(out, summary):
    transport.save(out / 'summary.json', summary)
    lines = ['# AES forward transport sweep', '',
             'G counts all gates; GD = gate depth; AD = AND depth. References are all local NIST forward circuits in the exact (AND, AD) category.', '',
             '| AND | AD | Sources | Embeddings | NIST min G / GD | Best G / GD | G saved | Best at NIST GD | Dominated files |',
             '| ---: | ---: | ---: | ---: | --- | --- | ---: | --- | ---: |']
    for row in summary['categories']:
        b, best = row['baseline'], row['best']
        matched = row['matched_depth_best']
        def fmt(r):
            label = f'{point(r)[0]} / {point(r)[1]}'
            path = Path(r['file'])
            return f'[{label}]({path.relative_to(out)})' if path.is_relative_to(out) else label
        lines.append(f"| {row['AND']} | {row['AD']} | {len(row['sources'])} | {row['embedding_count']} | {fmt(b)} | {fmt(best)} | {point(b)[0]-point(best)[0]} | {fmt(matched) if matched else 'none'} | {len(row['dominated_reference_files'])} |")
    lines += ['', '[Full JSON results](summary.json). Per-category candidates.json files contain every screen comparison.',
              f"Status: {summary['status']}. Algebra: {summary['algebra']}.",
              'Both synthesis alternatives are exhaustively verified. Every saved candidate has zero literal constant operands and preserves exact (AND, AD).',
              'All strict min-gate improvements and all circuits strictly dominating any category reference are saved; JSON includes every screen metric, every comparison, and the achieved Pareto frontier.',
              'Time-bounded multithreaded optimization is heuristic; results are not optimality proofs.', '']
    if summary['status'] == 'complete':
        lines += [f"Final audit: {summary['final_verified_saved_circuits']} saved circuits PASS; elapsed {summary['elapsed_seconds']:.2f} seconds.", '']
    (out / 'summary.md').write_text('\n'.join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sources', nargs='*', type=Path, help='Source paths or filenames in the NIST aes-sbox directory')
    parser.add_argument('--out', type=Path, default=ROOT/'reports/track-a/aes-sbox-transport')
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--top-k', type=int, default=6)
    parser.add_argument('--polish-seconds', type=float, default=5.0)
    parser.add_argument('--only', help='Source filename substring')
    parser.add_argument('--also-depth', action='store_true', default=True, help='Always enabled: polish top-three depth per source')
    args = parser.parse_args()
    if args.threads < 1 or args.top_k < 1 or not math.isfinite(args.polish_seconds) or args.polish_seconds <= 0:
        parser.error('threads, top-k and polish-seconds must be positive and finite')
    paths = args.sources or default_sources()
    paths = list(dict.fromkeys((p if p.exists() else ca.SOURCES/p).resolve() for p in paths))
    paths = [p for p in paths if not args.only or args.only in p.name]
    if not paths:
        parser.error('No source circuits selected')
    if not transport.BIN.is_file():
        parser.error(f'Build rust-opt first: missing {transport.BIN}')
    groups = {}
    for path in paths:
        kind = 'invsbox' if path.parent.name == 'aes-invsbox' else 'sbox'
        r = file_record(path, kind=kind)
        r['kind'] = kind
        m = r['metrics']
        groups.setdefault((m['AND'], m['AND-depth']), []).append(r)
    inventory = [file_record(p) for p in sorted(ca.SOURCES.glob('*.circ.txt'))]
    for category in groups:
        if not any((r['metrics']['AND'], r['metrics']['AND-depth']) == category for r in inventory):
            parser.error(f'No NIST forward reference for {category}')
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if (out/'summary.json').exists():
        parser.error('Output already contains a run; choose a fresh --out directory')
    # Target = A inv(x) + 0x63; ar.embeddings strips each source's layers.
    a, ab = ca.linear_rows_of_affine(ca.aes_affine)
    es_by_kind = {kind: ar.embeddings((ar.IDENTITY, 0, a, ab), inverse_source=kind == 'invsbox')
                  for kind in ('sbox', 'invsbox')}
    proof = dict(independent_field_identity=independent_algebra())
    for kind, es in es_by_kind.items():
        proof[kind] = ar.check_embeddings(es, verifier.SBOX,
                                          verifier.INV if kind == 'invsbox' else verifier.SBOX)
        transport.save(out/f'embeddings-{kind}.json',
                       [{key:e[key] for key in ('c','k','U','ub','V','vb')} for e in es])
    summary = dict(status='running', algebra=proof,
                   identity='F^-k(c * inv(c * F^k(z))) = inv(z)',
                   configuration=dict(threads=args.threads, top_k=args.top_k,
                                      polish_seconds=args.polish_seconds, also_depth=args.also_depth),
                   inventory=inventory, categories=[])
    write_summary(out, summary)
    started = time.monotonic()
    print(f'Algebra: {proof}; {len(inventory)} verified reference circuits', flush=True)
    for category, sources in groups.items():
        folder = out / f'a{category[0]}-ad{category[1]}'
        folder.mkdir(exist_ok=True)
        refs = [r for r in inventory if (r['metrics']['AND'], r['metrics']['AND-depth']) == category]
        candidates = []
        for si, source in enumerate(sources):
            begin = time.monotonic()
            with ProcessPoolExecutor(max_workers=args.threads, initializer=init_worker,
                                     initargs=(source['file'], es_by_kind[source['kind']], category)) as pool:
                for i, alternatives in enumerate(pool.map(screen, range(2040), chunksize=16), 1):
                    for r, circuit in alternatives:
                        r.update(source=source['file'], id=f's{si}-k{r["k"]}-c{r["c"]:03d}-{r["synthesis"]}')
                        r['comparison'] = comparison(r, refs)
                        candidates.append((r, circuit))
                    if i % 510 == 0:
                        print(f'{Path(source["file"]).name}: {i}/2040 ({time.monotonic()-begin:.1f}s)', flush=True)
        # Retain winners; select polish seeds independently for EVERY source.
        for r, c in candidates:
            if is_winner(r['comparison']):
                save_candidate(folder, r, c, category)
        polished = []
        for si, source in enumerate(sources):
            own = [(r, c) for r, c in candidates if r['source'] == source['file']]
            ranked = sorted(own, key=lambda rc: (*point(rc[0]), rc[0]['id']))
            depth_ranked = sorted(own, key=lambda rc: (*reversed(point(rc[0])), rc[0]['id']))
            for objective, seeds in [('gates', ranked[:args.top_k]), ('depth', depth_ranked[:3])]:
                for rank, (r, c) in enumerate(seeds, 1):
                    save_candidate(folder, r, c, category)
                    opt = polish(r, folder, objective, rank, args, category, si)
                    opt.update(source=source['file'], embedding=r['embedding'], c=r['c'], k=r['k'])
                    opt['comparison'] = comparison(opt, refs)
                    polished.append(opt)
                    print(f'{category} source {si} polish {objective} {rank}: G/GD={point(opt)}', flush=True)
        records = [r for r, _ in candidates] + polished
        achieved_points = {point(r) for r in records}
        frontier_points = sorted(p for p in achieved_points if not any(dominates(q, p) for q in achieved_points))
        frontier = [min((r for r in records if point(r) == p), key=lambda r:r.get('file', r.get('id', ''))) for p in frontier_points]
        best = min(records, key=point)
        baseline = min(refs, key=point)
        matched = [r for r in records if point(r)[1] <= point(baseline)[1]]
        # Also retain best/frontier witnesses even when there is no improvement.
        keep_ids = {id(r) for r in frontier + [best] + ([min(matched, key=point)] if matched else [])}
        for r, c in candidates:
            if id(r) in keep_ids:
                save_candidate(folder, r, c, category)
        transport.save(folder/'candidates.json', records)
        summary['categories'].append(dict(AND=category[0], AD=category[1], sources=sources,
            embedding_count=2040*len(sources), synthesis_count=len(candidates), baseline=baseline,
            best=best, matched_depth_best=min(matched, key=point) if matched else None,
            pareto_frontier=frontier, reference_pareto_points=sorted({point(r) for r in refs if not any(dominates(point(s), point(r)) for s in refs)}),
            dominated_reference_files=sorted({f for r in records for f in r['comparison']['dominates']}),
            winners=[r for r in records if is_winner(r['comparison'])], polished=polished,
            candidates_file=str(folder/'candidates.json')))
        write_summary(out, summary)
    count = 0
    for row in summary['categories']:
        folder = out/f'a{row["AND"]}-ad{row["AD"]}'
        for path in folder.glob('*.circ.txt'):
            file_record(path, (row['AND'], row['AD']))
            count += 1
    summary.update(status='complete', final_verified_saved_circuits=count,
                   elapsed_seconds=time.monotonic()-started)
    write_summary(out, summary)
    print((out/'summary.md').read_text(), flush=True)


if __name__ == '__main__':
    main()
