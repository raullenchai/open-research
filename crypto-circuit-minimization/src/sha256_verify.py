#!/usr/bin/env python3
"""Independent saved-artifact audit. Does not import the circuit compiler.

Uses verifier's dictionary evaluator (not the compiler's Packed evaluator),
separately counts raw SLP instructions, and checks a separate FIPS compression
implementation against hashlib and NIST. Vector evidence is not a proof over
all possible inputs.
"""
import collections
import hashlib
import json
from pathlib import Path
import random
import verifier

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
ROOT = Path(__file__).resolve().parent
DEST = ROOT / 'reports/track-a/sha256'
IV = tuple(int(x, 16) for x in '6a09e667 bb67ae85 3c6ef372 a54ff53a 510e527f 9b05688c 1f83d9ab 5be0cd19'.split())
K = tuple(int(x, 16) for x in '''
428a2f98 71374491 b5c0fbcf e9b5dba5 3956c25b 59f111f1 923f82a4 ab1c5ed5
 d807aa98 12835b01 243185be 550c7dc3 72be5d74 80deb1fe 9bdc06a7 c19bf174
 e49b69c1 efbe4786 0fc19dc6 240ca1cc 2de92c6f 4a7484aa 5cb0a9dc 76f988da
 983e5152 a831c66d b00327c8 bf597fc7 c6e00bf3 d5a79147 06ca6351 14292967
 27b70a85 2e1b2138 4d2c6dfc 53380d13 650a7354 766a0abb 81c2c92e 92722c85
 a2bfe8a1 a81a664b c24b8b70 c76c51a3 d192e819 d6990624 f40e3585 106aa070
 19a4c116 1e376c08 2748774c 34b0bcb5 391c0cb3 4ed8aa4a 5b9cca4f 682e6ff3
 748f82ee 78a5636f 84c87814 8cc70208 90befffa a4506ceb bef9a3f7 c67178f2
'''.split())
MASK = (1 << 32) - 1
KEYS = ('AND', 'Gates', 'AND-depth', 'Gate-depth')


def rotate(x, r):
    return (x >> r | x << (32-r)) & MASK


def compression(block, initial):
    schedule = [int.from_bytes(block[i:i+4], 'big') for i in range(0, 64, 4)]
    for i in range(16, 64):
        u, v = schedule[i-15], schedule[i-2]
        small0 = rotate(u, 7) ^ rotate(u, 18) ^ (u >> 3)
        small1 = rotate(v, 17) ^ rotate(v, 19) ^ (v >> 10)
        schedule.append((schedule[i-16] + small0 + schedule[i-7] + small1) & MASK)
    state = list(initial)
    for i in range(64):
        a, b, c, d, e, f, g, h = state
        choose = (e & f) | ((e ^ MASK) & g)
        majority = (a & b) | (a & c) | (b & c)
        t1 = (h + (rotate(e, 6) ^ rotate(e, 11) ^ rotate(e, 25)) + choose + K[i] + schedule[i]) & MASK
        t2 = ((rotate(a, 2) ^ rotate(a, 13) ^ rotate(a, 22)) + majority) & MASK
        state = [(t1+t2) & MASK, a, b, c, (d+t1) & MASK, e, f, g]
    return [(x+y) & MASK for x, y in zip(state, initial)]


def padded(message):
    return message + b'\x80' + bytes((55-len(message)) % 64) + (8*len(message)).to_bytes(8, 'big')


def make_vectors(variable):
    rng = random.Random(0x5A2562026 + variable)
    cases = [(rng.randbytes(64), tuple(rng.getrandbits(32) for _ in range(8)) if variable else IV) for _ in range(256)]
    cases += [(bytes(64), (0,)*8 if variable else IV), (b'\xff'*64, (MASK,)*8 if variable else IV), (padded(b'abc'), IV)]
    cases += [((1 << bit).to_bytes(64, 'big'), (0,)*8 if variable else IV) for bit in range(512)]
    if variable:
        cases += [(bytes(64), tuple((1 << (bit % 32)) if j == bit//32 else 0 for j in range(8))) for bit in range(256)]
    rows = [list(iv if variable else ()) + [int.from_bytes(block[i:i+4], 'big') for i in range(0,64,4)] for block, iv in cases]
    def pack(rows):
        return [sum(((row[j] >> bit) & 1) << lane for lane, row in enumerate(rows)) for j in range(len(rows[0])) for bit in range(32)]
    expected = pack([compression(block, iv) for block, iv in cases])
    order = list(range(256)) if variable else [96,64,160,161]+[i for i in range(256) if i not in (96,64,160,161)]
    return pack(rows), [expected[i] for i in order], len(cases)


def raw_metrics(text, inputs):
    # Count the actual saved gate lines, independently of Circuit.metrics.
    lines = text.split('begin SLP\n')[1].split('end SLP')[0].splitlines()
    gd, ad = dict.fromkeys(inputs, 0), dict.fromkeys(inputs, 0)
    counts = collections.Counter()
    const_uses = 0
    for line in lines:
        op, out, *args = line.split()
        const_uses += sum(x in ('0', '1') for x in args)
        assert const_uses == 0, 'Literal gate operand'
        counts[op] += 1
        gd[out] = max(gd[x] for x in args) + 1
        ad[out] = max(ad[x] for x in args) + (op == 'AND')
    assert const_uses == 0
    return {**{op: counts[op] for op in verifier.OPS}, 'Gates': sum(counts.values()), 'Gate-depth': max(gd.values()), 'AND-depth': max(ad.values())}


def main():
    # Anchor the independent FIPS implementation with standard-library hashes.
    for length in (0,1,3,55,56,63,64,65,127,128,511):
        message = b'abc' if length == 3 else bytes(i % 256 for i in range(length))
        blocks = padded(message)
        state = IV
        for offset in range(0,len(blocks),64):
            state = compression(blocks[offset:offset+64], state)
        assert b''.join(x.to_bytes(4,'big') for x in state) == hashlib.sha256(message).digest()
    summary = json.loads((DEST/'summary.json').read_text())
    assert summary['compiler_sha256'] == hashlib.sha256((ROOT/'sha256_opt.py').read_bytes()).hexdigest()
    assert {str(p.relative_to(ROOT)) for p in DEST.glob('*.slp')} == {r['file'] for r in summary['pareto']}
    results = []
    for variable, kind in enumerate(('sha256-input512','sha256-iv256+input512')):
        inputs, expected, count = make_vectors(variable)
        mask = (1 << count)-1
        reference = verifier.parse(ROOT/'nist-circuits/data/slp/sha'/f'{kind}.slp')
        assert raw_metrics((ROOT/'nist-circuits/data/slp/sha'/f'{kind}.slp').read_text(), reference.inputs) == reference.metrics()
        ref_values = reference.evaluate(inputs, mask)
        assert [ref_values[w] for w in reference.outputs] == expected
        for row in summary['pareto']:
            if row['kind'] != kind: continue
            path = ROOT/row['file']
            text = path.read_text()
            circuit = verifier.parse(path)
            assert circuit.inputs == reference.inputs and circuit.outputs == reference.outputs
            assert verifier.check_claims(circuit)
            metrics = raw_metrics(text, circuit.inputs)
            assert metrics == circuit.metrics() == row['metrics']
            assert [line for line in text.splitlines() if line.startswith('# Tally:')] == ['# Tally: '+', '.join(f'{metrics[k]} {k}' for k in ('AND','XOR','XNOR','NOT','Gates'))]
            assert [line for line in text.splitlines() if line.startswith("# Depth(Gate):")] == [f"# Depth(Gate): {metrics['Gate-depth']}; Depth(AND): {metrics['AND-depth']}"]
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            assert digest == row['verification']['sha256']
            for candidate in summary['candidates'] + [{'kind': kind, 'metrics': reference.metrics()}]:
                if candidate['kind'] != kind: continue
                other = candidate['metrics']
                assert not (all(other[k] <= metrics[k] for k in KEYS) and any(other[k] < metrics[k] for k in KEYS)), f'Dominated: {path}'
            values = circuit.evaluate(inputs, mask)
            actual = [values[w] for w in circuit.outputs]
            assert actual == expected == [ref_values[w] for w in reference.outputs]
            results.append(dict(file=row['file'], const_uses=0, metrics=metrics, fips_vectors=count, nist_vectors=count, sha256=digest, status='PASS'))
            print(f'PASS {path.name}: {count} independent FIPS/NIST vectors; zero literals; exact headers/depths', flush=True)
    report = dict(status='PASS', summary_sha256=hashlib.sha256((DEST/'summary.json').read_bytes()).hexdigest(), verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), compiler_imported=False, evaluator='verifier.Circuit.evaluate; all vectors bit-sliced together', vector_seed='0x5A2562026 + interface', scope='Vector evidence, not universal equivalence proof', files=results)
    (DEST/'verification.json').write_text(json.dumps(report, indent=2)+'\n')
    print(f'PASS: {len(results)} saved Pareto artifacts', flush=True)


if __name__ == '__main__':
    main()
