#!/usr/bin/env python3
"""ARIA S4 proofs, reproducible seed export, and bounded SM4 topology diagnosis.
Python 3.9+, standard library. Run with -B; writes only reports/track-a/aria-s4.
"""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import argparse
from collections import Counter
from pathlib import Path
import json
import subprocess
import time
import camellia_aria_sbox as ca

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'reports/track-a/aria-s4'
# RFC 5794 section 2.4.2 SB4, transcribed independently of S2 and algebra.
ARIA_S4 = bytes.fromhex('''
30 68 99 1b 87 b9 21 78 50 39 db e1 72 09 62 3c
3e 7e 5e 8e f1 a0 cc a3 2a 1d fb b6 d6 20 c4 8d
81 65 f5 89 cb 9d 77 c6 57 43 56 17 d4 40 1a 4d
c0 63 6c e3 b7 c8 64 6a 53 aa 38 98 0c f4 9b ed
7f 22 76 af dd 3a 0b 58 67 88 06 c3 35 0d 01 8b
8c c2 e6 5f 02 24 75 93 66 1e e5 e2 54 d8 10 ce
7a e8 08 2c 12 97 32 ab b4 27 0a 23 df ef ca d9
b8 fa dc 31 6b d1 ad 19 49 bd 51 96 ee e4 a8 41
da ff cd 55 86 36 be 61 52 f8 bb 0e 82 48 69 9a
e0 47 9e 5c 04 4b 34 15 79 26 a7 de 29 ae 92 d7
84 e9 d2 ba 5d f3 c5 b0 bf a4 3b 71 44 46 2b fc
eb 6f d5 f6 14 fe 7c 70 5a 7d fd 2f 18 83 16 a5
91 1f 05 95 74 a9 c1 5b 4a 85 6d 13 07 4f 4e 45
b2 0f c9 1c a6 bc ec 73 90 7b cf 59 8f a1 f9 2d
f2 b1 00 94 37 9f d0 2e 9c 6e 28 3f 80 f0 3d d3
25 8a b5 e7 42 b3 c7 ea f7 4c 11 33 03 a2 ac 60
''')
IDENTITY = [1 << i for i in range(8)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def target_layers():
    p = ca.mat_inv(ca.ARIA_B)
    q, _ = ca.linear_rows_of_affine(lambda x: ca.power(x, 32))
    return p, ca.mat_mul_vec(p, ca.ARIA_D), q, 0


def check_algebra():
    ca.check_algebra()
    require(len(ARIA_S4) == len(set(ARIA_S4)) == 256, 'S4 permutation')
    require(247 * 223 % 255 == 1, 'inverse exponent')
    bi = ca.mat_inv(ca.ARIA_B)
    for x in range(256):
        y = ca.mat_mul_vec(bi, x ^ ca.ARIA_D)
        require(ca.power(y, 223) == ca.power(ca.power(y, 254), 32) == ARIA_S4[x], 'S4 algebra')
        require(ARIA_S4[ca.ARIA_S2[x]] == ca.ARIA_S2[ARIA_S4[x]] == x, 'two-sided table inverse')
        s2 = ca.mat_mul_vec(ca.ARIA_B, ca.power(x, 247)) ^ ca.ARIA_D
        require(ARIA_S4[s2] == x, 'formula inverse')
    return {'inverse_exponent': 223, 'two_sided_inverse_inputs': 256,
            'algebra_inputs': 256, 'frobenius_inverse_inputs': 256, 'status': 'PASS'}


def embeddings(layers=None, inverse_source=False):
    """target=Q inv(Px+p)+q; source=Qs inv(Ps x+ps)+qs.
    U=Ps^-1(c Fk(Px+p)+ps), V=Q F(-k) c Qs^-1;
    vb=V qs+q. All matrices are LSB-first row masks.
    The 255 nonzero scalars and eight Frobenius maps give 2040 distinct pairs.
    """
    p, pb, q, qb = layers or target_layers()
    a, ab = ca.linear_rows_of_affine(ca.aes_affine)
    ai = ca.mat_inv(a)
    # AES inverse = inv(A^-1(x+0x63)).
    ps, psb, qs, qsb = (ai, ca.mat_mul_vec(ai, ab), IDENTITY, 0) if inverse_source else (IDENTITY, 0, a, ab)
    psi, qsi = ca.mat_inv(ps), ca.mat_inv(qs)
    result = []
    for k in range(8):
        f, _ = ca.linear_rows_of_affine(lambda x: ca.power(x, 1 << k))
        fi, _ = ca.linear_rows_of_affine(lambda x: ca.power(x, 1 << ((8-k) % 8)))
        for c in range(1, 256):
            m, _ = ca.linear_rows_of_affine(lambda x: ca.mul(c, x))
            mf = ca.mat_mul(m, f)
            u = ca.mat_mul(psi, ca.mat_mul(mf, p))
            ub = ca.mat_mul_vec(psi, ca.mat_mul_vec(mf, pb) ^ psb)
            v = ca.mat_mul(q, ca.mat_mul(fi, ca.mat_mul(m, qsi)))
            vb = ca.mat_mul_vec(v, qsb) ^ qb
            ur = [(ca.rev8(u[7-i]) << 1) | ((ub >> (7-i)) & 1) for i in range(8)]
            result.append(dict(c=c, k=k, U=u, ub=ub, V=v, vb=vb,
                               input_lut=ca.lut(ur), selectors=[ca.rev8(v[7-i]) for i in range(8)]))
    return result


def check_embeddings(es, table=ARIA_S4, source=ca.AES_SBOX):
    require(len(es) == 2040, 'pair count')
    require(len({tuple(e['U']) + (e['ub'],) for e in es}) == 2040, 'unique pairs')
    for e in es:
        ca.mat_inv(e['U']); ca.mat_inv(e['V'])
        ul = [ca.mat_mul_vec(e['U'], x) ^ e['ub'] for x in range(256)]
        vl = [ca.mat_mul_vec(e['V'], x) ^ e['vb'] for x in range(256)]
        require(all(vl[source[ul[x]]] == table[x] for x in range(256)), 'affine truth table')
    return '522240/522240 PASS; 2040 distinct invertible affine pairs'


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    ca.save_json(path, value)


def record(path, table):
    c = ca.parse(path)
    return dict(file=str(path.relative_to(ROOT)), sha256=ca.sha256(path),
                metrics=ca.verify_circuit(c, table), verification='256/256 PASS')


def screen(src, table, seconds, suffix='optimized'):
    dst = src.with_name(src.name.replace('.circ.txt', '__' + suffix + '.circ.txt'))
    command = [str(ROOT/'rust-opt/target/release/circuit-opt'), 'circopt', str(src), str(dst),
               '--mode', 'full', '--seconds', str(seconds), '--threads', '1', '--objective', 'gates', '--seed', '2040']
    start = time.monotonic()
    r = subprocess.run(command, capture_output=True, text=True, timeout=seconds+120)
    dst.with_suffix('.log').write_text(r.stdout+'\n'+r.stderr)
    require(r.returncode == 0 and dst.exists(), 'optimizer failure: '+r.stderr)
    result = record(dst, table)
    result.update(command=command, elapsed_seconds=time.monotonic()-start)
    return result


def export(src, es, table, dest, shortlist=60, keep=16):
    dest.mkdir(parents=True, exist_ok=True)
    model = ca.extract(ca.parse(src))
    ranked = ca.rank(model, es)
    save(dest/'ranking-2040.json', ranked)
    refined = []
    for r in ranked[:shortlist]:
        c = ca.synthesize(model, es[r['embedding']])
        m = ca.verify_circuit(c, table)
        refined.append((r, c, m))
    refined.sort(key=lambda t: (t[2]['Gates'], t[2]['Gate-depth'], t[0]['weight'], t[0]['c'], t[0]['k']))
    seeds = []
    for i, (r, c, m) in enumerate(refined[:keep], 1):
        dst = dest / ('rank%02d-c%d-k%d.circ.txt' % (i, r['c'], r['k']))
        ca.write_circuit(c, dst)
        seeds.append(dict(record(dst, table), **r))
    save(dest/'seeds.json', seeds)
    return seeds


def benchmark():
    report = dict(algebra=check_algebra(), pairs=check_embeddings(embeddings()), variants=[],
                  ranking='Rank all 2040 by boundary Hamming weight; synthesize top 60 using both existing synthesizers; retain best 16 by gates/depth/weight/c/k. Heuristic ranking.')
    es = embeddings()
    save(OUT/'embeddings.json', [{k:e[k] for k in ('c','k','U','ub','V','vb')} for e in es])
    for label in list(ca.TOPOLOGIES)[:4]:
        src = ca.SOURCES/ca.TOPOLOGIES[label]
        ca.verify_circuit(ca.parse(src), ca.AES_SBOX)
        seeds = export(src, es, ARIA_S4, OUT/label)
        opt = screen(ROOT/seeds[0]['file'], ARIA_S4, 30)
        report['variants'].append(dict(topology=label, source=record(src, ca.AES_SBOX), seeds=seeds, optimized=opt))
        save(OUT/'aria_s4_summary.json', report)
        print(label, opt['metrics'], flush=True)


def cones(c):
    """Disjoint structural gate partition; shared gates count exactly once.
    Input: linear gates with no AND ancestor. Inter-stage: remaining linear
    gates with an AND descendant. Output: remaining live linear gates.
    """
    _, _, levels, _ = c.affine()
    live = set(c.outputs)
    to_and = set()
    for g in reversed(c.gates):
        if g.out in live:
            live.update(g.args)
        if g.op == 'AND' or g.out in to_and:
            to_and.update(g.args)
    groups = {k: [] for k in ('input', 'inter_stage', 'output', 'AND', 'dead')}
    for g in c.gates:
        key = ('dead' if g.out not in live else 'AND' if g.op == 'AND' else
               'input' if levels[g.out] == 0 else 'inter_stage' if g.out in to_and else 'output')
        groups[key].append(g)
    return {k:dict(count=len(gs), operations=dict(Counter(g.op for g in gs)), wires=[g.out for g in gs]) for k,gs in groups.items()}


def sm4_layers():
    from sm4_sbox import sm4_affine
    # Root of x^8+x^7+x^6+x^5+x^4+x^2+1 in AES field.
    roots = [r for r in range(256) if ca.power(r,8)^ca.power(r,7)^ca.power(r,6)^ca.power(r,5)^ca.power(r,4)^ca.power(r,2)^1 == 0]
    require(len(roots) == 8, 'SM4 field roots')
    phi = ca.rows_from_columns([ca.power(roots[0], j) for j in range(8)])
    s, sb = ca.linear_rows_of_affine(sm4_affine)
    return ca.mat_mul(phi, s), ca.mat_mul_vec(phi, sb), ca.mat_mul(s, ca.mat_inv(phi)), sb


def diagnose():
    from sm4_sbox import SM4_SBOX
    paths = {
        'AES': ca.SOURCES/ca.TOPOLOGIES['a32-ad7-g103'],
        'Camellia': ROOT/'reports/track-a/mzr2-camellia-aria/camellia__a32-ad7-g103__pol1_c166_k6.circ.txt',
        'ARIA2': ROOT/'reports/track-a/mzr2-camellia-aria/aria2__a32-ad7-g103__pol1_c171_k3.circ.txt',
        'SM4': ROOT/'reports/track-a/mzr2-sub110/a32-ad7-g103__pol4_c8_k7.circ.txt'}
    tables = [ca.AES_SBOX, ca.CAMELLIA_SBOX1, ca.ARIA_S2, SM4_SBOX]
    comparison = {name:dict(record(path, table), cones=cones(ca.parse(path))) for (name,path),table in zip(paths.items(), tables)}
    save(OUT/'sm4_vs_camellia_cones.json', dict(definition=cones.__doc__, circuits=comparison))
    print(json.dumps({k:{g:v['count'] for g,v in r['cones'].items()} for k,r in comparison.items()}, indent=2), flush=True)
    es = {inv:embeddings(sm4_layers(), inv) for inv in (False, True)}
    proofs = {str(inv):check_embeddings(es[inv], SM4_SBOX, ca.INV if inv else ca.AES_SBOX) for inv in es}
    save(OUT/'sm4_pair_proofs.json', proofs)
    for inv in es:
        save(OUT/('sm4_inverse_embeddings.json' if inv else 'sm4_forward_embeddings.json'),
             [{k:e[k] for k in ('c','k','U','ub','V','vb')} for e in es[inv]])
    tags = ['a32-ad5-g105','a32-ad5-g107','a32-ad5-g108','a32-ad5-g109','a33-ad4-g106','a33-ad4-g107','a32-ad7','a34-ad4']
    sources = sorted({p for tag in tags for p in ca.SOURCES.glob('aes-sbox-'+tag+'-*.circ.txt')})
    sources += sorted((ca.SOURCES.parent/'aes-invsbox').glob('*.circ.txt'))
    results = []
    for src in sources:
        inv = src.parent.name == 'aes-invsbox'
        source = record(src, ca.INV if inv else ca.AES_SBOX)
        dest = OUT/'sm4-screen'/src.name.replace('.circ.txt','')
        seeds = export(src, es[inv], SM4_SBOX, dest, shortlist=8, keep=1)
        opt = screen(ROOT/seeds[0]['file'], SM4_SBOX, 2)
        results.append(dict(source=source, seed=seeds[0], optimized=opt))
        save(OUT/'sm4_topology_screen.json', dict(scope='Every listed forward topology and every local inverse .circ.txt; all 2040 pairs ranked, top 8 synthesized, best seed screened 2s. Bounded heuristic, not impossibility proof.', results=results))
        print('SM4', len(results), '/', len(sources), src.name, opt['metrics']['Gates'], flush=True)
    finalists = sorted(results, key=lambda r:r['optimized']['metrics']['Gates'])[:8]
    polished = [screen(ROOT/r['optimized']['file'], SM4_SBOX, 30, 'polished') for r in finalists]
    save(OUT/'sm4_finalists.json', polished)


def comparison_baseline(report):
    return report['circuits']['SM4']['metrics']['Gates']


def summarize():
    aria = json.loads((OUT/'aria_s4_summary.json').read_text())
    cone_report = json.loads((OUT/'sm4_vs_camellia_cones.json').read_text())
    rows = []
    for name, r in cone_report['circuits'].items():
        rows.append(dict(target=name, gates=r['metrics']['Gates'],
                         **{k:v['count'] for k,v in r['cones'].items()}))
    cone_report['side_by_side'] = rows
    save(OUT/'sm4_vs_camellia_cones.json', cone_report)
    results = json.loads((OUT/'sm4_topology_screen.json').read_text())['results']
    finalists = json.loads((OUT/'sm4_finalists.json').read_text())
    best = min(finalists + [r['optimized'] for r in results], key=lambda r:r['metrics']['Gates'])
    inverse_records = []
    for r in results:
        if '/aes-invsbox/' in r['source']['file']:
            opt = r['optimized']
            inverse_records.append(dict(opt, cones=cones(ca.parse(ROOT/opt['file']))))
    for opt in finalists:
        if '/aes-invsbox-' in opt['file']:
            inverse_records.append(dict(opt, cones=cones(ca.parse(ROOT/opt['file']))))
    inverse_best = min(inverse_records, key=lambda r:r['metrics']['Gates'])
    inverse_sparse = min(inverse_records, key=lambda r:(r['cones']['output']['count'],r['metrics']['Gates']))
    save(OUT/'sm4_inverse_cones.json', dict(records=inverse_records, best_total=inverse_best, sparsest_output=inverse_sparse))
    lines = [
        'ARIA S4 and SM4 linear-cone diagnosis',
        'Reference: https://www.rfc-editor.org/rfc/rfc5794.html#section-2.4.2',
        'Reproduce: python3 -B aria_s4_sbox.py all',
        '',
        'S4: hardcoded RFC SB4; S4(S2(x))=S2(S4(x))=x for 256/256 inputs.',
        '247^-1 mod 255 = 223; (B^-1(x XOR e2))^223 = Frob^5(inv(B^-1(x XOR e2))).',
        'Formula and Frobenius identity: 256/256 PASS, including zero.',
        'All 2040 distinct invertible scalar/Frobenius affine pairs: 522240/522240 PASS.',
        'Matrices: eight LSB-first row masks. Target(x)=V*AES(U*x XOR ub) XOR vb.',
        '64 exported seeds: top 16 per family after ranking 2040 and synthesizing top 60.',
        'Four full-mode screens, 30 seconds each, one thread, seed 2040:',
    ]
    for r in aria['variants']:
        m = r['optimized']['metrics']
        lines.append('%s: %d gates, %d AND, AD=%d, GD=%d; 256/256 PASS' %
                     (r['topology'],m['Gates'],m['AND'],m['AND-depth'],m['Gate-depth']))
    lines += ['', 'Exact disjoint structural partition (NOT/XNOR each cost one gate):',
              'Target       input  inter-stage  output  AND  dead  total']
    for r in rows:
        lines.append('%-12s %5d %12d %7d %4d %5d %6d' %
                     (r['target'],r['input'],r['inter_stage'],r['output'],r['AND'],r['dead'],r['gates']))
    lines += [cone_report['definition'],
              'SM4 minus Camellia: +1 input, +1 inter-stage, +2 output; equal 32 ANDs.',
              'SM4 minus AES: +3 input, +1 inter-stage, +4 output; equal 32 ANDs.', '',
              'SM4 topology coverage: %d forward and %d inverse circuits.' %
              (sum('/aes-sbox/' in r['source']['file'] for r in results),
               sum('/aes-invsbox/' in r['source']['file'] for r in results)),
              'Each source verified against AES or AES inverse; both affine families verified 2040 x 256.',
              'Per source: rank all 2040, synthesize best 8, verify every candidate, screen best seed 2s.',
              'Best eight screened circuits additionally receive 30s full-mode polish.',
              'Best observed candidate: %d gates; %s; 256/256 PASS.' % (best['metrics']['Gates'],best['file']),
              'Existing verified SM4 baseline remains %d gates.' % comparison_baseline(cone_report),
              'Inverse-source results (including polish): best total %d gates; sparsest output %d gates in a %d-gate circuit.' %
              (inverse_best['metrics']['Gates'], inverse_sparse['cones']['output']['count'], inverse_sparse['metrics']['Gates']),
              'A sparse output cone alone can lose overall through input/inter-stage/AND costs.',
              'Found SM4 <108: %s.' % ('YES' if best['metrics']['Gates'] < 108 else 'NO'),
              'This bounded heuristic screen does not exclude a <=107-gate realization.',
              'The six requested alternatives include two 33-AND circuits; they are not all 32-AND.',
              'AES inverse is inv(A^-1(x XOR 63)); AES itself is not an involution.',
              'Thus inverse sources need different affine wrappers, explicitly derived and verified here.',
              'Field-basis changes alone are absorbed into the complete scalar/Frobenius embedding family;',
              'different source circuits can still offer different nonlinear wiring and linear sharing.',
              'Cone counts describe these implementations, not intrinsic S-box lower bounds.',
              'Machine-readable details: aria_s4_summary.json, sm4_vs_camellia_cones.json,',
              'sm4_topology_screen.json, sm4_finalists.json, and both SM4 embedding files.',
              'Only aria_s4_sbox.py and reports/track-a/aria-s4/ are modified.']
    (OUT/'SUMMARY.txt').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['check','benchmark','diagnose','all','verify','summary'])
    parser.add_argument('files', nargs='*', type=Path)
    args = parser.parse_args()
    if args.command == 'check':
        print(json.dumps(check_algebra())); print(check_embeddings(embeddings()))
    if args.command == 'verify':
        if not args.files:
            parser.error('verify requires at least one circuit file')
        for path in args.files:
            print(path, ca.verify_circuit(ca.parse(path), ARIA_S4))
    if args.command in ('benchmark','all'): benchmark()
    if args.command in ('diagnose','all'): diagnose()
    if args.command in ('all','summary'): summarize()


if __name__ == '__main__':
    main()
