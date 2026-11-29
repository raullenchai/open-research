#!/usr/bin/env python3
"""Exhaustive six-core AES inverse transporter; run python3 -B aes_invsbox_2040.py.

Correct identity: F^-k(c * inv(c * F^k(z))) = inv(z), including z=0.
M^-1 inv M is NOT inv for general c. Reuses aria_s4_sbox's correct
scalar/Frobenius wrappers and camellia_aria_sbox's two cone synthesizers.
All generated alternatives, serialized circuits and optimizer outputs are
independently checked with verifier.verify(..., 'invsbox'). Runs resume
from verified per-embedding records. Optimization is time-bounded heuristic.
"""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import subprocess
import time
import aria_s4_sbox as ar
import camellia_aria_sbox as ca
from verifier import parse, verify, INV

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'reports/track-a/aes-invsbox-2040'
BIN = ROOT / 'rust-opt/target/release/circuit-opt'
SEEDS = [
 'a35-ad3-g139-gd27-xx104-38', 'a28-ad4-g131-gd31-xx103-43',
 'a28-ad5-g124-gd27-xx96-26', 'a32-ad7-g103-gd32-xx71-10',
 'a32-ad5-g104-gd30-xx72-5', 'a33-ad4-g105-gd25-xx72-6']


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)


def record(path, kind='invsbox'):
    circuit = parse(path)
    proof = verify(circuit, kind)
    return dict(file=str(path.relative_to(ROOT)), metrics=circuit.metrics(),
                verification=proof, sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def key(r):
    m = r['metrics']
    return m['Gates'], m['Gate-depth'], r['file']


def optimize(src, dst, seconds, threads, ad, depth=None):
    cmd = [str(BIN), 'circopt', str(src), str(dst), '--mode', 'full',
           '--seconds', str(seconds), '--threads', str(threads), '--seed', '2040',
           '--and-depth', str(ad), '--objective', 'gates']
    if depth is not None:
        cmd += ['--gate-depth', str(depth)]
    cache = dst.with_suffix('.result.json')
    if cache.exists():
        cached = json.loads(cache.read_text())
        if cached['command'] == cmd:
            if 'file' in cached:
                fresh = record(dst)
                if fresh['sha256'] != cached['sha256']:
                    raise ValueError('Cached polish changed')
            return cached
    start = time.monotonic()
    run = subprocess.run(cmd, capture_output=True, text=True, timeout=seconds+180)
    dst.with_suffix('.log').write_text(run.stdout + '\n' + run.stderr)
    if run.returncode and depth is not None and 'no verified candidate satisfies requested depth caps' in run.stderr:
        failure = dict(command=cmd, requested_gate_depth=depth, depth_cap_met=False,
                       status='no feasible candidate found within budget', elapsed_seconds=time.monotonic()-start)
        save(cache, failure)
        return failure
    if run.returncode or not dst.exists():
        raise RuntimeError(f'Optimizer failed: {cmd}: {run.stderr}')
    r = record(dst)
    r.update(command=cmd, elapsed_seconds=time.monotonic()-start,
             requested_gate_depth=depth,
             depth_cap_met=depth is None or r['metrics']['Gate-depth'] <= depth)
    save(cache, r)
    return r


def init_worker(src, es, seconds):
    global MODEL, EMBEDDINGS, SECONDS, AD
    MODEL = ca.extract(parse(src))
    EMBEDDINGS, SECONDS = es, seconds
    AD = MODEL['circuit'].metrics()['AND-depth']


def screen(job):
    i, folder = job
    e = EMBEDDINGS[i]
    base = Path(folder) / f'c{e["c"]:03d}-k{e["k"]}'
    manifest = base.with_suffix('.json')
    if manifest.exists():
        r = json.loads(manifest.read_text())
        for field in ('generated', 'optimized'):
            fresh = record(ROOT/r[field]['file'])
            if fresh['sha256'] != r[field]['sha256']:
                raise ValueError('Cached circuit changed')
        return r
    alternatives = [ca.synthesize_levels(MODEL, e), ca.synthesize_preserved(MODEL, e)]
    for c in alternatives:
        verify(c, 'invsbox')
        if c.metrics()['AND'] != MODEL['circuit'].metrics()['AND'] or c.metrics()['AND-depth'] != AD:
            raise ValueError('Nonlinear core changed')
    circuit = min(alternatives, key=lambda c:(c.metrics()['Gates'],c.metrics()['Gate-depth']))
    circuit.name = 'aes-invsbox-2040'
    src = base.with_suffix('.circ.txt')
    ca.write_circuit(circuit, src)
    generated = record(src)
    optimized = optimize(src, base.with_suffix('.full.circ.txt'), SECONDS, 1, AD)
    r = dict(c=e['c'], k=e['k'], embedding=i, generated=generated, optimized=optimized)
    save(manifest, r)
    return r


def compare(candidates, inventory, a, ad):
    category = [r for r in inventory if (r['metrics']['AND'], r['metrics']['AND-depth']) == (a,ad)]
    baseline = min(category, key=key)
    eligible = [r for r in candidates if (r['metrics']['AND'],r['metrics']['AND-depth']) == (a,ad)]
    best = min(eligible, key=key)
    depth = baseline['metrics']['Gate-depth']
    matched = [r for r in eligible if r['metrics']['Gate-depth'] <= depth]
    matched_best = min(matched, key=key) if matched else None
    def dominates(x,y):
        fields = ('AND','AND-depth','Gates','Gate-depth')
        return all(x[f]<=y[f] for f in fields) and any(x[f]<y[f] for f in fields)
    return dict(baseline=baseline, best=best, matched_depth_best=matched_best,
                gate_improvement=baseline['metrics']['Gates']-best['metrics']['Gates'],
                dominated_inventory_files=[r['file'] for r in inventory if any(dominates(c['metrics'],r['metrics']) for c in eligible)],
                nondominated_by_inventory=not any(dominates(r['metrics'],best['metrics']) for r in inventory))


def report(summary):
    lines = ['AES inverse: complete scalar/Frobenius sweep',
             'Correct output wrapper: F^-k mul_c A^-1(y XOR 0x63).',
             f"Local reference inventory: {len(summary['inventory'])} verified inverse circuits.",
             'G counts all verifier gates; AD=AND-depth, GD=gate-depth.',
             'Gate-only improvements can trade depth; matched-depth results are separate.', '']
    for v in summary['variants']:
        comp = v['comparison']; b=comp['baseline']['metrics']; m=comp['best']['metrics']
        lines.append(f"A={b['AND']} AD={b['AND-depth']}: NIST G/GD={b['Gates']}/{b['Gate-depth']}; best={m['Gates']}/{m['Gate-depth']}; gate improvement={comp['gate_improvement']}; screened={v['screen_count']}/2040")
        r=comp['matched_depth_best']
        lines.append('  Matched depth: '+(f"G/GD={r['metrics']['Gates']}/{r['metrics']['Gate-depth']}, gate improvement={b['Gates']-r['metrics']['Gates']}" if r else 'none found'))
        lines.append('  Best: '+comp['best']['file'])
        lines.append(f"  Strictly dominates {len(comp['dominated_inventory_files'])} of all {len(summary['inventory'])} reference circuits in (A,AD,G,GD).")
    lines += ['', 'Every generated alternative and every saved circuit: verifier.verify invsbox 256/256 PASS.',
              'Time-bounded optimizer results are observations, not optimality proofs.', 'Status: '+summary['status']]
    (OUT/'comparison.txt').write_text('\n'.join(lines)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--screen-seconds',type=float,default=.35)
    p.add_argument('--polish-seconds',type=float,default=25)
    args=p.parse_args()
    if args.screen_seconds<=0 or args.polish_seconds<=0: p.error('Budgets must be positive')
    OUT.mkdir(parents=True,exist_ok=True)
    a,ab=ca.linear_rows_of_affine(ca.aes_affine); ai=ca.mat_inv(a)
    layers=(ai, ca.mat_mul_vec(ai,ab), ar.IDENTITY, 0)
    es=ar.embeddings(layers)
    proof=ar.check_embeddings(es, INV)
    save(OUT/'embeddings.json',[{k:e[k] for k in ('c','k','U','ub','V','vb')} for e in es])
    inventory=[record(f) for f in sorted((ca.SOURCES.parent/'aes-invsbox').glob('*.circ.txt'))]
    if len(inventory)!=103: raise ValueError(f'Expected 103 reference circuits, got {len(inventory)}')
    summary=dict(status='running', algebra=proof, inventory=inventory, variants=[],
                 configuration=dict(workers=8,screen_seconds=args.screen_seconds,polish_seconds=args.polish_seconds,polish_threads=8),
                 identity='F^-k(c * inv(c * F^k(z))) = inv(z); M^-1 inv M is incorrect for general c')
    previous = OUT/'summary.json'
    if previous.exists():
        old = json.loads(previous.read_text())
        if old['configuration'] != summary['configuration']:
            raise ValueError('Use a fresh output directory for changed budgets')
        summary['variants'] = old['variants']
    save(OUT/'summary.json',summary)
    print('Algebra:',proof,'; reference circuits:',len(inventory),flush=True)
    for tag in SEEDS:
        if any(v['source']['file'].endswith('aes-sbox-'+tag+'.circ.txt') for v in summary['variants']):
            print(tag, 'resuming completed category; final audit will reverify files', flush=True)
            continue
        src=ca.SOURCES/('aes-sbox-'+tag+'.circ.txt'); source=record(src,'sbox')
        folder=OUT/tag; folder.mkdir(exist_ok=True)
        results=[]; start=time.monotonic()
        with ProcessPoolExecutor(max_workers=8,initializer=init_worker,initargs=(src,es,args.screen_seconds)) as pool:
            futures=[pool.submit(screen,(i,str(folder))) for i in range(2040)]
            for f in as_completed(futures):
                results.append(f.result())
                if len(results)%120==0:
                    print(tag, len(results),'/2040',f'{time.monotonic()-start:.1f}s',flush=True)
        results.sort(key=lambda r:r['embedding'])
        save(folder/'screen-results.json',results)
        candidates=[r[field] for r in results for field in ('generated','optimized')]
        finalists=sorted(results,key=lambda r:key(min((r['generated'],r['optimized']),key=key)))[:3]
        a,ad=source['metrics']['AND'],source['metrics']['AND-depth']
        baseline=min((r for r in inventory if (r['metrics']['AND'],r['metrics']['AND-depth'])==(a,ad)),key=key)
        polished=[]
        for j,r in enumerate(finalists,1):
            seed=min((r['generated'],r['optimized']),key=key)
            # Run both modes for every finalist, covering even non-close cases.
            for depth in (None,baseline['metrics']['Gate-depth']):
                dst=folder/f'polish{j}-c{r["c"]}-k{r["k"]}-depth{depth}.circ.txt'
                opt=optimize(ROOT/seed['file'],dst,args.polish_seconds,8,ad,depth)
                opt.update(c=r['c'],k=r['k']); polished.append(opt)
                print(tag,'polish',j,'depth',depth,opt.get('metrics',opt.get('status')),flush=True)
        candidates += [r for r in polished if 'file' in r]
        save(folder/'polished.json',polished)
        comp=compare(candidates,inventory,a,ad)
        summary['variants'].append(dict(source=source,screen_count=len(results),
            elapsed_seconds=time.monotonic()-start,polished=polished,comparison=comp))
        save(OUT/'summary.json',summary); report(summary)
    # Independent final reread of every saved circuit (including all raw screens).
    count=0
    for path in OUT.rglob('*.circ.txt'):
        verify(parse(path),'invsbox'); count+=1
    summary.update(status='complete',final_verified_saved_circuits=count)
    save(OUT/'summary.json',summary); report(summary)
    print((OUT/'comparison.txt').read_text(),flush=True)

if __name__=='__main__': main()
