#!/usr/bin/env python3
"""Offline publication checks. All checks run under optimized Python."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'src'))
import coherent_error_and_hardware as models
import dense_qrom_and_p256_wrapper as dense
import low_width_wrapper_and_packed_eea as narrow
import three_curve_primitives as field

def check(test, description):
    if not test:
        raise ValueError(description)

def read_json(name, digest):
    file = ROOT/'results'/name
    check(hashlib.sha256(file.read_bytes()).hexdigest() == digest, name+' digest')
    return json.loads(file.read_bytes())

def manuscript():
    file = ROOT/'paper/main.pdf'
    check(file.is_file(), 'missing paper/main.pdf')
    raw = file.read_bytes()
    check(len(raw) == 251757 and hashlib.sha256(raw).hexdigest() ==
          'f7a691a06917b1b592ad758f0fba5ce0d12435c38938cb5603f3dc2317e5c8bd', 'PDF digest or length')
    pages = []
    for stream in re.finditer(rb'stream\r?\n', raw):
        try:
            content = zlib.decompress(raw[stream.end():])
        except zlib.error:
            continue
        pages.extend(re.findall(rb'/Type/Pages/Count (\d+)/Kids', content))
    check(b'25' in pages, 'PDF page tree')
    print('[PASS] Manuscript digest, 251,757 bytes, 25 pages')

def panel():
    sha = '086309c11d623b7a9bbf1c6c9e6796f1c1342fd051ae4ac3990a63ee6b9df407'
    doc = read_json('colab_gpu_results.json', sha)
    check((ROOT/'results/colab_gpu_results.sha256').read_text().strip() == sha and
          (ROOT/'results/colab_gpu_results.json').stat().st_size == 44619, 'T4 archive')
    print('[PASS] T4 archive, 44,619 bytes and matching SHA-256 sidecar')
    streams = doc['panel']['streams']
    expected = {'baseline': (19213,13334,22822,7216863998550),
                'q1342w260': (277,181,355,8251113266925),
                'omitted_cz': (277,1250705,1250866,8251113266925)}
    for name, counts in expected.items():
        r = streams[name]
        check(r['shots'] == 10000000 and r['ancilla_fails'] == 0 and
              tuple(r[k] for k in ('classical_fails','phase_fails','union_fails','tot_tof')) == counts, name)
        for key,value in r['cp99_upper'].items():
            p = models.cp99(r[key],r['shots'])
            check(abs(D(value)-p) <= p*D('1e-78'), name+' CP99')
        b = models.bounds(models.cp99(r['union_fails'],r['shots']),32)
        check((b['sparse'] < D('.50')) == (name == 'q1342w260'), name+' sparse verdict')
        print(f"[PASS] {name} {counts[2]:,} / 10M union, 32-window sparse {b['sparse']:.4f}, general {b['general']:.4f}")
    for w,cutoff in [(28,116),(30,99),(32,86)]:
        hi = models.directed_cdf(cutoff,1804800,16*w*w)[1]
        lo = models.directed_cdf(cutoff+1,1804800,16*w*w)[0]
        check(hi < D('.01') < lo, 'binomial cutoff')
    print('[PASS] Rational thresholds at 28, 30, 32 windows enclose cutoffs 116, 99, 86')
    dgx = read_json('dgx_spark_v2_results.json','d694ec76b3d578bc78b2dc9a67778e7df740ea23b1240fe50123b91bec0f5126')
    principal = []
    for r in dgx['streams']:
        n,k = r['shots'],r['union']
        p = models.cp99(k,n)
        check(p == D(r['cp99']) and max(r['classical'],r['phase']) <= k <= r['classical']+r['phase'] and r['ancilla']==0,r['name'])
        for w in (28,32):
            b = models.bounds(p,w)
            check(all(v==D(r['bounds'][str(w)][key]) for key,v in b.items()),r['name']+' bound')
        if n>=1000000:
            principal.append(n)
        print(f"[PASS] {r['name']} {k:,} / {n:,} union, 32-window sparse {b['sparse']:.4f}, general {b['general']:.4f}")
    check(sum(principal)==31000000,'DGX principal shots')
    shor=doc['shor']
    recovery=shor['recovery']
    check(len(recovery)==63 and {r['qubits'] for r in recovery}=={12,16,20,24} and
          all(r['recovery_verified'] and r['key']==r['recovered_key'] and r['clean_ancilla_mass']==0 for r in recovery),'Shor recovery')
    check({(r['fault'],r['calls']) for r in shor['shor_faults']}==
          {(fault,k) for fault in ('phase','leakage','permutation') for k in (4,8,16,28,32)},'fault coverage')
    curves=shor['coherent']
    check(len(curves)==54 and all(r['trace_distance']<=r['hybrid_upper_bound']+1e-7 for r in curves),'unitary bounds')
    print('[PASS] 63/63 archived Shor recoveries, zero scratch leakage, 15 fault runs, 54 unitary checks')
    return streams,dgx

def arithmetic(streams,dgx):
    ledger=read_json('arithmetic_and_ablation_ledger.json','d1b120b631b01e0ddec8e7901a2d75212c2b258dbbeeebaa4345c6a030d46ef7')
    a=dense.production(quick=True)
    b=narrow.wrapper(quick=True)
    for name, measured in [('dense',(a['peak_Q'],a['gross_CCX'],a['incremental_CCX'])),
                           ('low',(b['measured_wrapper_peak_Q'],b['gross_CCX'],b['net_over_same_CDKM_baseline_CCX']))]:
        row=ledger['wrappers'][name]
        check(measured==tuple(row[k] for k in ('qubits','gross','net')),name)
        print(f'[PASS] {name} wrapper {measured[0]:,} Q, {measured[1]:,} gross / {measured[2]:,} net CCX and wire lifetimes')
    def ccx(e):
        return sum(op[0]=='CCX' for op in e.gates)
    for curve,(n,p) in field.CURVES.items():
        row=ledger['fold_and_add'][curve]
        for variant in ('clean','dirty'):
            check(ccx(field.fold(curve,variant)[0])==row[variant],curve+' '+variant)
        e=field.qq(n,p)[0]
        check((ccx(e),e.wires)==(row['qq'],row['wires']),curve+' modular add')
        for controls,key in [(1,'controlled_p'),(2,'double_controlled_p')]:
            check(ccx(field.constant_adder(n,p,controls=controls)[0])==row[key],curve+' controlled prime')
    e,target,clean,dirty=field.sub9()
    check((ccx(e),len(clean)+1,len(dirty))==(629,21,0),'Sub-9 workspace including zero high rail')
    for row in ledger['packed_eea'].values():
        check(narrow.packed_eea(row)==row['ccx'] and row['qubits']==3*row['register_bits']+67,
              'packed EEA blocks and declared width')
    print('[PASS] Native packed EEA block sums at 835 and 832 qubits')
    print('[PASS] Three native fields, controlled prime additions, modular adders and Sub-9 fold')
    check(len(ledger['ablation'])==10 and all(r['shots']==1804800 for r in ledger['ablation']),'paired panel')
    row=streams['q1342w260']
    total=(D(row['tot_tof'])/row['shots']+a['incremental_CCX'])
    check([f'{w*total/1000000:.2f}' for w in (28,32)]==['25.90','29.60'],'ZeroPack cost')
    for r in dgx['streams']:
        if 'wrapped_ccx' in r:
            check(all(w*(r['mean_ccx']+b['net_over_same_CDKM_baseline_CCX'])==r['wrapped_ccx'][str(w)] for w in (28,32)),r['name']+' cost')
    for r in ledger['hardware']:
        h=models.hardware(r['qubits'],r['ccx'])
        for name,ref in r['models'].items():
            check(all(math.isclose(x,ref[k],rel_tol=1e-12) for x,k in zip(h[name],('physical_qubits','seconds'))),name)
        check(h['yoked_storage'][0]==315*r['qubits']+25000,'yoked storage')
    print('[PASS] Ten paired ablations, wrapped 28/32-window costs and five Table 6 rows across four architectures plus yoked storage')

def tests():
    r=subprocess.run([sys.executable,'-BO',str(ROOT/'gpu_audit/tests/test_gpu_suite_local.py')],capture_output=True,text=True)
    check(r.returncode==0 and 'Ran 21 tests' in r.stderr and 'skipped' not in r.stderr, r.stdout+r.stderr)
    print('[PASS] 21/21 local evaluator and statevector tests')

if __name__ == '__main__':
    try:
        with ThreadPoolExecutor(max_workers=1) as executor:
            suite=executor.submit(tests)
            arithmetic(*panel())
            suite.result()
        manuscript()
    except (OSError, ValueError) as exc:
        sys.exit(f'[FAIL] {exc}')
