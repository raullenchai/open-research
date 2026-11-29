#!/usr/bin/env python3
"""Fail-closed audit of the completed campaign and attach build provenance."""
import hashlib, json, statistics, subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
WORK=Path('/tmp/emp-bench')
p=ROOT/'reports/zk_gc_benchmark.json'
r=json.loads(p.read_text())
assert r['status']=='PASS'
assert len(r['runs']) == 180 and len(r['summaries']) == 30
expected={(p,c['name'],n,i) for p in ('zk','sh2pc') for c in r['circuits'] for n in (1,64,256) for i in range(6)}
assert {(x['protocol'],x['circuit'],x['N'],x['iteration']) for x in r['runs']} == expected
assert all(x['warmup'] == (x['iteration']==0) for x in r['runs'])
for c in r['circuits']:
    for field,suffix in [('fashion_sha256','.fashion'),('emp_sha256','.txt'),('vectors_sha256','.vectors')]:
        assert hashlib.sha256((WORK/'circuits'/(c['name']+suffix)).read_bytes()).hexdigest()==c[field]
    assert c['status']=='PASS' and c['python_vectors']==32
    assert c['num_gate']==sum(c['counts'].values())
    if 'naive' in c: assert c['naive']['counts']['AND']==c['counts']['AND']
    for row in r['runs']:
        if row['circuit']!=c['name']: continue
        for party in row['parties']:
            assert party['status']=='PASS' and party['plaintext_vectors']==32
            assert party['num_gate']==c['num_gate'] and party['num_wire']==c['num_wire']
            assert all(party[k]==c['counts'][k] for k in ('AND','XOR','INV'))
            assert 0<party['setup_ms']<party['wall_ms'] and party['bytes_sent']>0
for row in r['summaries']:
    rows=[x for x in r['runs'] if all(x[k]==row[k] for k in ('protocol','circuit','N'))]
    assert len(rows)==6 and sorted(x['iteration'] for x in rows)==list(range(6))
    for i in range(2):
        for metric in ('wall_ms','setup_ms','bytes_sent'):
            values=[x['parties'][i][metric] for x in rows if not x['warmup']]
            assert statistics.median(values)==row['parties'][i][metric]['median']
            assert statistics.stdev(values)==row['parties'][i][metric]['stdev']
for delta in r['deltas']:
    matching=[x for x in r['summaries'] if x['protocol']==delta['protocol'] and x['N']==delta['N']]
    v4=next(x for x in matching if x['circuit']==delta['circuit'])
    base=next(x for x in matching if x['circuit']==delta['baseline'])
    for i in range(2):
        for metric in ('wall_ms','bytes_sent'):
            assert delta['parties'][i][metric]==100*(v4['parties'][i][metric]['median']/base['parties'][i][metric]['median']-1)
r['circuit_deltas']=[]
for name,baseline in [('v4_variable','bristol_variable'),('v4_variable','nist_variable'),('v4_fixed','nist_fixed')]:
    a=next(c for c in r['circuits'] if c['name']==name)
    b=next(c for c in r['circuits'] if c['name']==baseline)
    r['circuit_deltas'].append(dict(circuit=name,baseline=baseline,percent={**{k:100*(a[k]/b[k]-1) for k in ('num_gate','num_wire')},**{k:100*(a['counts'][k]/b['counts'][k]-1) for k in ('AND','XOR','INV')}}))
r['binary_sha256']={name:hashlib.sha256((WORK/name).read_bytes()).hexdigest() for name in ('bench_emp_zk','bench_emp_sh2pc')}
for repo,commit in r['commits'].items():
    assert subprocess.check_output(['git','-C',str(WORK/repo),'rev-parse','HEAD'],text=True).strip()==commit
    # Ignore untracked generated crypto-circuit blobs; tracked protocol source must be pristine.
    assert not subprocess.check_output(['git','-C',str(WORK/repo),'diff','HEAD','--'],text=True).strip()
r['build']=dict(cmake=subprocess.check_output(['cmake','--version'],text=True).splitlines()[0],compiler_flags='-O3 -std=c++17 -march=armv8-a+simd+crypto+crc -pthread (harness); upstream Release flags for libraries',openssl=subprocess.check_output(['/opt/homebrew/opt/openssl@3/bin/openssl','version'],text=True).strip(),protocol_source_patches=False,cmake_compatibility='CMAKE_POLICY_VERSION_MINIMUM=3.5; CMAKE_INSTALL_NAME_DIR points to scratch install/lib',source='official upstream repositories pinned by commit')
for source in [ROOT/'src/export_bristol.py',ROOT/'src/verifier.py',ROOT/'src/sha256_verify.py',*Path(__file__).parent.iterdir()]:
    if source.is_file(): r['source_sha256'][str(source.relative_to(ROOT))]=hashlib.sha256(source.read_bytes()).hexdigest()
r['audit']=dict(status='PASS',sessions=len(r['runs']),timed_sessions=sum(not x['warmup'] for x in r['runs']),warmup_sessions=sum(x['warmup'] for x in r['runs']),party_observations=2*len(r['runs']),checks='all counts, artifact hashes, pinned pristine protocol sources, session coverage, medians, sample standard deviations')
# Report schema values and source names must not expose private local paths/hosts.
serialized=json.dumps(r,indent=2)+'\n'
assert ('/' + 'Users/') not in serialized and ('/' + 'private/') not in serialized
p.write_text(serialized)
print(f"PASS: {len(r['runs'])} paired sessions; hashes, counts, summaries, and pristine upstream sources audited")
