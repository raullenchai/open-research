#!/usr/bin/env python3
"""Refresh bound proof statuses from saved certificates, without running solvers.

Optionally import newly finished certificates with --proof-dir PATH. A status
applies only to the matching decompressed circuit hash. No certification is
inferred from metrics, counters, or reports for other artifacts.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
P=Path(__file__).resolve().parent

def digest(raw):return hashlib.sha256(raw).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--proof-dir',type=Path)
    args=ap.parse_args()
    evidence=json.loads((P/'evidence.json').read_text())
    master=json.loads((P.parent/'reports/master_verification.json').read_text())
    assert master['status']=='PASS'
    for r in evidence['supporting']:
        match=next(x for x in master['records'] if x['sha256']==r['sha256'])
        assert match['status']=='PASS' and match['proof']['universal']
        r.update(metrics=match['metrics'],proof=match['proof'],artifact=match['path'])
    specs=[('fixedV4',512,21776),('fixedV3',512,21899),('fixedGate',512,21943),('fixedStrict',512,22366),('fixedV2Min',512,21942),('fixedCertifiedGate',512,21961),
           ('variableV4',768,22246),('variableGate',768,22316),('variableStrict',768,22530),
           ('keccak',1600,38400),('keccakDepth',1600,38400),('ascon',320,3840)]
    snapshots=P.parent/'reports/formal-equiv'
    imported={}
    if args.proof_dir:
        for f in args.proof_dir.rglob('certificate.json'):
            d=json.loads(f.read_text()); imported[d['sha256']]=d
    proofs=[]
    for key,bits,and_count in specs:
        candidates=[r for r in master['records'] if r['metrics']['AND']==and_count and r['kind']=={512:'sha-fixed',768:'sha-variable',1600:'keccak',320:'ascon'}[bits]]
        if key in ('keccak','keccakDepth'):candidates=[r for r in candidates if r['metrics']['Gates']==(176640 if key=='keccak' else 261120)]
        r=candidates[0];cp=snapshots/(r['sha256']+'.json.gz')
        raw=gzip.decompress((P.parent/r['path']).read_bytes()) if r['path'].endswith('.gz') else (P.parent/r['path']).read_bytes()
        assert digest(raw)==r['sha256']
        if r['sha256'] in imported:
            d=imported[r['sha256']];d['file']=r['path']
            cp.write_bytes(gzip.compress((json.dumps(d,indent=2)+'\n').encode(),mtime=0))
        d=json.loads(gzip.decompress(cp.read_bytes()))
        assert d['sha256']==r['sha256'] and d['input_bits']==bits
        if d['status']=='UNIVERSALLY_EQUIVALENT':
            assert d.get('continuity') and d.get('batches')
            assert all(b['status']=='UNSAT' for b in d['batches'])
        proofs.append(dict(key=key,artifact=r['path'],sha256=r['sha256'],status=d['status'],input_bits=bits,
            lemmas=d['lemmas'],error=d.get('error'),proof_trust=d.get('proof_trust'),
            seconds=d.get('seconds'),metrics=r['metrics'],certificate_sha256=digest(gzip.decompress(cp.read_bytes())),
            unsat_obligations=sum(len(b['obligations']) for b in d['batches'] if b['status']=='UNSAT'),
            **({'rejected_cut_pairs':len(d['rejected_cut_pairs'])} if 'rejected_cut_pairs' in d else {})))
    for p in proofs:
        cp=snapshots/(p['sha256']+'.json.gz')
        d=json.loads(gzip.decompress(cp.read_bytes()))
        p['certificate']=cp.relative_to(P.parent).as_posix()
        p['drat_checked']=d.get('drat_checked',False)
        p['provenance_note']='Archived single-run certificate; not evidence of two-machine execution.'
        for field in ('checker_sha256','drat_trim_sha256','python_version'):
            if field in d:p[field]=d[field]
        if p['drat_checked']:
            assert all(b.get('drat_checked') for b in d['batches'])
            p['drat_verified_batches']=len(d['batches'])
        else:p['provenance_note']='Archived prior checker snapshot; no DRAT replay.'
    evidence['proofs']=proofs
    from check_release_evidence import validate
    evidence['v7_release']=validate()
    for key in ('v4_ablation','column_cell_lower_bounds','abc_benchmark','mockturtle_xag_benchmark','mockturtle_xag_resub_benchmark'):
        raw=(P.parent/evidence[key]['artifact']).read_bytes()
        evidence[key]['sha256']=digest(raw)
        if 'results' in evidence[key]: evidence[key]['results']=json.loads(raw)
    for n in evidence['negative_controls']:
        if n['kind']=='sha256_deep_bdd':
            path=P.parent/'reports/formal-equiv/negative-controls/sha256_deep_bdd.json'
            d=json.loads(path.read_text())
            n.update(artifact=path.relative_to(P.parent).as_posix(),sha256=digest(path.read_bytes()),
                     status=d['status'],gate=d['gate'],source_line=d['source_line'],
                     full_circuit_counterexample_verified=d['full_circuit_counterexample_verified'])
    evidence.update(archived_offline_audit_seconds=master['elapsed_seconds'],archived_offline_audit_status=master['status'],archived_offline_audit_sha256=digest((P.parent/'reports/master_verification.json').read_bytes()))
    (P/'evidence.json').write_text(json.dumps(evidence,indent=2)+'\n')
    print('PASS: supporting audit bindings; twelve per-artifact certificate statuses refreshed; no solver run')
    import generate_metrics
    generate_metrics.main()
if __name__=='__main__':main()
