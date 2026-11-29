#!/usr/bin/env python3
"""Run fresh paired TCP sessions, retain raw observations, summarize matched baselines."""
import datetime, hashlib, json, os, platform, random, socket, statistics, subprocess, tempfile, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
WORK=Path('/tmp/emp-bench')

def command(args): return subprocess.check_output(args,text=True).strip()
def run_pair(protocol,circuit,n,iteration):
    key=f'{protocol}-{circuit}-{n}-{iteration}'
    with socket.socket() as s:
        s.bind(('127.0.0.1',0)); port=s.getsockname()[1]
    session=Path(tempfile.mkdtemp(prefix=key+"-",dir=WORK))
    (session/"data").mkdir()
    procs=[]; logs=[]
    try:
        for party in (1,2):
            log=open(WORK/(key+f'-{party}.log'),'w'); logs.append(log)
            result=WORK/(key+f'-{party}.json')
            result.unlink(missing_ok=True)
            args=[str(WORK/f'bench_emp_{protocol}'),str(party),str(port),str(WORK/'circuits'/f'{circuit}.txt'),str(WORK/'circuits'/f'{circuit}.vectors'),str(n),str(result)]
            procs.append(subprocess.Popen(args,cwd=session,stdout=log,stderr=subprocess.STDOUT))
            if party==1: time.sleep(.1)
        deadline=time.monotonic()+180
        for p in procs:
            rc=p.wait(timeout=max(1,deadline-time.monotonic()))
            if rc: raise RuntimeError(f'{key}: exit {rc}; inspect scratch logs')
        parties=[json.loads((WORK/(key+f'-{p}.json')).read_text()) for p in (1,2)]
        assert all(p['status']=='PASS' for p in parties)
        return dict(protocol=protocol,circuit=circuit,N=n,iteration=iteration,warmup=iteration==0,parties=parties)
    finally:
        for p in procs:
            if p.poll() is None: p.kill(); p.wait()
        for log in logs: log.close()

def main():
    circuits=json.loads((WORK/'circuits/manifest.json').read_text())
    metadata=dict(cpu=command(['sysctl','-n','machdep.cpu.brand_string']),os=platform.system()+' '+platform.mac_ver()[0],architecture=platform.machine(),logical_cpus=os.cpu_count(),memory_bytes=int(command(['sysctl','-n','hw.memsize'])),clang=command(['clang++','--version']).splitlines()[0])
    pins={r:command(['git','-C',str(WORK/r),'rev-parse','HEAD']) for r in ('emp-tool','emp-ot','emp-zk','emp-sh2pc','nist')}
    report=dict(schema_version=1,started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),hardware=metadata,commits=pins,circuits=circuits,methodology=dict(transport='local TCP loopback; two separate processes',clock='steady_clock',scope='fresh setup + private input + N independent compressions + PUBLIC digest checks + protocol finalization + completion barrier; excludes parsing, plaintext audit, connection and process launch',network='NetIO.counter: exact application bytes sent; excludes TCP/IP framing and two direct one-byte sync barriers per party',zk='emp-zk Boolean QuickSilver, one thread, all inputs owned by prover',gc='emp-sh2pc Half-Gates, first half input bits owned by garbler, second half by evaluator',vectors='32 deterministic vectors cycling for batches; all 32 EMP plaintext checked in each process before timing',lowering='Identical polarity propagation for all four SLP circuits; bundled Bristol circuit unchanged; AND counts preserved; no EQW support in BristolFormat',statistics='5 timed fresh sessions after 1 warmup per configuration; sample standard deviation; no outlier removal',order_seed=20261129,delta='100 * (v4 median / baseline median - 1); negative is reduction',limits='Single host loopback measurements, shared CPU scheduling, no WAN inference; fixed-IV computes one compression, hashlib checks use pre-padded messages'),runs=[],summaries=[],deltas=[])
    destination=ROOT/'reports/zk_gc_benchmark.json'
    def save(): destination.write_text(json.dumps(report,indent=2)+'\n')
    rng=random.Random(20261129)
    for n in (1,64,256):
        configs=[(p,c['name']) for p in ('zk','sh2pc') for c in circuits]
        # Round-robin randomized circuit/protocol order reduces temporal drift.
        for iteration in range(6):
            rng.shuffle(configs)
            for protocol,name in configs:
                row=run_pair(protocol,name,n,iteration); report['runs'].append(row);save()
                print(protocol,name,n,iteration,' '.join(f"P{p['party']}={p['wall_ms']:.2f}ms/{p['bytes_sent']}B" for p in row['parties']),flush=True)
    for protocol in ('zk','sh2pc'):
        for c in circuits:
            for n in (1,64,256):
                rows=[r for r in report['runs'] if r['protocol']==protocol and r['circuit']==c['name'] and r['N']==n and not r['warmup']]
                if not rows: continue
                assert len(rows)==5
                summary=dict(protocol=protocol,circuit=c['name'],N=n,parties=[])
                for index in range(2):
                    metrics={}
                    for metric in ('wall_ms','setup_ms','bytes_sent'):
                        values=[r['parties'][index][metric] for r in rows]
                        metrics[metric]=dict(median=statistics.median(values),stdev=statistics.stdev(values),min=min(values),max=max(values))
                    summary['parties'].append(dict(party=index+1,**metrics))
                report['summaries'].append(summary)
    for row in report['summaries']:
        if not row['circuit'].startswith('v4_'): continue
        interface=row['circuit'].split('_')[1]
        for base in (['bristol_variable','nist_variable'] if interface=='variable' else ['nist_fixed']):
            other=next(r for r in report['summaries'] if r['protocol']==row['protocol'] and r['N']==row['N'] and r['circuit']==base)
            report['deltas'].append(dict(protocol=row['protocol'],N=row['N'],circuit=row['circuit'],baseline=base,parties=[dict(party=i+1,**{m:100*(row['parties'][i][m]['median']/other['parties'][i][m]['median']-1) for m in ('wall_ms','bytes_sent')}) for i in range(2)]))
    report['source_sha256']={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [ROOT/'src/export_bristol.py',ROOT/'src/verifier.py',ROOT/'src/sha256_verify.py',*Path(__file__).parent.glob('*.py'),*Path(__file__).parent.glob('*.h'),*Path(__file__).parent.glob('*.cpp'),*Path(__file__).parent.glob('*.sh')]}
    report['finished_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();report['status']='PASS';save()
    print('\nProtocol Circuit N P1 median(ms) P2 median(ms) P1 bytes P2 bytes')
    for r in report['summaries']:
        a,b=r['parties'];print(r['protocol'],r['circuit'],r['N'],f"{a['wall_ms']['median']:.3f}",f"{b['wall_ms']['median']:.3f}",a['bytes_sent']['median'],b['bytes_sent']['median'])
if __name__=='__main__':main()
