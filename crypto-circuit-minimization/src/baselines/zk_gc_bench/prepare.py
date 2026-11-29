#!/usr/bin/env python3
"""Export, independently evaluate, and bind deterministic SHA-256 vectors."""
import collections, hashlib, json, random, shutil, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'src'))
from export_bristol import export
from sha256_verify import compression, IV, padded
WORK = Path('/tmp/emp-bench')
OUT = WORK / 'circuits'

def bits(words):
    return [(w >> b) & 1 for w in words for b in range(32)]

def read(path):
    lines = path.read_text().splitlines()
    ng, nw = map(int, lines[0].split())
    ni = sum(map(int, lines[1].split()[1:]))
    no = sum(map(int, lines[2].split()[1:]))
    gates = []
    defined = set(range(ni))
    for line in lines[3:]:
        if not line.strip(): continue
        t = line.split(); arity, fanout = map(int, t[:2]); args = list(map(int,t[2:-2])); dest = int(t[-2]); op = t[-1]
        assert fanout == 1 and arity == len(args) == (1 if op == 'INV' else 2)
        assert op in ('AND','XOR','INV') and all(a in defined for a in args)
        assert dest not in defined and 0 <= dest < nw
        defined.add(dest); gates.append((op,args,dest))
    assert len(gates)==ng and all(i in defined for i in range(nw-no,nw))
    return ng,nw,ni,no,gates

def evaluate(parsed, inputs):
    ng,nw,ni,no,gates=parsed; v=inputs+[0]*(nw-ni)
    for op,args,d in gates:
        v[d] = (v[args[0]]^1) if op=='INV' else (v[args[0]]&v[args[1]]) if op=='AND' else v[args[0]]^v[args[1]]
    return v[-no:]

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    specs=[('bristol_variable',None,22573),('nist_variable',WORK/'nist/data/slp/sha/sha256-iv256+input512.slp',22632),('v4_variable',next((ROOT/'circuits/track8_sha256').glob('*v4-nextgen-a22246-*.gz')),22246),('nist_fixed',WORK/'nist/data/slp/sha/sha256-input512.slp',22385),('v4_fixed',next((ROOT/'circuits/track8_sha256').glob('*v4-nextgen-a21776-*.gz')),21776)]
    results=[]
    for name,source,ands in specs:
        path=OUT/(name+'.fashion')
        original=None
        naive_stats=None
        if source:
            original=export(source,path)
            naive_path=OUT/(name+'.naive.fashion')
            export(source,naive_path,naive=True)
            np=read(naive_path)
            naive_stats=dict(num_gate=np[0],counts=dict(collections.Counter(g[0] for g in np[-1])))
        else:
            source=WORK/'emp-tool/emp-tool/circuits/files/bristol_fashion/sha256.txt'
            shutil.copyfile(source,path)
        p=read(path); counts=dict(collections.Counter(g[0] for g in p[-1])); assert counts['AND']==ands
        variable='variable' in name; rng=random.Random(0x5A2562026+variable)
        vectors=[]
        for i in range(32):
            # Sixteen one-block messages anchor directly to hashlib; sixteen
            # arbitrary blocks/IVs exercise the compression interface.
            message=bytes(rng.getrandbits(8) for _ in range(i*3%56))
            block=padded(message) if i<16 else bytes(rng.getrandbits(8) for _ in range(64))
            iv=IV if i<16 or not variable else tuple(rng.getrandbits(32) for _ in range(8))
            digest=compression(block,iv)
            if i<16: assert b''.join(w.to_bytes(4,'big') for w in digest)==hashlib.sha256(message).digest()
            words=[int.from_bytes(block[j:j+4],'big') for j in range(0,64,4)]
            inp=bits(list(iv)+words if variable else words)
            exp=bits(digest)
            if name.startswith('bristol'):
                inp=bits(words[::-1]+list(iv)[::-1]); exp=bits(digest[::-1])
            elif not variable:
                order=[96,64,160,161]+[b for b in range(256) if b not in (96,64,160,161)]
                exp=[exp[b] for b in order]
            assert evaluate(p,inp)==exp, (name,i)
            if original:
                val=original.evaluate(inp)
                assert [val[o] for o in original.outputs]==exp
            vectors.append((''.join(map(str,inp)),''.join(map(str,exp))))
        (OUT/(name+'.vectors')).write_text('\n'.join(a+' '+b for a,b in vectors)+'\n')
        # EMP BristolFormat has an older two-input header. Only the header changes.
        lines=path.read_text().splitlines()
        (OUT/(name+'.txt')).write_text(lines[0]+f'\n{p[2]} 0 {p[3]}\n\n'+'\n'.join(lines[3:])+'\n')
        row=dict(name=name,interface='variable' if variable else 'fixed',num_gate=p[0],num_wire=p[1],counts=counts,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),fashion_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),emp_sha256=hashlib.sha256((OUT/(name+'.txt')).read_bytes()).hexdigest(),vectors_sha256=hashlib.sha256((OUT/(name+'.vectors')).read_bytes()).hexdigest(),python_vectors=32,hashlib_vectors=16,status='PASS')
        row['lowering']='polarity' if original else 'bundled Bristol unchanged'
        if naive_stats: row['naive']=naive_stats
        results.append(row); print(name,counts,'32 vectors PASS',flush=True)
    (OUT/'manifest.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__': main()
