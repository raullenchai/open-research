#!/usr/bin/env python3
"""Exact, reproducible GF multiplier experiment. Writes only --out (default owned report dir).
All rank-one tensor terms are (A mask, B mask, output mask), coefficient 0 is LSB.
Search results are upper bounds, never optimality claims. No third-party Python packages.
"""
import argparse
import collections
import hashlib
import itertools
import json
import pathlib
import random
import subprocess
import sys
import time
import functools
sys.dont_write_bytecode = True
import verifier as V

ROOT = pathlib.Path(__file__).resolve().parent
FIELDS = [('gf64-630-mult', 6, 0x49, 5), ('gf128-730-mult', 7, 0x89, 5),
          ('gf128-740-mult', 7, 0x91, 5), ('gf256-84310-mult', 8, 0x11b, 6)]


def mod(a, p):
    while a.bit_length() >= p.bit_length():
        a ^= p << (a.bit_length() - p.bit_length())
    return a


def pmul(a, b):
    c = 0
    while b:
        if b & 1: c ^= a
        a <<= 1
        b >>= 1
    return c


def truth(n, poly):
    """All assignments packed into Python integers; lane index = A + (B << n).
    Independent shift-and-reduce field multiplication, not tensor evaluation.
    """
    count = 1 << (2*n)
    mask = (1 << count) - 1
    ins = [(mask // ((1 << (1 << i)) + 1)) << (1 << i) for i in range(2*n)]
    a, out = ins[:n], [0]*n
    for b in ins[n:]:
        out = [c ^ (x & b) for c, x in zip(out, a)]
        carry = a[-1]
        a = [0] + a[:-1]
        a = [x ^ (carry if (poly >> i) & 1 else 0) for i, x in enumerate(a)]
    return ins, out, mask


def audit(c, n, poly, reference, table):
    start = time.perf_counter()
    ins, want, mask = table
    if len(c.inputs) != 2*n or len(c.outputs) != n: raise ValueError('interface mismatch')
    got = c.evaluate(ins, mask)
    if [got[w] for w in c.outputs] != want: raise ValueError('exhaustive polynomial mismatch')
    ref = reference.evaluate(ins, mask)
    if [got[w] for w in c.outputs] != [ref[w] for w in reference.outputs]:
        raise ValueError('exhaustive baseline mismatch')
    V.check_claims(c)
    metrics = c.metrics()
    if metrics['AND-depth'] != 1 or metrics['XNOR'] or metrics['NOT']:
        raise ValueError('not an AND-depth-one XOR/AND circuit')
    return dict(status='PASS', assignments=1 << (2*n), seconds=time.perf_counter()-start,
                proof='verifier.py parse/evaluate/check_claims/metrics + independent exhaustive polynomial truth table',
                metrics=metrics)


def normalize(terms):
    terms = [tuple(t) for t in terms if all(t)]
    changed = True
    while changed:
        changed = False
        for axis in range(3):
            other = [i for i in range(3) if i != axis]
            groups = {}
            for t in terms:
                key = tuple(t[i] for i in other)
                groups[key] = groups.get(key, 0) ^ t[axis]
            new = []
            for key, value in groups.items():
                if value:
                    t = [0]*3
                    t[axis] = value
                    for i, x in zip(other, key): t[i] = x
                    new.append(tuple(t))
            if len(new) < len(terms): changed = True
            terms = new
    return tuple(sorted(terms))


def check_tensor(terms, n, poly):
    for i in range(n):
        for j in range(n):
            actual = 0
            for a, b, w in terms:
                if (a >> i) & (b >> j) & 1: actual ^= w
            if actual != mod(1 << (i+j), poly): raise ValueError('bilinear basis mismatch')


def extract(c, n):
    forms, atoms, _, ands = c.affine()
    outputs = [forms[o] for o in c.outputs]
    terms = []
    for k, (_, (a, b), _) in enumerate(ands):
        a >>= 1; b >>= 1
        if a >> n: a, b = b, a
        if a >> n or b & ((1 << n)-1) or b >> (2*n): raise ValueError('nonseparable AND')
        w = sum(((f >> (2*n+k+1)) & 1) << j for j, f in enumerate(outputs))
        terms.append((a, b >> n, w))
    return normalize(terms)


def polynomial(a, b, cutoff=1, rng=None, split=None):
    """Recursive Karatsuba, six-product three-way base, and hybrid Mastrovito leaves."""
    size = max(len(a), len(b))
    a = a + [0]*(size-len(a)); b = b + [0]*(size-len(b))
    if size <= cutoff or (rng and size > 1 and rng.random() < .27):
        return [(x, y, 1 << (i+j)) for i,x in enumerate(a) for j,y in enumerate(b) if x and y]
    if size == 3:
        terms = [(a[0],b[0],7), (a[1],b[1],14), (a[2],b[2],28)]
        terms += [(a[0]^a[1],b[0]^b[1],2), (a[0]^a[2],b[0]^b[2],4),
                  (a[1]^a[2],b[1]^b[2],8)]
        return terms
    k = split or (rng.randrange(1,size) if rng else size//2)
    lo = polynomial(a[:k], b[:k], cutoff, rng)
    hi = polynomial(a[k:], b[k:], cutoff, rng)
    width = max(k,size-k)
    aa = [(a[i] if i < k else 0) ^ (a[i+k] if i+k < size else 0) for i in range(width)]
    bb = [(b[i] if i < k else 0) ^ (b[i+k] if i+k < size else 0) for i in range(width)]
    mid = polynomial(aa,bb,cutoff,rng)
    return [(x,y,w^(w<<k)) for x,y,w in lo] + [(x,y,(w<<k)^(w<<(2*k))) for x,y,w in hi] + [(x,y,w<<k) for x,y,w in mid]


def inverse_rows(rows, size):
    rows = [r | (1 << (size+i)) for i,r in enumerate(rows)]
    for i in range(size):
        pivot = next(j for j in range(i,size) if (rows[j] >> i)&1)
        rows[i],rows[pivot] = rows[pivot],rows[i]
        for j in range(size):
            if i != j and (rows[j] >> i)&1: rows[j] ^= rows[i]
    return [r >> size for r in rows]


def crt(n, poly, factors, infinity=False):
    """Polynomial CRT evaluation/interpolation, exact binary matrix inversion."""
    degree = sum(f.bit_length()-1 for f in factors)
    rows, maps = [], []
    for f in factors:
        d = f.bit_length()-1
        ev = [sum(((mod(1 << i,f) >> j)&1) << i for i in range(degree)) for j in range(d)]
        rows += ev; maps.append([r & ((1 << n)-1) for r in ev])
    inv = inverse_rows(rows, degree)
    columns = [mod(sum(((r >> i)&1) << j for j,r in enumerate(inv)),poly) for i in range(degree)]
    terms, offset = [], 0
    for f, mapping in zip(factors,maps):
        for a,b,w in polynomial(mapping,mapping):
            residue = mod(w,f)
            out = 0
            for j in range(len(mapping)):
                if (residue >> j)&1: out ^= columns[offset+j]
            terms.append((a,b,out))
        offset += len(mapping)
    if infinity:
        if degree!=2*n-2: raise ValueError('invalid infinity CRT degree')
        product=1
        for f in factors: product=pmul(product,f)
        terms.append((1<<(n-1),1<<(n-1),mod(product,poly)))
    return normalize(terms)


def flip_search(initial, n, poly, steps, seed):
    """Exact shared-factor flips, two-factor reductions, occasional rank+1 splits.
    Yields only new rank records. Internal graph states are not emitted candidates.
    """
    rng = random.Random(seed)
    current, best = initial, len(initial)
    anchor=initial
    def plus_move(terms):
        i,j=rng.sample(range(len(terms)),2)
        axes=rng.sample(range(3),3); x,y,z=axes
        a,b=list(terms[i]),list(terms[j]); u=a.copy(); v=a.copy(); w=b.copy()
        u[x]^=b[x]
        v[x]=b[x]; v[y]^=b[y]
        w[z]^=a[z]
        return normalize([t for k,t in enumerate(terms) if k not in (i,j)]+[u,v,w])
    for step in range(steps):
        groups = collections.defaultdict(list)
        for i,t in enumerate(current):
            for axis in range(3): groups[axis,t[axis]].append(i)
        options = [v for v in groups.values() if len(v)>1]
        if not options:
            current=plus_move(current if len(current)<best+3 else anchor)
            continue
        i,j = rng.sample(rng.choice(options),2)
        a,b = list(current[i]),list(current[j])
        shared = rng.choice([k for k in range(3) if a[k]==b[k]])
        x,y = [k for k in range(3) if k != shared]
        if rng.randrange(2): x,y = y,x
        # a_s * a_x * a_y + a_s * b_x * b_y
        # = a_s * (a_x+b_x) * a_y + a_s * b_x * (b_y+a_y)
        a[x] ^= b[x]; b[y] ^= a[y]
        current = normalize([t for k,t in enumerate(current) if k not in (i,j)] + [a,b])
        if len(current) < best:
            check_tensor(current,n,poly)
            best = len(current)
            anchor=current
            yield f'flip-{seed}-{step}', current
        if step and step % 1000 == 0:
            current = anchor
        # A rank-increasing move escapes components of the fixed-rank graph.
        if step % 31 == 30 and len(current) < best+3:
            current=plus_move(current)


def symmetric_variants(initial, count, seed):
    """Partial polarization: ab+ba = (a+b)^2 + a^2 + b^2 as tensor forms.
    The notation is formal: first factor always acts on A, second on B.
    """
    pairs=[(a,b,w) for a,b,w in initial if a<b and (b,a,w) in initial]
    for trial in range(count):
        rng=random.Random(seed+trial)
        selected=pairs.copy(); rng.shuffle(selected)
        selected=selected[:1+trial % max(1,len(pairs))]
        current=list(initial)
        for a,b,w in selected:
            if (a,b,w) not in current or (b,a,w) not in current: continue
            current.remove((a,b,w)); current.remove((b,a,w))
            current.extend([(a^b,a^b,w),(a,a,w),(b,b,w)])
        yield f'polar-{trial}',normalize(current)


def arrival_synthesis(c, trials, seed):
    """Resynthesize W by common subexpressions and arrival-aware Huffman trees."""
    needed=set()
    for g in c.gates:
        if g.op=='AND': needed.update(g.args)
    prefix=[]
    for g in reversed(c.gates):
        if g.op=='AND' or g.out in needed:
            prefix.append(g); needed.update(g.args)
    prefix.reverse()
    products=[g.out for g in prefix if g.op=='AND']
    forms,atoms,_,_=c.affine()
    rows=[{i for i in range(len(products)) if (forms[o]>>(len(c.inputs)+i+1))&1} for o in c.outputs]
    depths=dict.fromkeys(c.inputs+['0'],0)
    for g in prefix: depths[g.out]=1+max(depths[a] for a in g.args)
    best={}
    for trial in range(trials):
        rng=random.Random(seed+trial); todo=[set(r) for r in rows]
        names=products.copy(); dd=[depths[w] for w in products]; gs=[]
        def add(i,j):
            k=len(names); name=f'z{k}'; names.append(name); dd.append(1+max(dd[i],dd[j]))
            gs.append(V.Gate('XOR',name,(names[i],names[j]))); return k
        while True:
            freq=collections.Counter(pair for row in todo for pair in itertools.combinations(sorted(row),2))
            choices=[(pair,f) for pair,f in freq.items() if f>1]
            if not choices: break
            # Vary the cost of late common subexpressions across deterministic restarts.
            weight=(trial%8)*.24
            pair,f=max(choices,key=lambda item:(item[1]-weight*max(dd[x] for x in item[0]),rng.random()))
            i,j=pair; k=add(i,j)
            for row in todo:
                if i in row and j in row: row.difference_update(pair); row.add(k)
        outs=[]
        for row in todo:
            row=list(row)
            while len(row)>1:
                row.sort(key=lambda x:(dd[x],x)); i,j=row[:2]; row=row[2:]+[add(i,j)]
            outs.append(names[row[0]])
        ren=dict(zip(outs,c.outputs)); allg=prefix+gs
        live=set(outs); kept=[]
        for g in reversed(allg):
            if g.out in live: kept.append(g); live.update(g.args)
        allg=[V.Gate(g.op,ren.get(g.out,g.out),tuple(ren.get(a,a) for a in g.args)) for g in reversed(kept)]
        candidate=V.Circuit('gf-arrival',c.inputs,c.outputs,[g.out for g in allg if g.out not in c.outputs],allg)
        m=candidate.metrics(); depth=m['Gate-depth']
        if depth not in best or m['Gates']<best[depth].metrics()['Gates']: best[depth]=candidate
    return list(best.values())


def read_linear(path, expected):
    """Rust permits aliased/duplicate outputs, unlike NCFF verifier declarations.
    Parse this restricted affine transport, prove its complete matrix, then inline.
    """
    inputs = outputs = None; gates=[]
    for raw in path.read_text().splitlines():
        line=raw.strip()
        if line.startswith('Inputs:'): inputs=V.expand(line.split(':',1)[1])
        elif line.startswith('Outputs:'): outputs=V.expand(line.split(':',1)[1])
        elif line.split() and line.split()[0] in V.OPS:
            op,out,*args=line.split()
            if op != 'XOR' or len(args)!=2: raise ValueError('nonlinear/affine layer')
            gates.append((op,out,args))
    values={'0':0}; values.update({w:1<<i for i,w in enumerate(inputs)})
    for op,out,args in gates:
        if out in values: raise ValueError('duplicate assignment')
        values[out]=values[args[0]] ^ values[args[1]]
    if [values[w] for w in outputs] != expected: raise ValueError('linear matrix mismatch')
    return inputs,outputs,gates


class Engine:
    def __init__(self,args):
        self.args=args; self.out=args.out; self.out.mkdir(parents=True,exist_ok=True)
        self.bin=ROOT/'rust-opt/target/release/circuit-opt'; self.calls=0; self.cache={}
    def run(self,kind,src,dst,objective,seconds,cap=None):
        cmd=[str(self.bin),kind,str(src),str(dst),'--mode','rbp-lin' if kind=='linopt' else 'lns',
             '--objective',objective,'--seconds',str(seconds),'--threads',str(self.args.threads),
             '--seed',str(self.args.seed+self.calls)]
        if kind=='circopt': cmd += ['--and-depth','1']
        if cap is not None: cmd += ['--gate-depth',str(cap)]
        result=subprocess.run(cmd,capture_output=True,text=True,timeout=max(30,seconds*5+10))
        self.calls+=1
        with (self.out/'optimizer.jsonl').open('a') as f:
            f.write(json.dumps(dict(command=cmd,returncode=result.returncode,stdout=result.stdout,stderr=result.stderr))+'\n')
        if result.returncode: raise RuntimeError(result.stderr)
    def layer(self,rows,width,objective):
        key=(tuple(rows),width,objective)
        if key in self.cache: return self.cache[key]
        tag=hashlib.sha256(repr(key).encode()).hexdigest()[:20]
        folder=self.out/'layers'; folder.mkdir(exist_ok=True)
        src=folder/(tag+'.matrix'); dst=folder/(tag+'.linear.txt')
        src.write_text(f'{width} {len(rows)}\n'+''.join(''.join(str((r>>i)&1) for i in range(width))+'\n' for r in rows))
        self.run('linopt',src,dst,objective,self.args.layer_seconds)
        layer=read_linear(dst,rows); self.cache[key]=layer
        return layer
    def assemble(self,terms,n,objectives):
        rows=[[t[0] for t in terms],[t[1] for t in terms],
              [sum(((w>>i)&1)<<j for j,(_,_,w) in enumerate(terms)) for i in range(n)]]
        layers=[self.layer(r,n if k<2 else len(terms),obj) for k,(r,obj) in enumerate(zip(rows,objectives))]
        gates=[]; ins=[f'A{i}' for i in range(n)]+[f'B{i}' for i in range(n)]
        def inline(layer, external):
            lin,outs,gs=layer; names=dict(zip(lin,external)); names['0']='0'
            for op,out,args in gs:
                args=tuple(names[a] for a in args)
                if args[0]=='0': names[out]=args[1]; continue
                if args[1]=='0': names[out]=args[0]; continue
                if args[0]==args[1]: names[out]='0'; continue
                wire=f't{len(gates)}'; names[out]=wire; gates.append(V.Gate(op,wire,args))
            return [names[o] for o in outs]
        a=inline(layers[0],ins[:n]); b=inline(layers[1],ins[n:])
        products=[]
        for x,y in zip(a,b):
            w=f't{len(gates)}'; gates.append(V.Gate('AND',w,(x,y))); products.append(w)
        outs=inline(layers[2],products)
        rename=dict(zip(outs,[f'C{i}' for i in range(n)]))
        if len(rename)!=n or any(w in ins or w=='0' for w in outs): raise ValueError('unexpected output alias')
        live=set(outs); kept=[]
        for g in reversed(gates):
            if g.out in live: kept.append(g); live.update(g.args)
        gates=[V.Gate(g.op,rename.get(g.out,g.out),tuple(rename.get(a,a) for a in g.args)) for g in reversed(kept)]
        outputs=[f'C{i}' for i in range(n)]
        return V.Circuit('gf-bilinear',ins,outputs,[g.out for g in gates if g.out not in outputs],gates)


def write_circuit(c,path):
    path.write_text('%NCFF-0.1-2026 (NIST Circuit File Format)\nbegin circuit '+c.name+'\nInputs: '+' '.join(c.inputs)+'\nOutputs: '+' '.join(c.outputs)+'\nInternal: '+' '.join(c.internal)+'\nGateSyntax: GateName Output Inputs\nbegin SLP\n'+''.join(f'{g.op} {g.out} '+ ' '.join(g.args)+'\n' for g in c.gates)+'end SLP\nend circuit\n')


def tower_toom3(poly, root, alpha):
    """GF(64) as a cubic extension of GF(4): five evaluations, 3 AND each.
    Evaluate at 0, 1, omega, omega+1 and infinity, then interpolate over GF(4).
    This is a genuine Toom-3 construction (15 binary multiplications).
    """
    def mul(a,b): return mod(pmul(a,b),poly)
    powers=[1]
    for i in range(4): powers.append(mul(powers[-1],alpha))
    basis=[mul(powers[i],r) for i in range(3) for r in (1,root)]
    inverse=inverse_rows([sum(((v>>j)&1)<<i for i,v in enumerate(basis)) for j in range(6)],6)
    evaluation=[]; operands=[]
    for point in (0,1,2,3,None):
        pp=[1]
        for i in range(4): pp.append(mod(pmul(pp[-1],point or 0),7))
        rows=[]
        for bit in range(2):
            row=0
            for i in range(5):
                for j in range(2):
                    value=(1<<j) if point is None and i==4 else 0 if point is None else mod(pmul(pp[i],1<<j),7)
                    row |= ((value>>bit)&1) << (2*i+j)
            rows.append(row)
        evaluation.extend(rows)
        if point is None: operands.append(inverse[4:6])
        else:
            operands.append([functools.reduce(int.__xor__,(inverse[j] for j in range(6) if (row>>j)&1),0) for row in rows])
    interpolation=inverse_rows(evaluation,10)
    columns=[]
    for k in range(10):
        value=0
        for j,row in enumerate(interpolation):
            if (row>>k)&1: value ^= mul(powers[j//2],root if j%2 else 1)
        columns.append(value)
    terms=[]
    for k,operand in enumerate(operands):
        for a,b,w in polynomial(operand,operand):
            w=mod(w,7); result=0
            for j in range(2):
                if (w>>j)&1: result ^= columns[2*k+j]
            terms.append((a,b,result))
    return normalize(terms)


def constructors(n,p,random_count,seed):
    basis=[1<<i for i in range(n)]
    for cutoff in range(1,n+1):
        for split in sorted({n//2, (n+1)//2}):
            yield f'karatsuba-c{cutoff}-s{split}',normalize((a,b,mod(w,p)) for a,b,w in polynomial(basis,basis,cutoff,split=split))
    for j in range(random_count):
        yield f'hybrid-{j}',normalize((a,b,mod(w,p)) for a,b,w in polynomial(basis,basis,rng=random.Random(seed+j)))
    if n==7:
        yield 'crt-repeated-infinity',crt(n,p,(4,5,7,11,13),infinity=True)
    if n==6:
        for root in (8,9):
            for alpha in (2,4,16,32):
                yield f'toom3-gf4-root{root}-alpha{alpha}',tower_toom3(p,root,alpha)
    factors=[2,3,7,11,13,19,25,31]
    for k in range(1,len(factors)+1):
        for fs in itertools.combinations(factors,k):
            if sum(f.bit_length()-1 for f in fs)==2*n-1:
                yield 'crt-'+'-'.join(map(str,fs)),crt(n,p,fs)


def verify_saved(out):
    """Re-audit every saved multiplier and consolidate all runs under out."""
    result={'fields':{},'scope':'Every .ncff under report root, independently reparsed and exhaustively checked',
            'limitations':['Best found upper bounds, not global minima.']}
    checks=[]
    for name,n,p,cap in FIELDS:
        base=V.parse(ROOT/'nist-circuits/data/slp/gf'/(name+'.slp')); table=truth(n,p)
        records=[]
        for path in sorted(out.rglob('*.ncff')):
            if name not in path.parts: continue
            proof=audit(V.parse(path),n,p,base,table)
            rec=dict(file=str(path.relative_to(out)),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),**proof)
            records.append(rec); checks.append(rec)
        if not records: continue
        baseline=audit(base,n,p,base,table)
        best_and=min(records,key=lambda r:(r['metrics']['AND'],r['metrics']['Gates'],r['metrics']['Gate-depth']))
        best_gates=min(records,key=lambda r:(r['metrics']['Gates'],r['metrics']['Gate-depth']))
        best_matched=min((r for r in records if r['metrics']['Gate-depth']<=cap),key=lambda r:(r['metrics']['Gates'],r['metrics']['Gate-depth']))
        frontier=[]
        for rec in records:
            m=rec['metrics']; key=(m['AND'],m['Gates'],m['Gate-depth'])
            if any(all(x<=y for x,y in zip(k,key)) for k,r in frontier): continue
            frontier=[(k,r) for k,r in frontier if not all(x<=y for x,y in zip(key,k))]
            frontier.append((key,rec))
        tensor_count=0; ranks=set()
        for path in out.rglob('*.tensor.json'):
            if name not in path.parts: continue
            data=json.loads(path.read_text())
            if data['n']!=n or data['polynomial']!=p: raise ValueError('tensor metadata mismatch')
            check_tensor(data['terms'],n,p); tensor_count+=1; ranks.add(len(data['terms']))
        result['fields'][name]=dict(n=n,polynomial=hex(p),baseline=baseline,
            ordering='A0/B0/C0 constant coefficient (LSB); exhaustive lane = A + (B << n)',
            candidates_verified=len(records),decompositions=tensor_count,ranks=sorted(ranks),
            pareto=[r for k,r in sorted(frontier)],best_and=best_and,best_gates=best_gates,best_matched_depth=best_matched,
            strict_improvements=dict(AND=best_and['metrics']['AND']<baseline['metrics']['AND'],
              Gates=best_gates['metrics']['Gates']<baseline['metrics']['Gates'],
              matched_depth=best_matched['metrics']['Gates']<baseline['metrics']['Gates']))
    linear_checks=[]
    for path in sorted(out.rglob('*.matrix')):
        lines=path.read_text().splitlines(); width,count=map(int,lines[0].split())
        rows=[sum(int(bit)<<i for i,bit in enumerate(line)) for line in lines[1:]]
        if len(rows)!=count: raise ValueError('linear matrix row count mismatch')
        transport=path.with_suffix('.linear.txt'); inputs,outputs,gates=read_linear(transport,rows)
        if len(inputs)!=width: raise ValueError('linear matrix input count mismatch')
        linear_checks.append(dict(file=str(transport.relative_to(out)),input_width=width,output_width=count,
            status='PASS',proof='exact GF(2) matrix equality, zero constant offset',
            sha256=hashlib.sha256(transport.read_bytes()).hexdigest()))
    (out/'linear-verification.json').write_text(json.dumps(linear_checks,indent=2)+'\n')
    result['linear_layers_verified']=len(linear_checks)
    result['circuits_verified']=len(checks)
    result['maximum_exhaustive_check_seconds']=max((c['seconds'] for c in checks),default=0)
    result['source_sha256']=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
    result['optimizer_sha256']=hashlib.sha256((ROOT/'rust-opt/target/release/circuit-opt').read_bytes()).hexdigest()
    (out/'verification.json').write_text(json.dumps(checks,indent=2)+'\n')
    (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def self_test(out):
    evidence=[]
    for name,n,p,cap in FIELDS:
        table=truth(n,p); ins,want,mask=table
        # Independent scalar carryless product + long division, all pairs.
        start=time.perf_counter()
        scalar=[mod(pmul(x & ((1<<n)-1),x>>n),p) for x in range(1<<(2*n))]
        packed=[int.from_bytes(bytes((x>>i)&1 for x in scalar),'little') for i in range(n)]
        # Byte lanes convert independently, avoiding the input bit-pattern formula.
        for i,w in enumerate(want):
            expanded=int.from_bytes(bytes((w>>j)&1 for j in range(1<<(2*n))),'little')
            if expanded != packed[i]: raise ValueError('scalar oracle mismatch')
        base=V.parse(ROOT/'nist-circuits/data/slp/gf'/(name+'.slp'))
        audit(base,n,p,base,table)
        bad=V.Circuit(base.name,base.inputs,list(reversed(base.outputs)),base.internal,base.gates)
        try: audit(bad,n,p,base,table)
        except ValueError: pass
        else: raise ValueError('verifier accepted permuted output')
        corrupted=want.copy(); corrupted[0]^=1<<(len(scalar)-1)
        try: audit(base,n,p,base,(ins,corrupted,mask))
        except ValueError: pass
        else: raise ValueError('verifier missed last exhaustive lane')
        evidence.append(dict(field=name,scalar_pairs=len(scalar),scalar_oracle='PASS',
            output_permutation_rejected=True,last_lane_corruption_rejected=True,seconds=time.perf_counter()-start))
    out.mkdir(parents=True,exist_ok=True)
    (out/'self-test.json').write_text(json.dumps(evidence,indent=2)+'\n')
    print('Independent scalar oracle and negative tests passed for all four fields.',flush=True)


def comparison(summary,out):
    lines=['| Field | Baseline AND/XOR/total/depth | Lowest AND (AND/XOR/total/depth) | Lowest total | Lowest total at matched depth |',
           '|---|---:|---:|---:|---:|']
    def metrics(m): return '/'.join(str(m[k]) for k in ('AND','XOR','Gates','Gate-depth'))
    for name,r in summary['fields'].items():
        lines.append('| '+name+' | '+metrics(r['baseline']['metrics'])+' | '+' | '.join(metrics(r[k]['metrics']) for k in ('best_and','best_gates','best_matched_depth'))+' |')
    text='\n'.join(lines)+'\n\nAll results exhaustively verified. These are best found, not proven minima.\n'
    (out/'comparison.md').write_text(text); print(text,flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=pathlib.Path,default=ROOT/'reports/track-a/gf-mult')
    ap.add_argument('--layer-seconds',type=float,default=.08)
    ap.add_argument('--polish-seconds',type=float,default=.15)
    ap.add_argument('--baseline-seconds',type=float,default=3)
    ap.add_argument('--flip-steps',type=int,default=8000)
    ap.add_argument('--random-count',type=int,default=8)
    ap.add_argument('--polar-count',type=int,default=24)
    ap.add_argument('--arrival-trials',type=int,default=48)
    ap.add_argument('--threads',type=int,default=2)
    ap.add_argument('--seed',type=int,default=20261126)
    ap.add_argument('--only',default='')
    ap.add_argument('--constructor-filter',default='')
    ap.add_argument('--tensor-input',type=pathlib.Path)
    ap.add_argument('--verify-only',action='store_true')
    ap.add_argument('--self-test',action='store_true')
    args=ap.parse_args()
    if args.self_test:
        self_test(args.out)
        return
    if args.verify_only:
        comparison(verify_saved(args.out),args.out)
        return
    engine=Engine(args)
    summary={'configuration':{k:str(v) if isinstance(v,pathlib.Path) else v for k,v in vars(args).items()},
             'limitations':['Heuristic upper bounds; no global optimality proof.',
             'verifier.py CLI rejects nonlinear references above 12 inputs; its library evaluator checks the full truth tables instead.',
             'Linear layer transport may alias outputs; exact matrix audit is used before inlining into strict NCFF.'], 'fields':{}}
    start=time.time()
    for name,n,p,cap in FIELDS:
        if args.only and args.only not in name: continue
        folder=args.out/name; folder.mkdir(exist_ok=True)
        basepath=ROOT/'nist-circuits/data/slp/gf'/(name+'.slp'); base=V.parse(basepath)
        assert base.inputs==[f'A{i}' for i in range(n)]+[f'B{i}' for i in range(n)]
        assert base.outputs==[f'C{i}' for i in range(n)]
        t0=time.perf_counter(); table=truth(n,p); setup=time.perf_counter()-t0
        baseline=audit(base,n,p,base,table); baseline['truth_table_setup_seconds']=setup
        print(name,'baseline',baseline,flush=True)
        records=[]; frontier=[]
        def record(c,label,path=None):
            proof=audit(c,n,p,base,table)
            if path is None:
                path=folder/(label+'.ncff'); write_circuit(c,path)
            # Always reparse bytes actually published, not just the in-memory object.
            proof=audit(V.parse(path),n,p,base,table)
            rec=dict(label=label,file=str(path.relative_to(args.out)),**proof)
            rec['sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
            records.append(rec)
            m=proof['metrics']; key=(m['AND'],m['Gates'],m['Gate-depth'])
            if not any(all(x<=y for x,y in zip(k,key)) for k,r in frontier):
                frontier[:]=[(k,r) for k,r in frontier if not all(x<=y for x,y in zip(key,k))]
                frontier.append((key,rec))
                print('  Pareto',label,key,flush=True)
            return rec
        record(base,'baseline')
        for objective in ('gates','depth'):
            for capped in (False,True):
                label=f'baseline-lns-{objective}-{capped}'; dst=folder/(label+'.ncff')
                engine.run('circopt',basepath,dst,objective,args.baseline_seconds,cap if capped else None)
                record(V.parse(dst),label,dst)
        initial=extract(base,n); check_tensor(initial,n,p)
        discovered={'baseline-tensor':initial}
        seen={initial}
        for label,terms in constructors(n,p,args.random_count,args.seed):
            if args.constructor_filter and args.constructor_filter not in label: continue
            check_tensor(terms,n,p)
            if terms not in seen: discovered[label]=terms; seen.add(terms)
        for label,terms in symmetric_variants(initial,args.polar_count,args.seed):
            check_tensor(terms,n,p)
            if terms not in seen: discovered[label]=terms; seen.add(terms)
        if args.tensor_input:
            for path in sorted(args.tensor_input.glob('*.tensor.json')):
                data=json.loads(path.read_text())
                if data['n']!=n or data['polynomial']!=p: continue
                terms=normalize(data['terms']); check_tensor(terms,n,p)
                if terms not in seen: discovered[path.stem]=terms; seen.add(terms)
        seeds=sorted(discovered.items(),key=lambda item:len(item[1]))[:3]+[('baseline-tensor',initial)]
        for index,(label,terms) in enumerate(seeds):
            for flabel,ft in flip_search(terms,n,p,args.flip_steps,args.seed+index):
                if ft not in seen: discovered[label+'-'+flabel]=ft; seen.add(ft)
        print('  discovered',len(discovered),'ranks',sorted(set(map(len,discovered.values()))),flush=True)
        for index,(label,terms) in enumerate(discovered.items()):
            check_tensor(terms,n,p)
            (folder/(label+'.tensor.json')).write_text(json.dumps({'n':n,'polynomial':p,'terms':terms,'basis_pairs_verified':n*n},indent=2)+'\n')
            # All three layers optimized for both objectives; also test mixed compositions.
            arrival=[]
            for objective in ('gates','depth'):
                c=engine.assemble(terms,n,[objective]*3)
                tag=label+'-'+objective
                record(c,tag)
                arrival.extend(arrival_synthesis(c,args.arrival_trials,args.seed+index))
                dst=folder/(tag+'-lns.ncff')
                engine.run('circopt',folder/(tag+'.ncff'),dst,objective,args.polish_seconds)
                record(V.parse(dst),tag+'-lns',dst)
            c=engine.assemble(terms,n,['depth','depth','gates'])
            tag=label+'-mixed'; record(c,tag)
            dst=folder/(tag+'-lns.ncff')
            engine.run('circopt',folder/(tag+'.ncff'),dst,'gates',args.polish_seconds,cap if c.metrics()['Gate-depth']<=cap else None)
            record(V.parse(dst),tag+'-lns',dst)
            for j,c in enumerate(arrival):
                tag=label+f'-arrival-{j}'; record(c,tag)
                dst=folder/(tag+'-lns.ncff')
                engine.run('circopt',folder/(tag+'.ncff'),dst,'gates',args.polish_seconds,cap if c.metrics()['Gate-depth']<=cap else None)
                record(V.parse(dst),tag+'-lns',dst)
        best_and=min(records,key=lambda r:(r['metrics']['AND'],r['metrics']['Gates'],r['metrics']['Gate-depth']))
        best_gates=min(records,key=lambda r:(r['metrics']['Gates'],r['metrics']['Gate-depth']))
        best_matched=min((r for r in records if r['metrics']['Gate-depth']<=cap),key=lambda r:(r['metrics']['Gates'],r['metrics']['Gate-depth']))
        # Independently reread and recheck every Pareto result at sweep completion.
        for _,r in frontier: audit(V.parse(args.out/r['file']),n,p,base,table)
        summary['fields'][name]=dict(n=n,polynomial=hex(p),ordering='A0/B0/C0 constant coefficient (LSB); lane = A + (B << n)',
            baseline=baseline,decompositions=len(discovered),ranks=sorted(set(map(len,discovered.values()))),
            candidates_verified=len(records),pareto=[r for _,r in sorted(frontier)],best_and=best_and,best_gates=best_gates,best_matched_depth=best_matched,
            strict_improvements=dict(AND=best_and['metrics']['AND']<baseline['metrics']['AND'],
              Gates=best_gates['metrics']['Gates']<baseline['metrics']['Gates'],
              matched_depth=best_matched['metrics']['Gates']<baseline['metrics']['Gates']))
        (folder/'audits.json').write_text(json.dumps(records,indent=2)+'\n')
        summary['elapsed_seconds']=time.time()-start; summary['optimizer_calls']=engine.calls
        (args.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    comparison(summary,args.out)

if __name__=='__main__': main()
