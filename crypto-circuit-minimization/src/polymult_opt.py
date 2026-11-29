#!/usr/bin/env python3
"""Exact GF(2)[x] multiplier search. Best-found bounds, not optimality certificates.
Only writes reports/track-a/polymult. Coefficient zero is the least significant bit.
5/6/7-way matrices: Find & Peralta, doi:10.1109/TC.2018.2874662,
Appendix A, https://pmc.ncbi.nlm.nih.gov/articles/PMC6774206/ . These are
Montgomery-like ranks 13/17/22. MONT also includes Montgomery 2005
Equations (7)-(9), reduced modulo 2, choosing C=0 in (8) and (9).
"""
import sys
sys.dont_write_bytecode = True
if not __debug__: raise RuntimeError('Exact audits require assertions enabled; do not use python -O.')
import argparse, collections, functools, hashlib, itertools, json, pathlib, random, subprocess, time
import verifier as V
import gf_mult_opt as G
ROOT=pathlib.Path(__file__).resolve().parent
OUT=ROOT/'reports/track-a/polymult'
NS=(11,12,15,16,18,19,20)
TOP={2:[1,2,3],3:[1,2,3,4,5,6],4:[1,2,3,4,5,8,10,12,15],
     5:[1,2,3,4,5,8,13,16,20,22,24,27,31],
     6:[1,2,3,6,7,12,16,18,24,27,32,37,41,45,48,54,56],
     7:[1,2,3,4,5,8,10,16,17,32,40,54,59,64,68,80,91,96,99,109,110,127]}
# Montgomery, IEEE TC 54 (2005), doi:10.1109/TC.2005.49, Eq. (7)-(9).
# Operand supports transcribed from the paper; interpolation solved and checked
# independently over GF(2), avoiding dependence on typeset output coefficients.
# Paper mirror: https://studyres.com/doc/5792893/five--six--and-seven-term-karatsuba
MONT={5:[31,29,23,27,13,22,24,3,17,16,8,2,1],
      6:[54,27,45,37,41,7,56,12,18,6,24,3,48,1,2,16,32],
      7:[127,110,59,93,109,91,54,3,5,17,10,68,40,80,96,1,2,4,8,16,32,64]}
def xor(xs): return functools.reduce(int.__xor__,xs,0)
def tensor_check(ts,n):
    assert all(a and b and w and a < 1<<n and b < 1<<n and w < 1<<(2*n-1) for a,b,w in ts)
    for i in range(n):
        for j in range(n):
            assert xor(w for a,b,w in ts if (a>>i)&(b>>j)&1)==1<<(i+j), (n,i,j)
@functools.lru_cache(None)
def kernel(n,mont=False):
    """Solve interpolation exactly from the published operand masks."""
    basis={}; top=MONT[n] if mont else TOP[n]
    for k,a in enumerate(top):
        v=sum(((a>>i)&(a>>j)&1)<<(i*n+j) for i in range(n) for j in range(n)); comb=1<<k
        while v:
            p=v.bit_length()-1
            if p not in basis: basis[p]=(v,comb); break
            t,c=basis[p]; v^=t; comb^=c
    rows=[]
    for d in range(2*n-1):
        v=sum(1<<(i*n+j) for i in range(n) for j in range(n) if i+j==d); comb=0
        while v:
            p=v.bit_length()-1
            if p not in basis: raise ValueError(('invalid published matrix',n,d))
            t,c=basis[p]; v^=t; comb^=c
        rows.append(comb)
    ts=tuple((a,a,sum(((r>>k)&1)<<d for d,r in enumerate(rows))) for k,a in enumerate(top))
    tensor_check(ts,n); return ts

RANK_PLAN={}
def construct(a,b,cutoff=1,root=None,rng=None):
    size=max(len(a),len(b)); a=a+[0]*(size-len(a)); b=b+[0]*(size-len(b))
    if size<=cutoff or size==1:
        return [(x,y,1<<(i+j)) for i,x in enumerate(a) for j,y in enumerate(b) if x and y]
    if root is None:
        options=[('two',size//2)]+[('block',k) for k in range(3,min(7,size)+1) if size%k==0]
        root=rng.choice([('two',j) for j in range(1,size)]+options[1:]+[('mont',j) for j in (5,6,7) if size>=j]+[('school',0)]) if rng else RANK_PLAN.get(size,options[-1])
    kind,k=root
    if kind=='school': return construct(a,b,size)
    if kind=='two':
        lo=construct(a[:k],b[:k],cutoff,rng=rng); hi=construct(a[k:],b[k:],cutoff,rng=rng)
        width=max(k,size-k)
        aa=[(a[i] if i<k else 0)^(a[i+k] if i+k<size else 0) for i in range(width)]
        bb=[(b[i] if i<k else 0)^(b[i+k] if i+k<size else 0) for i in range(width)]
        mid=construct(aa,bb,cutoff,rng=rng)
        return [(x,y,w^(w<<k)) for x,y,w in lo]+[(x,y,(w<<k)^(w<<(2*k))) for x,y,w in hi]+[(x,y,w<<k) for x,y,w in mid]
    width=(size+k-1)//k
    a=a+[0]*(width*k-size); b=b+[0]*(width*k-size); result=[]
    for u,v,w in kernel(k,kind=='mont'):
        aa=[xor(a[h*width+i] for h in range(k) if (u>>h)&1) for i in range(width)]
        bb=[xor(b[h*width+i] for h in range(k) if (v>>h)&1) for i in range(width)]
        for x,y,z in construct(aa,bb,cutoff,rng=rng):
            result.append((x,y,xor(z<<(h*width) for h in range(2*k-1) if (w>>h)&1)))
    return result

def rank_plan(maximum=20):
    """Bottom-up rank-oriented plan selection, with actual tensor merging.
    One chosen plan per size: this is not exhaustive hybrid-tree enumeration.
    """
    for n in range(2,maximum+1):
        basis=[1<<i for i in range(n)]
        opts=[('two',k) for k in range(1,n)]+[('block',k) for k in range(3,min(n,7)+1)]+[('mont',k) for k in (5,6,7) if k<=n]
        best=None
        for option in opts:
            ts=G.normalize((a,b,w&((1<<(2*n-1))-1)) for a,b,w in construct(basis,basis,root=option))
            cost=(len(ts),sum(a.bit_count()+b.bit_count()+w.bit_count() for a,b,w in ts))
            if best is None or cost<best[0]: best=(cost,option,ts)
        tensor_check(best[2],n); RANK_PLAN[n]=best[1]
    return RANK_PLAN

def baseline(n):
    return V.parse(next((ROOT/'nist-circuits/data/slp/polymult').glob(f'*poly-mult-{n}.slp')))

def audit(c,n):
    """Symbolic operand and output purity + exact basis tensor, independent packed evaluations."""
    assert len(c.inputs)==2*n+(n==20) and len(c.outputs)==2*n-1
    m=c.metrics(); assert m['AND-depth']==1 and not m['NOT'] and not m['XNOR']
    forms,atoms,levels,ands=c.affine(); ni=len(c.inputs); am=((1<<n)-1)<<1; bm=am<<n
    terms=[]
    for k,(g,(a,b),level) in enumerate(ands):
        if a & ~am: a,b=b,a
        assert a and b and not a&~am and not b&~bm and level==1, ('operand purity',g)
        w=sum(((forms[o]>>(ni+k+1))&1)<<j for j,o in enumerate(c.outputs))
        if w: terms.append((a>>1,b>>(n+1),w))
    assert all(not forms[o]&((1<<(ni+1))-1) for o in c.outputs), 'output affine leakage'
    tensor_check(terms,n)
    rng=random.Random(20261126+n)
    pairs=[(a,b) for a in [0]+[1<<i for i in range(n)] for b in [0]+[1<<i for i in range(n)]]
    pairs += [(rng.getrandbits(n),rng.getrandbits(n)) for _ in range(1000)]
    inputs=[sum(((a>>i)&1)<<k for k,(a,b) in enumerate(pairs)) for i in range(n)]
    inputs += [sum(((b>>i)&1)<<k for k,(a,b) in enumerate(pairs)) for i in range(n)]
    if n==20: inputs.append(rng.getrandbits(len(pairs)))
    values=c.evaluate(inputs,(1<<len(pairs))-1)
    products=[G.pmul(a,b) for a,b in pairs]
    for i,o in enumerate(c.outputs): assert values[o]==sum(((p>>i)&1)<<k for k,p in enumerate(products))
    V.check_claims(c)
    return dict(status='PASS',metrics=m,basis_pairs=n*n,zero_augmented_pairs=(n+1)**2,random_evaluations=1000,
                proof='symbolic homogeneous separated AND operands and pure bilinear outputs; exact full tensor; verifier.py packed evaluate/metrics/check_claims',
                proven_assignments=1<<len(c.inputs),extra_input_independent=(n==20))

class Engine(G.Engine):
    def layer(self,rows,width,objective):
        key=(tuple(rows),width,objective)
        tag=hashlib.sha256(repr(key).encode()).hexdigest()[:20]
        cached=self.out/'layers'/(tag+'.linear.txt')
        if cached.exists(): return G.read_linear(cached,rows)
        try: return super().layer(rows,width,objective)
        except subprocess.TimeoutExpired as error:
            self.calls+=1
            with (self.out/'fallbacks.jsonl').open('a') as f:
                f.write(json.dumps({'matrix':tag,'width':width,'rows':len(rows),'objective':objective,'reason':str(error),'fallback':'exact CSE synthesis'})+'\n')
            result=greedy(rows,width,1 if objective=='depth' else 0)
            lin,outs,ops=result
            cached.parent.mkdir(exist_ok=True)
            cached.write_text('# Exact CSE fallback after optimizer timeout\nInputs: '+' '.join(lin)+'\nOutputs: '+' '.join(outs)+'\n'+''.join(op+' '+out+' '+' '.join(args)+'\n' for op,out,args in ops))
            return G.read_linear(cached,rows)
    def assemble(self,terms,n,objectives):
        rows=[[t[0] for t in terms],[t[1] for t in terms],
              [sum(((w>>i)&1)<<j for j,(_,_,w) in enumerate(terms)) for i in range(2*n-1)]]
        layers=[self.layer(r,n if k<2 else len(terms),obj) for k,(r,obj) in enumerate(zip(rows,objectives))]
        return assemble_layers(layers,n)

def assemble_layers(layers,n):
    ins=baseline(n).inputs; gates=[]
    def inline(layer,ext):
        lin,outs,gs=layer; names=dict(zip(lin,ext)); names['0']='0'
        for op,out,args in gs:
            args=tuple(names[a] for a in args)
            if args[0]=='0': names[out]=args[1]; continue
            if args[1]=='0': names[out]=args[0]; continue
            if args[0]==args[1]: names[out]='0'; continue
            w=f't{len(gates)}'; names[out]=w; gates.append(V.Gate(op,w,args))
        return [names[o] for o in outs]
    a=inline(layers[0],ins[:n]); b=inline(layers[1],ins[n:2*n]); products=[]
    for x,y in zip(a,b):
        w=f't{len(gates)}'; gates.append(V.Gate('AND',w,(x,y))); products.append(w)
    outs=inline(layers[2],products); outputs=[f'h{i}' for i in range(2*n-1)]
    assert len(set(outs))==len(outs) and not set(outs)&set(ins+['0'])
    ren=dict(zip(outs,outputs)); live=set(outs); kept=[]
    for g in reversed(gates):
        if g.out in live: kept.append(g); live.update(g.args)
    gs=[V.Gate(g.op,ren.get(g.out,g.out),tuple(ren.get(a,a) for a in g.args)) for g in reversed(kept)]
    return V.Circuit(f'polymult-{n}',ins,outputs,[g.out for g in gs if g.out not in outputs],gs)

def greedy(rows,width,weight=0):
    todo=[set(i for i in range(width) if r>>i&1) for r in rows]; names=[f'x{i}' for i in range(width)]; dd=[0]*width; gs=[]
    def add(i,j):
        k=len(names); names.append(f'x{k}'); dd.append(1+max(dd[i],dd[j])); gs.append(('XOR',names[k],[names[i],names[j]])); return k
    while True:
        freq=collections.Counter(p for row in todo for p in itertools.combinations(sorted(row),2))
        choices=[(p,f) for p,f in freq.items() if f>1]
        if not choices: break
        (i,j),_=max(choices,key=lambda pf:(pf[1]-weight*max(dd[x] for x in pf[0]),-max(dd[x] for x in pf[0])))
        k=add(i,j)
        for row in todo:
            if i in row and j in row: row.difference_update((i,j)); row.add(k)
    outs=[]
    for row in todo:
        row=list(row)
        while len(row)>1:
            row.sort(key=lambda i:(dd[i],i)); i,j=row[:2]; row=row[2:]+[add(i,j)]
        outs.append(names[row[0]] if row else '0')
    return names[:width],outs,gs

def cheap(ts,n,weight=0):
    ua=[a for a,b,w in ts]; ub=[b for a,b,w in ts]; w=[sum(((w>>i)&1)<<j for j,(_,_,w) in enumerate(ts)) for i in range(2*n-1)]
    return assemble_layers([greedy(ua,n,weight),greedy(ub,n,weight),greedy(w,len(ts),weight)],n)
def key(c):
    m=c.metrics(); return m['AND'],m['Gates'],m['Gate-depth']
def frontier(items):
    out=[]
    for tag,c in sorted(items,key=lambda x:key(x[1])):
        k=key(c)
        if any(all(a<=b for a,b in zip(key(d),k)) for _,d in out): continue
        out.append((tag,c))
    return out

def hierarchical(n,cutoff=3,root=None,seed=None,engine=None,ranked=False):
    """Preserve recursive recombination sharing before global linear synthesis.
    Canonical affine forms deduplicate XORs and repeated bilinear products.
    """
    ins=baseline(n).inputs; gs=[]; forms={'0':0}; names={0:'0'}; depths={'0':0}; products={}
    for i,w in enumerate(ins): forms[w]=1<<i; names[1<<i]=w; depths[w]=0
    rng=random.Random(seed) if seed is not None else None
    def add(op,a,b):
        if op=='XOR': f=forms[a]^forms[b]
        else:
            if a=='0' or b=='0': return '0'
            pair=tuple(sorted((forms[a],forms[b])))
            if pair not in products: products[pair]=1<<(len(ins)+len(products))
            f=products[pair]
        if f in names: return names[f]
        w=f'q{len(gs)}'; gs.append(V.Gate(op,w,(a,b))); forms[w]=f; names[f]=w
        depths[w]=1+max(depths[a],depths[b]); return w
    def linear(rows,external):
        if engine is not None and len(rows)>1:
            lin,outs,ops=engine.layer(rows,len(external),'gates')
            wires=dict(zip(lin,external)); wires['0']='0'
            for op,out,args in ops: wires[out]=add(op,wires[args[0]],wires[args[1]])
            return [wires[w] for w in outs]
        # Eliminate aliases and zeros before CSE, preserving arriving depths.
        todo=[]
        for row in rows:
            parity=set()
            for i in range(len(external)):
                if row>>i&1:
                    w=external[i]
                    if w=='0': continue
                    if w in parity: parity.remove(w)
                    else: parity.add(w)
            todo.append(parity)
        while True:
            freq=collections.Counter(pair for row in todo for pair in itertools.combinations(sorted(row),2))
            choices=[(pair,f) for pair,f in freq.items() if f>1]
            if not choices: break
            (a,b),_=max(choices,key=lambda pf:(pf[1],-max(depths[w] for w in pf[0])))
            w=add('XOR',a,b)
            for row in todo:
                if a in row and b in row:
                    row.difference_update((a,b))
                    if w!='0':
                        if w in row: row.remove(w)
                        else: row.add(w)
        out=[]
        for row in todo:
            row=list(row)
            while len(row)>1:
                row.sort(key=lambda w:(depths[w],w)); a,b=row[:2]; row=row[2:]+[add('XOR',a,b)]
            out.append(row[0] if row else '0')
        return out
    def rec(a,b,choice=None):
        while len(a)>1 and a[-1]=='0' and b[-1]=='0': a=a[:-1]; b=b[:-1]
        size=len(a)
        if size<=cutoff or choice==('school',0):
            pp=[add('AND',x,y) for x in a for y in b]
            return linear([sum(1<<(i*size+j) for i in range(size) for j in range(size) if i+j==d) for d in range(2*size-1)],pp)
        if choice is None:
            opts=[('two',size//2)]+[('block',k) for k in range(3,min(size,7)+1) if size%k==0]
            choice=rng.choice(opts+[('school',0)]) if rng else (RANK_PLAN[size] if ranked else ('block',3) if size==3 else opts[0])
            if choice==('school',0): return rec(a,b,choice)
        kind,k=choice
        if kind=='two':
            width=max(k,size-k); lo=rec(a[:k],b[:k]); hi=rec(a[k:],b[k:])
            aa=[add('XOR',a[i] if i<k else '0',a[i+k] if i+k<size else '0') for i in range(width)]
            bb=[add('XOR',b[i] if i<k else '0',b[i+k] if i+k<size else '0') for i in range(width)]
            mid=rec(aa,bb); pp=lo+hi+mid; masks=[]
            for i in range(len(lo)): masks.append((1<<i)^(1<<(i+k)))
            for i in range(len(hi)): masks.append((1<<(i+k))^(1<<(i+2*k)))
            for i in range(len(mid)): masks.append(1<<(i+k))
        else:
            width=(size+k-1)//k; a=a+['0']*(k*width-size); b=b+['0']*(k*width-size)
            pp=[]; masks=[]; subs=[]
            kt=kernel(k,kind=='mont')
            ar=[sum(1<<(h*width+i) for h in range(k) if u>>h&1) for u,v,w in kt for i in range(width)]
            br=[sum(1<<(h*width+i) for h in range(k) if v>>h&1) for u,v,w in kt for i in range(width)]
            av=linear(ar,a); bv=linear(br,b)
            for j,(u,v,w) in enumerate(kt):
                aa=av[j*width:(j+1)*width]; bb=bv[j*width:(j+1)*width]
                sub=rec(aa,bb)
                subs.append(sub+['0']*(2*width-1-len(sub)))
                pp+=sub; masks += [xor(1<<(h*width+i) for h in range(2*k-1) if w>>h&1) for i in range(len(sub))]
            # Factor overlapping block interpolation into repeated E and R
            # matrices (Find-Peralta Eq. 6), preserving identical XOR circuits.
            rank=len(kt)
            rr=[sum(((w>>h)&1)<<j for j,(_,_,w) in enumerate(kt)) for h in range(2*k-1)]
            ee=[(rr[h] if h<len(rr) else 0)^((rr[h-1]<<rank) if h else 0) for h in range(2*k)]
            result=['0']*(2*k*width-1)
            mid=linear(rr,[sub[width-1] for sub in subs])
            for h,w in enumerate(mid): result[h*width+width-1]=w
            for i in range(width-1):
                parts=linear(ee,[sub[i] for sub in subs]+[sub[i+width] for sub in subs])
                for h,w in enumerate(parts): result[h*width+i]=w
            return result[:2*size-1]
        return linear([sum(((mask>>d)&1)<<i for i,mask in enumerate(masks)) for d in range(2*size-1)],pp)
    outs=rec(ins[:n],ins[n:2*n],root); outputs=[f'h{i}' for i in range(2*n-1)]; ren=dict(zip(outs,outputs))
    live=set(outs); kept=[]
    for g in reversed(gs):
        if g.out in live: kept.append(g); live.update(g.args)
    gs=[V.Gate(g.op,ren.get(g.out,g.out),tuple(ren.get(a,a) for a in g.args)) for g in reversed(kept)]
    return V.Circuit(f'polymult-{n}-hierarchical',ins,outputs,[g.out for g in gs if g.out not in outputs],gs)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sizes',nargs='+',type=int,choices=NS)
    p.add_argument('--random-trees',type=int,default=40); p.add_argument('--shortlist',type=int,default=10)
    p.add_argument('--layer-seconds',type=float,default=.12); p.add_argument('--polish-seconds',type=float,default=2)
    p.add_argument('--threads',type=int,default=2); p.add_argument('--seed',type=int,default=7421)
    p.add_argument('--augment',action='store_true',help='Add a broad hierarchical sweep alongside Montgomery and polarization candidates')
    p.add_argument('--verify-only',action='store_true'); args=p.parse_args(); args.out=OUT; OUT.mkdir(parents=True,exist_ok=True)
    previous=json.loads((OUT/'summary.json').read_text()) if (OUT/'summary.json').exists() else {}
    summary={'scope':'Best found three-objective Pareto frontier, not a proven entire/global frontier; heuristic XOR minimization.',
      'formula_source':'Montgomery 2005 doi:10.1109/TC.2005.49 Eq 7-9, plus https://pmc.ncbi.nlm.nih.gov/articles/PMC6774206/ Appendix A',
      'configuration':{k:str(v) if isinstance(v,pathlib.Path) else v for k,v in vars(args).items()},'benchmarks':{}}
    summary['dependencies']={str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest() for path in [ROOT/'polymult_opt.py',ROOT/'gf_mult_opt.py',ROOT/'verifier.py',ROOT/'rust-opt/target/release/circuit-opt']}
    summary['previous_searches']=previous.get('previous_searches',[])+([previous['configuration']] if previous.get('configuration') else [])
    if args.verify_only and previous: summary['configuration']=previous.get('configuration',summary['configuration'])
    # Audit ALL baselines before any search.
    for n in NS:
        b=baseline(n); proof=audit(b,n)
        used={a for g in b.gates for a in g.args}
        summary['benchmarks'][str(n)]={**previous.get('benchmarks',{}).get(str(n),{}),'baseline':proof,'baseline_sha256':hashlib.sha256(next((ROOT/'nist-circuits/data/slp/polymult').glob(f'*poly-mult-{n}.slp')).read_bytes()).hexdigest(),'inputs':b.inputs,'unused_inputs':[x for x in b.inputs if x not in used]}
        print('baseline',n,proof['metrics'],'unused',summary['benchmarks'][str(n)]['unused_inputs'],flush=True)
    (OUT/'baseline-audit.json').write_text(json.dumps(summary,indent=2)+'\n')
    for k in TOP: kernel(k)
    for k in MONT: kernel(k,True)
    rank_plan()
    (OUT/'rank-plans.json').write_text(json.dumps(RANK_PLAN,indent=2)+'\n')
    library={f'{family}-{k}':{'terms':kernel(k,family=='Montgomery2005'),'rank':len(kernel(k,family=='Montgomery2005')),'exact_basis_pairs':k*k} for family,ks in [('FindPeralta',TOP),('Montgomery2005',MONT)] for k in ks}
    (OUT/'kernels.json').write_text(json.dumps(library,indent=2)+'\n')
    engine=Engine(args)
    for n in (args.sizes or NS):
        folder=OUT/str(n); folder.mkdir(exist_ok=True); b=baseline(n); cap=b.metrics()['Gate-depth']; items=[('baseline',b)]
        if not args.verify_only:
            basis=[1<<i for i in range(n)]; tensors={}
            def consider(tag,ts):
                ts=G.normalize((a,b,w & ((1<<(2*n-1))-1)) for a,b,w in ts); tensor_check(ts,n)
                tensors.setdefault(ts,tag)
            for cutoff in (() if args.augment else (1,2,3,4)):
                for k in range(1,n): consider(f'two-{k}-c{cutoff}',construct(basis,basis,cutoff,('two',k)))
                for k in range(3,8): consider(f'block-{k}-c{cutoff}',construct(basis,basis,cutoff,('block',k)))
            for k in (5,6,7):
                for cutoff in (1,2,3,4): consider(f'mont-{k}-c{cutoff}',construct(basis,basis,cutoff,('mont',k)))
            for trial in range(args.random_trees): consider(f'hybrid-v2-{trial}',construct(basis,basis,rng=random.Random(args.seed+n*1000+trial)))
            extract_base=V.Circuit(b.name,b.inputs[:2*n],b.outputs,b.internal,b.gates)
            baseline_terms=G.extract(extract_base,n)
            for tag,ts in G.symmetric_variants(baseline_terms,args.random_trees,args.seed+n): consider(tag,ts)
            if args.augment:
                roots=[('two',k) for k in range(1,n)]+[('block',k) for k in range(3,8)]+[('mont',k) for k in (5,6,7)]
                for cutoff in (1,2,3,4):
                    for kind,k in roots:
                        c=hierarchical(n,cutoff,(kind,k)); audit(c,n)
                        items.append((f'hier-{kind}-{k}-c{cutoff}',c))
                for cutoff in (2,3,4):
                    for kind,k in [('block',k) for k in range(3,8)]+[('mont',k) for k in (5,6,7)]:
                        c=hierarchical(n,cutoff,(kind,k),engine=engine); audit(c,n)
                        items.append((f'hier-rust-{kind}-{k}-c{cutoff}',c))
                for trial in range(args.random_trees):
                    c=hierarchical(n,1+trial%4,seed=args.seed+trial); audit(c,n)
                    items.append((f'hier-random-{trial}',c))
            # All split roots are generated and tensor-checked. Rank and naive layer
            # cost guide bounded heuristic synthesis, which cannot prove optimality.
            score=lambda ts:len(ts)+sum(max(0,a.bit_count()-1)+max(0,b.bit_count()-1)+w.bit_count() for a,b,w in ts)
            selected=set(sorted(tensors,key=lambda ts:(len(ts),score(ts)))[:args.shortlist*2])
            selected.update(sorted(tensors,key=score)[:args.shortlist*2])
            # Include one representative of every root family, even with high rank.
            for prefix in ('two-','block-3-','block-4-','block-5-','block-6-','block-7-','mont-5-','mont-6-','mont-7-'):
                group=[ts for ts,tag in tensors.items() if tag.startswith(prefix)]
                if group: selected.add(min(group,key=score))
            for opt_engine in (None,engine):
                c=hierarchical(n,1,engine=opt_engine,ranked=True); audit(c,n)
                items.append(('hier-rank-'+('rust' if opt_engine else 'greedy'),c))
            candidates=[]
            for ts in sorted(selected):
                c=cheap(ts,n); candidates.append((tensors[ts],c,ts)); items.append((tensors[ts]+'-greedy',c))
            chosen={tag for tag,c in frontier([(tag,c) for tag,c,ts in candidates])}
            chosen.update(tag for tag,c,ts in sorted(candidates,key=lambda x:(key(x[1])[1],key(x[1])[2]))[:args.shortlist])
            print('search',n,'exact tensors',len(tensors),'greedy',len(candidates),'rust',len(chosen),flush=True)
            for tag,c,ts in candidates:
                if tag not in chosen: continue
                for objective in ('gates','depth'):
                    print('synthesizing',n,tag,objective,flush=True)
                    candidate=engine.assemble(ts,n,[objective]*3); audit(candidate,n)
                    cp=folder/(tag+'-'+objective+'-checkpoint.ncff'); G.write_circuit(candidate,cp); audit(V.parse(cp),n)
                    items.append((tag+'-'+objective,candidate))
                    for j,arrival in enumerate(G.arrival_synthesis(candidate,2,args.seed)):
                        audit(arrival,n); items.append((tag+'-'+objective+f'-arrival{j}',arrival))
            # Preserve baseline topology and also optimize its full linear layers.
            ts=baseline_terms
            if ts:
                for objective in ('gates','depth'):
                    c=engine.assemble(ts,n,[objective]*3); audit(c,n); items.append(('baseline-resyn-'+objective,c))
            # Previously saved winners are also eligible for polish in augment mode.
            for old in folder.glob('*.ncff'):
                oldc=V.parse(old); audit(oldc,n); items.append((old.stem,oldc))
            for tag,c in frontier(items):
                src=folder/(tag+'-pre.ncff'); G.write_circuit(c,src); audit(V.parse(src),n)
                for constrained in (False,True):
                    if constrained and c.metrics()['Gate-depth']>cap: continue
                    dst=folder/(tag+('-cap' if constrained else '')+'-lns.ncff')
                    engine.run('circopt',src,dst,'gates',args.polish_seconds,cap if constrained else None)
                    polished=V.parse(dst); audit(polished,n); items.append((dst.stem,polished))
        # Include prior results to make reruns monotonic; every saved NCFF is audited.
        for path in sorted(folder.glob('*.ncff')):
            c=V.parse(path); audit(c,n); items.append((path.stem,c))
        winners=frontier(items); records=[]
        for tag,c in winners:
            digest=hashlib.sha256(repr([(g.op,g.out,g.args) for g in c.gates]).encode()).hexdigest()[:10]
            path=folder/(f'pareto-{digest}.ncff'); G.write_circuit(c,path); proof=audit(V.parse(path),n)
            records.append(dict(source=tag,file=str(path.relative_to(OUT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),**proof))
        rec=summary['benchmarks'][str(n)]; rec['frontier']=records
        if args.verify_only: rec['search']=previous.get('benchmarks',{}).get(str(n),{}).get('search',{})
        rec['min_and']=min(records,key=lambda r:(r['metrics']['AND'],r['metrics']['Gates'],r['metrics']['Gate-depth']))
        rec['min_gates']=min(records,key=lambda r:(r['metrics']['Gates'],r['metrics']['Gate-depth']))
        rec['matched_depth']=min((r for r in records if r['metrics']['Gate-depth']<=cap),key=lambda r:(r['metrics']['Gates'],r['metrics']['Gate-depth']))
        if not args.verify_only: rec['search']={'exact_unique_tensors':len(tensors),'greedy_synthesized':len(candidates),'rust_synthesized':len(chosen),'all_two_way_root_splits':list(range(1,n)) if not args.augment else [],'hierarchical_all_two_way_root_splits':list(range(1,n)) if args.augment else []}
        (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        print('finished',n,[(r['metrics']['AND'],r['metrics']['Gates'],r['metrics']['Gate-depth']) for r in records],flush=True)
    for n in NS:
        rec=summary['benchmarks'][str(n)]
        if not rec.get('frontier'):
            folder=OUT/str(n); folder.mkdir(exist_ok=True); path=folder/'baseline.ncff'
            G.write_circuit(baseline(n),path); proof=audit(V.parse(path),n)
            record=dict(source='baseline',file=str(path.relative_to(OUT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),**proof)
            rec.update(frontier=[record],min_and=record,min_gates=record,matched_depth=record)
    lines=['All entries are AND / XOR / Total / Depth. Best found, not certified optimal.','',
           '| n | Baseline | Min AND | Min total | Min total, matched depth |','|---|---|---|---|---|']
    for n in NS:
        r=summary['benchmarks'][str(n)]
        def fmt(x):
            m=x['metrics']; return ' / '.join(str(m[k]) for k in ('AND','XOR','Gates','Gate-depth'))
        lines.append('| '+str(n)+' | '+' | '.join(fmt(r[k]) for k in ('baseline','min_and','min_gates','matched_depth'))+' |')
    lines+=['','20-term interface: 41 declared inputs; g20 is unused and proven irrelevant. All saved circuits preserve it.',
            'Exact proof: homogeneous separated AND operands, no affine output leakage, every basis tensor coefficient; additional 1,000 random evaluations through verifier.py.',
            'Formula provenance: https://pmc.ncbi.nlm.nih.gov/articles/PMC6774206/ Appendix A. 5/6/7-way kernels have ranks 13/17/22.',
            'Limitations: bounded recursive hybrid search and heuristic linear synthesis; neither global Pareto completeness nor XOR optimality is proved.']
    checks=[]
    for path in sorted(OUT.rglob('*.ncff')):
        n=int(path.parent.name); proof=audit(V.parse(path),n)
        checks.append(dict(file=str(path.relative_to(OUT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),**proof))
    (OUT/'verification.json').write_text(json.dumps({'all_saved_circuits':checks,'count':len(checks)},indent=2)+'\n')
    summary['verification']={'count':len(checks),'manifest':'verification.json','all_saved_ncff':'PASS','baseline_count':len(NS)}
    summary['additional_search_logs']=[str(path.relative_to(OUT)) for path in sorted(OUT.glob('*.log'))]
    summary['construction_families']=['schoolbook','all two-way root splits','three-way six-product','Find-Peralta 4/5/6/7-way','Montgomery 2005 5/6/7-way','random recursive hybrids','rank-oriented recursive plans','baseline partial polarization','hierarchical R/E factorization']
    summary['optimizer_fallbacks']=[json.loads(line) for path in OUT.rglob('fallbacks.jsonl') for line in path.read_text().splitlines() if line]
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    lines += ['Recheck all saved circuits: python3 -B polymult_opt.py --verify-only',
              'The generic verifier.py CLI does not support these large nonlinear references; the exact audit uses its parse, affine, evaluate, metrics and check_claims APIs.']
    (OUT/'comparison.txt').write_text('\n'.join(lines)+'\n'); print('\n'.join(lines))
if __name__=='__main__': main()
