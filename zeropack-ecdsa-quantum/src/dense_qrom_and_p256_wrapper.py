"""Dense lookup, measurement-based unlookup, and word-addition circuits."""
from collections import Counter
import hashlib, itertools, json, math, random
P = 2**256 - 2**224 + 2**192 + 2**96 - 1
C = (P + 1) >> 96
MASK = 2**64 - 1


def require(ok, message):
    if not ok:
        raise ValueError(message)


def encode(x):
    return (json.dumps(x, sort_keys=True, separators=(',', ':'), allow_nan=False)+'\n').encode()


def digest(x):
    return hashlib.sha256(x).hexdigest()


class Emitter:
    def __init__(self):
        self.gates = []
        self.measurements = 0

    def emit(self, op, *q):
        sizes = {'X':1, 'CX':2, 'CCX':3, 'H':1, 'Z':1, 'CZ':2,
                 'M_X':2, 'Z_if':2, 'CZ_if':3, 'Reset':1}
        require(op in sizes and len(q) == sizes[op], 'invalid elementary instruction')
        wires = q[:-1] if op in ('M_X', 'Z_if', 'CZ_if') else q
        require(len(set(wires)) == len(wires), 'wire alias')
        self.gates.append((op, *q))

    def mx(self, q):
        m = self.measurements
        self.measurements += 1
        self.emit('M_X', q, m)
        self.emit('Reset', q)
        return m

    def xor(self, controls, target):
        for q in controls:
            self.emit('CX', q, target)

    def and_xor(self, a, b, target):
        if not a or not b:
            return
        # Parity controls are conjugated onto distinct pivot wires.
        pivots = [next(iter(sorted(a-b))), next(iter(sorted(b-a or b)))]
        seq = [('CX', q, pivots[0]) for q in sorted(a) if q != pivots[0]]
        seq += [('CX', q, pivots[1]) for q in sorted(b) if q != pivots[1]]
        self.gates.extend(seq)
        self.emit('CCX', *pivots, target)
        self.gates.extend(reversed(seq))

    def phase(self, a, m):
        for q in a:
            self.emit('Z_if', q, m)

    def phase_and(self, a, b, m):
        # Distributivity is valid for Boolean phase polynomials.
        for q in sorted(a):
            for r in sorted(b):
                if q == r:
                    self.emit('Z_if', q, m)
                else:
                    self.emit('CZ_if', q, r, m)

    def summary(self):
        return dict(instructions=len(self.gates), histogram=dict(sorted(Counter(g[0] for g in self.gates).items())),
                    sha256=digest(encode(self.gates)))


def singleton(q):
    return frozenset() if q is None else frozenset([q])


def clean_add(e, target, offset, clean, cin=frozenset()):
    n = len(target)
    require(len(clean) >= n-2, 'clean workspace')
    if not n:
        return
    carry = [cin] + [singleton(q) for q in clean[:max(0,n-2)]] + [singleton(target[-1])]
    for a, t in zip(offset[:n-1], carry[1:]):
        e.xor(a, next(iter(t)))
    for a,t in zip(offset,target):
        e.xor(a,t)
    for k in range(n-1):
        e.and_xor(singleton(target[k]), carry[k] ^ offset[k], next(iter(carry[k+1])))
    for k in reversed(range(n-2)):
        q = next(iter(carry[k+1]))
        e.emit('CX',q,target[k+1])
        m = e.mx(q)
        e.phase(offset[k],m)
        e.phase_and(singleton(target[k]), carry[k]^offset[k],m)
    e.xor(cin,target[0])


def vent_add(e, target, offset, clean, cin=frozenset(), dirty=None):
    n = len(target)
    offset = list(offset)+[frozenset()]*(n-len(offset))
    carry = [cin]+[singleton(clean[k%2]) for k in range(1,n-1)]+[singleton(target[-1])]
    vent = [None]*n
    for a,t in zip(offset,target):
        e.xor(a,t)
    for k in range(n-1):
        e.and_xor(singleton(target[k]),carry[k]^offset[k],next(iter(carry[k+1])))
        e.xor(carry[k],target[k])
        if dirty is not None and k>0:
            e.xor(carry[k],dirty[k-1])
        if k>0:
            vent[k]=e.mx(next(iter(carry[k])))
        e.xor(offset[k],next(iter(carry[k+1])))
    return vent


def carry_xor(e, src, offset, dst, cin=frozenset()):
    n = len(dst)
    for k in reversed(range(1,n)):
        e.and_xor(singleton(src[k])^offset[k], singleton(dst[k-1]),dst[k])
    for a,t in zip(offset,dst):
        e.xor(a,t)
    if n:
        e.and_xor(singleton(src[0])^offset[0],cin^offset[0],dst[0])
    for k in range(1,n):
        e.and_xor(singleton(src[k])^offset[k],singleton(dst[k-1])^offset[k],dst[k])


def dirty_add(e,target,offset,clean,dirty,cin=frozenset()):
    if len(clean)>=len(target)-2:
        clean_add(e,target,offset,clean,cin)
        return
    require(len(dirty)>=len(target)-2, 'dirty workspace')
    dirty=dirty[:len(target)-2]
    vent=vent_add(e,target,offset,clean,cin,dirty)
    for q in target:
        e.emit('X',q)
    for q,m in zip(dirty,vent[1:]):
        e.emit('Z_if',q,m)
    carry_xor(e,target[:-1],offset,dirty,cin)
    for q,m in zip(dirty,vent[1:]):
        e.emit('Z_if',q,m)
    for q in target:
        e.emit('X',q)


def three_add(e,target,offset,clean,cin=frozenset()):
    if len(clean)>=len(target)-2:
        clean_add(e,target,offset,clean,cin)
        return
    h=(len(target)-1)//2
    mid=clean[0]
    low=target[:h]+[mid]
    if len(clean[1:])>=len(low)-2:
        clean_add(e,low,offset[:h]+[frozenset()],clean[1:],cin)
        vent=[None]*(h+1)
    else:
        vent=vent_add(e,low,offset[:h],clean[1:],cin)
    dirty_add(e,target[h:],offset[h:],clean[1:],target[:h],singleton(mid))
    vent[h]=e.mx(mid)
    workspace=target[h:h+h]
    for q in target[:h]:
        e.emit('X',q)
    for q,m in zip(workspace,vent[1:]):
        if m is not None:
            e.emit('Z_if',q,m)
    carry_xor(e,target[:h],offset[:h],workspace,cin)
    for q,m in zip(workspace,vent[1:]):
        if m is not None:
            e.emit('Z_if',q,m)
    carry_xor(e,target[:h],offset[:h],workspace,cin)
    for q in target[:h]:
        e.emit('X',q)


def adder(n,constant,variant):
    e=Emitter()
    target=list(range(1,n+1))
    clean=list(range(n+1,n+1+(3 if variant=='3clean' else 2)))
    dirty=list(range(clean[-1]+1,clean[-1]+n-1)) if variant=='dirty' else []
    offset=[singleton(0) if constant>>k&1 else frozenset() for k in range(n)]
    if variant=='3clean':
        three_add(e,target,offset,clean)
    else:
        dirty_add(e,target,offset,clean,dirty)
    return e,target,clean,dirty


def bits_run(gates, values, rng, routing=None, static=None):
    phase=0
    coins={}
    # Generate independently per event, including outcomes of later events for routing mutations.
    for g in gates:
        if g[0]=='M_X':
            coins[g[2]]=rng.getrandbits(64) if static is None else static
    for g in gates:
        op=g[0]
        if op=='X': values[g[1]]^=MASK
        elif op=='CX': values[g[2]]^=values[g[1]]
        elif op=='CCX': values[g[3]]^=values[g[1]]&values[g[2]]
        elif op=='M_X':
            phase^=values[g[1]]&coins[g[2]]
            values[g[1]]=0
        elif op=='Reset': require(values[g[1]]==0,'reset of unmeasured wire')
        elif op in ('Z_if','CZ_if'):
            m=(routing or {}).get(g[-1],g[-1])
            v=coins[m]&values[g[1]]
            if op=='CZ_if': v&=values[g[2]]
            phase^=v
        elif op=='Z': phase^=values[g[1]]
        elif op=='CZ': phase^=values[g[1]]&values[g[2]]
        else: raise ValueError('non-basis gate in Boolean interpreter')
    return phase


def pack(xs,n):
    require(len(xs)==64, '64 lanes required')
    out=[]
    for base in range(0,n,64):
        a=[(x>>base)&MASK for x in reversed(xs)]
        j=32; mask=(1<<32)-1
        while j:
            k=0
            while k<64:
                t=(a[k]^(a[k+j]>>j))&mask
                a[k]^=t; a[k+j]^=t<<j
                k=(k+j+1)&~j
            j//=2
            if j: mask^=mask<<j
        out.extend(reversed(a))
    return out[:n]


def check_p256_fold(blocks=1563):
    results={}
    edges=[0,1,P-1,P,P+1,2**96-1,2**192-1,2**224-1,2**256-1]
    for variant in ('3clean','dirty'):
        f,t,clean,d=adder(161,C,variant)
        r,_,_,_=adder(161,(-C)%2**161,variant)
        require(Counter(g[0] for g in f.gates)['CCX']==(635 if variant=='3clean' else 477),'P-256 fold forward census')
        require(Counter(g[0] for g in r.gates)['CCX']==(635 if variant=='3clean' else 477),'P-256 fold reverse census')
        rng=random.Random(100)
        for block in range(blocks):
            xs=[rng.getrandbits(256) for _ in range(64)]
            if block==0: xs[:len(edges)]=edges
            hs=[x>>1 for x in xs]
            ys=[(x+(x&1)*P)>>1 for x in xs]
            low=pack(hs,95)
            vals=[pack(xs,1)[0]]+pack([h>>95 for h in hs],161)+[0]*len(clean)
            dirty=low+[rng.getrandbits(64) for _ in range(64)] if d else []
            vals+=dirty
            require(bits_run(f.gates,vals,rng)==0,'forward phase')
            require(vals[1:162]==pack([y>>95 for y in ys],161),'forward data')
            require(all(vals[q]==0 for q in clean),'forward clean')
            require([vals[q] for q in d]==dirty,'forward dirty')
            require(bits_run(r.gates,vals,rng)==0,'reverse phase')
            require(vals[1:162]==pack([h>>95 for h in hs],161),'roundtrip data')
            require(all(vals[q]==0 for q in clean) and vals[161]==0,'reverse clean')
            require([vals[q] for q in d]==dirty,'reverse dirty')
        results[variant]=dict(shots=64*blocks,forward=f.summary(),reverse=r.summary(),data_errors=0,
                              phase_errors=0,clean_errors=0,dirty_errors=0,clean_wires=len(clean)+1,dirty_wires=len(d))
    return results


def vector_run(gates, initial, seed, forced=None, return_outcomes=False):
    """Sparse full complex statevector; projective X measurement with Born probabilities.

    M_X records the outcome and leaves its measured wire in |0>; the subsequent
    Reset is the explicit reset part of this destructive measurement operation.
    This combines H/measurement/conditional reset exactly, not a phase oracle.
    """
    state=dict(initial)
    rng=random.Random(seed)
    outcomes={}
    probabilities=[]
    for g in gates:
        op=g[0]
        if op=='Reset':
            require(all(not (i>>g[1]&1) for i in state),'nonzero reset')
            continue
        if op in ('Z_if','CZ_if') and not outcomes[g[-1]]:
            continue
        if op=='M_X':
            mask=1<<g[1]
            branches=[{},{}]
            for i,a in state.items():
                j=i&~mask
                branches[0][j]=branches[0].get(j,0j)+a/math.sqrt(2)
                branches[1][j]=branches[1].get(j,0j)+(-a if i&mask else a)/math.sqrt(2)
            probs=[math.fsum(abs(a)**2 for a in b.values()) for b in branches]
            m=forced[g[2]] if forced is not None and g[2] in forced else int(rng.random()>=probs[0]/sum(probs))
            require(probs[m]>1e-30,'impossible measurement branch')
            outcomes[g[2]]=m
            probabilities.append(probs[m])
            scale=1/math.sqrt(probs[m])
            state={i:a*scale for i,a in branches[m].items() if abs(a)>1e-18}
            continue
        if op=='H':
            mask=1<<g[1]
            out={}
            for i,a in state.items():
                j=i&~mask
                out[j]=out.get(j,0j)+a/math.sqrt(2)
                out[j|mask]=out.get(j|mask,0j)+(-a if i&mask else a)/math.sqrt(2)
            state={i:a for i,a in out.items() if abs(a)>1e-18}
            continue
        if op in ('X','CX','CCX'):
            control=sum(1<<q for q in g[1:-1]); target=1<<g[-1]
            state={(i^target if i&control==control else i):a for i,a in state.items()}
        elif op in ('Z','CZ','Z_if','CZ_if'):
            qs=g[1:-1] if op.endswith('_if') else g[1:]
            mask=sum(1<<q for q in qs)
            state={i:(-a if i&mask==mask else a) for i,a in state.items()}
        else:
            raise ValueError('unknown statevector gate')
    return (state,probabilities,outcomes) if return_outcomes else (state,probabilities)


def fidelity(a,b):
    dot=sum(x.conjugate()*b.get(i,0j) for i,x in a.items())
    norms=math.fsum(abs(x)**2 for x in a.values())*math.fsum(abs(x)**2 for x in b.values())
    return min(1.,abs(dot)**2/norms)


def vector_p256_fold(variant='dirty',mutate=False):
    n=6; constant=45
    e,t,c,d=adder(n,constant,variant)
    env=list(range(max(t+c+d)+1,max(t+c+d)+1+len(d)))
    initial={}
    expected={}
    # Complex amplitudes with nonuniform phase; dirty/environment Bell pairs.
    for x in range(1<<(n+1)):
        for v in range(1<<len(d)):
            i=x+sum(((v>>k)&1)*((1<<q)+(1<<env[k])) for k,q in enumerate(d))
            a=complex(1 if x&1 else -1,1 if x&2 else -1)/math.sqrt(2**(n+len(d)+2))
            initial[i]=a
            j=(i & ~(((1<<n)-1)<<1)) | ((((x>>1)+(x&1)*constant)%2**n)<<1)
            expected[j]=a
    gates=list(e.gates)
    if mutate:
        index=next(k for k in reversed(range(len(gates))) if gates[k][0]=='CCX' and gates[k][-1] in d)
        del gates[index]
    fs=[]
    for seed in range(4):
        actual,_=vector_run(gates,initial,seed)
        fs.append(fidelity(expected,actual))
    if not mutate:
        require(all(1-f<1e-15 for f in fs),'P-256 fold entangled fidelity')
    return dict(slice_bits=n,dirty_wires=len(d),environment_wires=len(env),trajectories=4,
                minimum_fidelity=min(fs),maximum_infidelity=max(1-f for f in fs))


def unary(e,address,helpers,leaf):
    """Unary iteration: 2**n-2 temporary ANDs and n-1 clean wires."""
    require(address, 'unary address empty')
    require(len(helpers)>=len(address)-1,'unary helpers')
    def walk(parent,rest,free,value):
        if not rest:
            leaf(value,parent)
            return
        bit=rest[-1]; temp=free[0]
        e.emit('X',bit)
        e.emit('CCX',parent,bit,temp)
        e.emit('X',bit)
        walk(temp,rest[:-1],free[1:],value)
        e.emit('CX',parent,temp)
        walk(temp,rest[:-1],free[1:],value+(1<<(len(rest)-1)))
        m=e.mx(temp)
        e.emit('CZ_if',parent,bit,m)
    top=address[-1]
    e.emit('X',top)
    walk(top,address[:-1],helpers,0)
    e.emit('X',top)
    walk(top,address[:-1],helpers,1<<(len(address)-1))


def dense_emit(w,b,mu,L,table,omit_sign=False):
    require(L>=2 and L&(L-1)==0 and mu<=b,'dense dimensions')
    rowbits=L.bit_length()-1
    require(w>rowbits+1,'high address needed')
    m=(b+mu-1)//mu
    J=list(range(w)); y=list(range(w,w+b)); d=list(range(w+b,w+b+mu*L))
    base=w+b+mu*L
    # Row and high decoders share helpers; two read elbows are additional.
    helpers=list(range(base,base+max(w-rowbits-2,rowbits-1)))
    elbows=[base+len(helpers),base+len(helpers)+1]
    e=Emitter()
    def read(payload):
        def row(l,s):
            for c,output in enumerate(payload):
                t,u=elbows; dirty=d[l*mu+c]
                e.emit('CCX',s,output,t)
                e.emit('CCX',J[0],t,u)
                e.emit('CX',u,dirty)
                e.emit('CX',t,u)
                e.emit('CZ',u,dirty)
                e.emit('CX',t,u)
                coin=e.mx(u); e.emit('CZ_if',J[0],t,coin)
                coin=e.mx(t); e.emit('CZ_if',s,output,coin)
        unary(e,J[1:1+rowbits],helpers,row)
    for q in y: e.emit('H',q)
    xors=[('CX',y[j*mu+c],y[c]) for j in range(1,m) for c in range(min(mu,b-j*mu))]
    e.gates.extend(xors); read(y[:mu]); e.gates.extend(reversed(xors))
    for j in range(m+1):
        def high(q,s):
            phi=0
            for l in range(L):
                even=table(2*L*q+2*l); odd=table(2*L*q+2*l+1)
                a=(even>>(j*mu))&((1<<mu)-1) if j<m else 0
                z=(odd>>(j*mu))&((1<<mu)-1) if j<m else 0
                olda=(even>>((j-1)*mu))&((1<<mu)-1) if j else 0
                oldz=(odd>>((j-1)*mu))&((1<<mu)-1) if j else 0
                if j==m:
                    for c in set_bits(olda|oldz):
                        if olda>>c&1: e.emit('CX',s,d[l*mu+c])
                        if oldz>>c&1: e.emit('CZ',s,d[l*mu+c])
                else:
                    dz=z^oldz; da=a^olda
                    phi^=(olda&dz).bit_count()&1
                    for c in set_bits(dz|da):
                        if dz>>c&1: e.emit('CZ',s,d[l*mu+c])
                        if da>>c&1: e.emit('CX',s,d[l*mu+c])
            if phi and not (omit_sign and j==1): e.emit('Z',s)
        unary(e,J[rowbits+1:],helpers,high)
        if j<m: read(y[j*mu:min(b,(j+1)*mu)])
    for q in y: e.emit('H',q)
    return e,J,y,d,helpers+elbows


def dense_vector(omit_sign=False):
    rng=random.Random(19)
    table=[rng.getrandbits(6) for _ in range(16)]
    e,J,y,d,h=dense_emit(4,6,2,2,table.__getitem__,omit_sign)
    env=list(range(max(h)+1,max(h)+1+len(d)))
    initial={x+sum(((v>>k)&1)*((1<<q)+(1<<env[k])) for k,q in enumerate(d)):1/16
             for x in range(16) for v in range(16)}
    expected={i|(table[i&15]<<4):a for i,a in initial.items()}
    fs=[]
    for seed in range(2):
        actual,_=vector_run(e.gates,initial,seed)
        fs.append(fidelity(expected,actual))
        if omit_sign:
            require(set(actual)==set(expected) and all(abs(abs(actual[i])**2-abs(expected[i])**2)<1e-14 for i in expected),'mutant basis probability changed')
    if not omit_sign: require(all(1-f<1e-15 for f in fs),'dense coherent fidelity')
    return dict(minimum_fidelity=min(fs),maximum_infidelity=max(1-f for f in fs),
                trajectories=2,table=table,stream=e.summary())


def negative_p256_fold():
    out={}
    for variant in ('3clean','dirty'):
        e,t,c,d=adder(161,C,variant)
        rng=random.Random(991)
        vals=[rng.getrandbits(64) for _ in range(max(t+c+d)+1)]
        for q in c: vals[q]=0
        route={0:2,2:0}
        phases=[bits_run(e.gates,list(vals),random.Random(8),route,static=v)
                for v in (0,MASK,0xAAAAAAAAAAAAAAAA)]
        require(phases==[0,0,0],'static-mask mutant witness')
        p=bits_run(e.gates,list(vals),random.Random(8),route)
        require(p!=0,'IID routing mutant survived')
        out[variant]=dict(status='FAIL_DETECTED_AS_EXPECTED',static_masks_missed=3,iid_phase_error_lanes=p.bit_count())
    e,t,c,d=adder(161,C,'dirty')
    gates=list(e.gates)
    index=next(k for k in reversed(range(len(gates))) if gates[k][0]=='CCX' and gates[k][-1] in d)
    del gates[index]
    initial=[random.Random(400+q).getrandbits(64) for q in range(max(t+c+d)+1)]
    for q in c: initial[q]=0
    vals=list(initial); bits_run(gates,vals,random.Random(3))
    errors=sum((vals[q]^initial[q]).bit_count() for q in d)
    require(errors>0,'dirty corruption undetected')
    v=vector_p256_fold(mutate=True)
    require(v['maximum_infidelity']>0.01,'entangled dirty corruption undetected')
    return dict(NC1=out,NC2=dict(status='FAIL_DETECTED_AS_EXPECTED',dirty_error_bits=errors,statevector=v))

def set_bits(x):
    while x:
        bit=x&-x
        yield bit.bit_length()-1
        x^=bit


def phasefix_emit(w,table):
    """Berry-Gidney one-bit phase lookup, branch-specialized classical table.

    Split a one-hot flag into lambda leaves using 255 temporary ANDs; apply
    the high-address diagonal table, then erase flags by measured ANDs.
    """
    e=Emitter(); lowbits=w//2; lam=1<<lowbits
    address=list(range(w)); bank=list(range(w,w+lam))
    helpers=list(range(w+lam,w+lam+w-lowbits-1))
    e.emit('X',bank[0])
    nodes=[]
    for level in range(lowbits):
        for k in range(1<<level):
            a=bank[k]; b=bank[k+(1<<level)]; ctrl=address[level]
            e.emit('CCX',ctrl,a,b); e.emit('CX',b,a)
            nodes.append((ctrl,a,b))
    def high(q,s):
        for l in range(lam):
            if table((q<<lowbits)|l): e.emit('CZ',s,bank[l])
    unary(e,address[lowbits:],helpers,high)
    for ctrl,a,b in reversed(nodes):
        e.emit('CX',b,a)
        m=e.mx(b); e.emit('CZ_if',ctrl,a,m)
    e.emit('X',bank[0])
    return e,address,bank+helpers


def joint_dense_unlookup(table):
    e,J,y,d,h=dense_emit(4,6,2,2,table.__getitem__)
    env=list(range(max(h)+1,max(h)+1+len(d)))
    initial={x+sum(((v>>k)&1)*((1<<q)+(1<<env[k])) for k,q in enumerate(d)):1/16
             for x in range(16) for v in range(16)}
    payload_ids=[e.mx(q) for q in y]
    fs=[]
    for seed in range(2):
        state,_,outcomes=vector_run(e.gates,initial,seed,return_outcomes=True)
        mask=sum(outcomes[m]<<k for k,m in enumerate(payload_ids))
        fix,_,anc=phasefix_emit(4,lambda x:(table[x]&mask).bit_count()&1)
        mapping={q:q for q in J}
        mapping.update({q:max(env)+1+i for i,q in enumerate(anc)})
        gates=remap(fix.gates,mapping)
        state,_=vector_run(gates,state,seed+80)
        fs.append(fidelity(initial,state))
    require(all(1-f<1e-15 for f in fs),'joint QROM and phasefix')
    return dict(trajectories=2,minimum_fidelity=min(fs),maximum_infidelity=max(1-f for f in fs))


def remap(gates,mapping,measurement_offset=0):
    out=[]
    for g in gates:
        measured=g[0] in ('M_X','Z_if','CZ_if')
        wires=g[1:-1] if measured else g[1:]
        out.append((g[0],*(mapping[q] for q in wires),*((g[-1]+measurement_offset,) if measured else ())))
    return out


def production_table(b,mu):
    """Deterministic sparse stress family, NOT an ECC point table.

    All payload positions are reachable across addresses. A dense random
    production table would emit tens of millions of Clifford gates.
    """
    return [1<<((x*73+(x>>5)*19)%b) for x in range(65536)]



class Allocator:
    def __init__(self,cap=1243):
        self.live={}; self.borrowed=set(); self.peak=0; self.cap=cap; self.instructions=0
    def allocate(self,wires,owner):
        require(not set(wires)&self.live.keys(),'allocation overlap')
        self.live.update((q,owner) for q in wires)
    def borrow(self,wires,forbidden):
        require(set(wires)<=self.live.keys(),'borrow dead wire')
        require(not set(wires)&(set(forbidden)|self.borrowed),'illegal active-wire dirty borrow')
        self.borrowed.update(wires)
    def release(self,wires):
        require(set(wires)<=self.borrowed,'release not borrowed')
        self.borrowed.difference_update(wires)
    def free(self,wires):
        require(not set(wires)&self.borrowed,'free borrowed')
        for q in wires:
            require(q in self.live,'free dead wire'); del self.live[q]
    def instruction(self,g):
        q=g[1:-1] if g[0] in ('M_X','Z_if','CZ_if') else g[1:]
        require(all(w in self.live for w in q),'instruction uses dead wire')
        require(len(set(q))==len(q),'instruction wire alias')
        self.instructions+=1; self.peak=max(self.peak,len(self.live))
        require(self.peak<=self.cap,'live width exceeds cap')


def hybrid(e,a,b,helpers,subtract=False):
    """64 low CDKM bits and 192 upper measured Gidney carry bits."""
    n=len(a); split=min(64,n); carry=helpers[0]
    if subtract:
        for q in b: e.emit('X',q)
    for k in range(split):
        prev=carry if k==0 else a[k-1]
        e.emit('CX',a[k],b[k]); e.emit('CX',a[k],prev); e.emit('CCX',b[k],prev,a[k])
    for k in range(split,n):
        prev=a[split-1] if k==split and split else (carry if k==0 else helpers[k-split])
        nxt=helpers[k-split+1]
        e.emit('CX',prev,a[k]); e.emit('CX',prev,b[k]); e.emit('CCX',a[k],b[k],nxt); e.emit('CX',prev,nxt)
    for k in reversed(range(split,n)):
        prev=a[split-1] if k==split and split else (carry if k==0 else helpers[k-split])
        nxt=helpers[k-split+1]
        e.emit('CX',prev,nxt); m=e.mx(nxt); e.emit('CZ_if',a[k],b[k],m)
        e.emit('CX',prev,a[k]); e.emit('CX',a[k],b[k])
    for k in reversed(range(split)):
        prev=carry if k==0 else a[k-1]
        e.emit('CCX',b[k],prev,a[k]); e.emit('CX',a[k],prev); e.emit('CX',prev,b[k])
    if subtract:
        for q in b: e.emit('X',q)


def check_hybrid():
    rng=random.Random(61)
    e=Emitter(); a=list(range(256)); b=list(range(256,512)); h=list(range(512,705))
    hybrid(e,a,b,h,True)
    xs=[rng.getrandbits(256) for _ in range(64)]; ys=[rng.getrandbits(256) for _ in range(64)]
    vals=pack(xs,256)+pack(ys,256)+[0]*193
    require(bits_run(e.gates,vals,rng)==0,'hybrid phase')
    require(vals[:256]==pack(xs,256) and vals[256:512]==pack([(y-x)%2**256 for x,y in zip(xs,ys)],256),'hybrid data')
    require(not any(vals[512:]),'hybrid clean')
    return e.summary()

def slice_check(e,w,b,mu,L,address,table):
    """Project the ACTUAL emitted instructions at a fixed classical address.

    Decoder wires remain classical. Each output-column/dirty-row/environment
    factor is propagated as a complex statevector, including its read elbows.
    No table oracle replaces any quantum instruction.
    """
    base=w+b+mu*L
    helper_count=max(w-(L.bit_length()-1)-2,L.bit_length()-2)
    elbows={base+helper_count,base+helper_count+1}
    classical={q:((address>>q)&1) for q in range(w)}
    classical.update({q:0 for q in range(base,base+helper_count)})
    coins={}; rng=random.Random(800+address); phase=0
    streams=[[] for _ in range(mu)]
    current=0
    for g in e.gates:
        op=g[0]; qs=g[1:-1] if op in ('M_X','Z_if','CZ_if') else g[1:]
        dynamic=[q for q in qs if w<=q<base or q in elbows]
        if not dynamic:
            if op=='X': classical[qs[0]]^=1
            elif op=='CX': classical[qs[1]]^=classical[qs[0]]
            elif op=='CCX': classical[qs[2]]^=classical[qs[0]]&classical[qs[1]]
            elif op=='Z': phase^=classical[qs[0]]
            elif op=='M_X':
                coins[g[-1]]=rng.getrandbits(64) # Independent event masks; lane zero fixes trajectory.
                phase^=classical[qs[0]]&(coins[g[-1]]&1); classical[qs[0]]=0
            elif op=='CZ_if': phase^=classical[qs[0]]&classical[qs[1]]&(coins[g[-1]]&1)
            elif op=='Reset': require(classical[qs[0]]==0,'decoder reset')
            else: raise ValueError('unexpected classical projection gate')
            continue
        columns={((q-w)%mu if q<w+b else (q-w-b)%mu) for q in dynamic if q not in elbows}
        require(len(columns)<=1,'slice coupling')
        if columns: current=next(iter(columns))
        packet_count=(b-current+mu-1)//mu
        def local(q):
            if q in elbows: return packet_count+2*L+q-(base+helper_count)
            if q<w+b: return (q-w)//mu
            return packet_count+(q-w-b)//mu
        if op in ('X','CX','CCX'):
            require(qs[-1] not in classical,'dynamic control into classical decoder')
            if any(classical[q]==0 for q in qs[:-1] if q in classical): continue
            ctrl=[local(q) for q in qs[:-1] if q not in classical]
            streams[current].append((('X','CX','CCX')[len(ctrl)],*ctrl,local(qs[-1])))
        elif op in ('Z','CZ','Z_if','CZ_if'):
            if any(classical[q]==0 for q in qs if q in classical): continue
            dyn=[local(q) for q in qs if q not in classical]
            require(dyn,'empty projected phase')
            label=('Z','CZ')[len(dyn)-1]+('_if' if op.endswith('_if') else '')
            streams[current].append((label,*dyn,*((g[-1],) if op.endswith('_if') else ())))
        else:
            streams[current].append((op,local(qs[0]),*((g[-1],) if op=='M_X' else ())))
    require(phase==0,'decoder net phase')
    worst=0.
    for c,gates in enumerate(streams):
        packets=(b-c+mu-1)//mu
        initial={sum(((v>>l)&1)*((1<<(packets+l))+(1<<(packets+L+l))) for l in range(L)):complex(1/math.sqrt(1<<L))
                 for v in range(1<<L)}
        word=sum(((table[address]>>(j*mu+c))&1)<<j for j in range(packets))
        expected={i|word:a for i,a in initial.items()}
        state,_=vector_run(gates,initial,address+c)
        f=fidelity(expected,state); worst=max(worst,1-f)
        require(1-f<1e-15,'production tensor slice fidelity')
    return dict(address=address,slices=mu,payload_bits=b,maximum_infidelity=worst)


def production(quick=False):
    """Quick mode replays CCX gates and their lifetimes. Full mode also hashes every Clifford gate."""
    summaries=[]; total=Counter(); allocator=Allocator(); receipts=[]
    stream_hash=hashlib.sha256()
    for episode,(b,mu,L,active) in enumerate(((512,171,4,512),(256,86,8,533),(512,171,4,512)),1):
        table=production_table(b,mu)
        e,J,y,d,h=dense_emit(16,b,mu,L,table.__getitem__)
        dense_summary={} if quick else e.summary()
        if not quick and episode<3:
            for sample in (0,0xA73B,65535):
                receipts.append(slice_check(e,16,b,mu,L,sample,table))
        core=list(range(active)); address=list(range(active,active+16)); payload=list(range(active+16,active+16+b))
        idle=list(range(active+16+b,active+16+b+mu*L-512))
        helpers=list(range(idle[-1]+1,idle[-1]+1+len(h)))
        allocator.allocate(core,'core'); allocator.allocate(address,'J'); allocator.allocate(payload,'payload')
        allocator.allocate(idle,'idle'); allocator.allocate(helpers,'dense_helpers')
        dirty=core[:512]+idle
        allocator.borrow(dirty,address+payload+helpers)
        mapping=dict(zip(J,address)); mapping.update(zip(y,payload)); mapping.update(zip(d,dirty)); mapping.update(zip(h,helpers))
        episode_count=Counter(); episode_instructions=0
        def consume(gates):
            nonlocal episode_instructions
            for g in gates:
                allocator.instruction(g)
                total[g[0]]+=1; episode_count[g[0]]+=1; episode_instructions+=1
                if not quick:
                    stream_hash.update((repr(g)+'\n').encode())
        consume(remap([g for g in e.gates if g[0]=='CCX'] if quick else e.gates,mapping))
        allocator.release(dirty); allocator.free(helpers); allocator.free(idle)
        carries=list(range(active+16+b,active+16+b+193)); allocator.allocate(carries,'hybrid')
        seam=Emitter()
        for start in range(0,b,256): hybrid(seam,payload[start:start+256],core[start:start+256],carries,episode!=2)
        seam.emit('CCX',address[0],payload[0],core[0])
        consume(seam.gates)
        allocator.free(carries)
        measured=Emitter()
        for q in payload: measured.mx(q)
        consume(measured.gates); allocator.free(payload)
        # A concrete measurement branch; classical preprocessing forms s(J).
        outcome_mask=random.Random(episode).getrandbits(b)
        fix,fixJ,fixH=phasefix_emit(16,lambda x:(table[x]&outcome_mask).bit_count()&1)
        anc=list(range(active+16,active+16+len(fixH)))
        allocator.allocate(anc,'unlookup')
        consume(remap(fix.gates,dict(zip(fixJ+fixH,address+anc))))
        allocator.free(anc); allocator.free(address); allocator.free(core)
        summaries.append(dict(episode=episode,dense=dense_summary,seam=seam.summary(),phasefix=fix.summary(),
                              instructions=episode_instructions,histogram=dict(sorted(episode_count.items()))))
    require(not allocator.live and not allocator.borrowed,'final live wire leak')
    require(allocator.peak==1233,'wrapper peak')
    gross=total['CCX']; credit=1472
    require(gross==101466 and gross-credit==99994,'wrapper census reconciliation')
    if quick:
        return dict(peak_Q=allocator.peak, gross_CCX=gross, incremental_CCX=gross-credit)
    return dict(status='EMITTED_TEST_TABLE_BRANCHES_NOT_FULL_PA_CERTIFICATE',episodes=summaries,
                instructions=allocator.instructions,histogram=dict(sorted(total.items())),sha256=stream_hash.hexdigest(),
                gross_CCX=gross,baseline_seam_credit=credit,incremental_CCX=gross-credit,peak_Q=allocator.peak,
                requested_gross_100015_bound_satisfied=gross<=100015,slice_checks=receipts,
                limitations=['Sparse stress tables, not ECC points; no runtime claim for dense random tables',
                             'Phasefix streams specialize concrete payload measurement outcomes; classical s(J) preprocessing is explicit',
                             'Seams are modulo 2^256 primitives, not certified modular point-addition seams'])


def allocator_negatives():
    caught=0
    for bad in (0,1):
        a=Allocator(); a.allocate(range(4),'example')
        try: a.borrow([bad],[0,1])
        except ValueError: caught+=1
    a=Allocator(); a.allocate(range(1248),'retained_helpers')
    try: a.instruction(('X',0))
    except ValueError: caught+=1
    require(caught==3,'allocator mutants survived')
    return dict(status='FAIL_DETECTED_AS_EXPECTED',rejected_probes=caught,retained_helpers_peak=1248,cap=1243)

def composed_folds(k,variant):
    require(k in (1,2,4),'fold composition width')
    e=Emitter(); regs=list(range(256)); clean=list(range(256+k,256+k+(3 if variant=='3clean' else 2)))
    spectators=list(range(clean[-1]+1,clean[-1]+65))
    records=[]
    for step in range(k):
        retained=regs[0]; high=256+step; output=regs[1:]+[high]
        f,t,c,d=adder(161,C,variant)
        mapping={0:retained}; mapping.update(zip(t,output[95:])); mapping.update(zip(c,clean))
        mapping.update(zip(d,output[:95]+spectators))
        e.gates.extend(remap(f.gates,mapping,e.measurements)); e.measurements+=f.measurements
        records.append((mapping,retained,high)); regs=output
    split=len(e.gates)
    for mapping,retained,high in reversed(records):
        r,_,_,_=adder(161,(-C)%2**161,variant)
        e.gates.extend(remap(r.gates,mapping,e.measurements)); e.measurements+=r.measurements
        regs=[retained]+regs[:-1]
    return e,split,records,clean,spectators


def check_composed():
    result={}
    for variant in ('3clean','dirty'):
        result[variant]={}
        for k in (1,2,4):
            e,split,records,c,s=composed_folds(k,variant)
            rng=random.Random(k)
            xs=[rng.getrandbits(256) for _ in range(64)]
            xs[:2]=[0,2**256-1]
            vals=pack(xs,256)+[0]*(k+len(c))+[rng.getrandbits(64) for _ in s]
            original=list(vals)
            require(bits_run(e.gates[:split],vals,rng)==0,'composed forward phase')
            output=list(range(k,256))+list(range(256,256+k))
            ys=xs[:]
            for _ in range(k): ys=[(x+(x&1)*P)>>1 for x in ys]
            require([vals[q] for q in output]==pack(ys,256),'composed forward')
            require(bits_run(e.gates[split:],vals,rng)==0,'composed reverse phase')
            require(vals==original,'composed restoration')
            result[variant][str(k)]=dict(shots=64,clean_wires=len(c)+k,roundtrip_CCX=Counter(g[0] for g in e.gates)['CCX'])
    return result


SOURCE_BASE='external_repos/gidney-constant-adder/src/constadd/'
SOURCE_FILES=['_add_3_clean.py','_add_n_dirty_2_clean.py','_add_2_clean_vented.py','_add_n_clean.py','_carry_xor.py',
              'circuit/_val.py','circuit/_op.py','circuit/_circuit_builder.py']



if __name__ == '__main__':
    print(json.dumps(production(), indent=2))
