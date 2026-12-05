"""Five-load constant-ancilla word wrapper. Packed EEA counts are archived in results."""
from collections import Counter
import functools
import hashlib, json, math, random
MASK = (1 << 64) - 1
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

def bits_run(gates, values, rng, routing=None, static=None):
    phase=0
    coins={}
    # Generate independently per event, including outcomes of later events for routing mutations.
    for g in gates:
        if g[0]=='M_X':
            require(g[2] not in coins,'duplicate measurement event')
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
    require(L>=2 and L&(L-1)==0 and 0<mu<=b,'dense dimensions')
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
    """Coherent QROM lookup, CDKM addition, payload erasure and phase correction, with Bell dirt."""
    e,J,y,d,h=dense_emit(4,6,2,2,table.__getitem__)
    env=list(range(max(h)+1,max(h)+1+len(d)))
    target=list(range(max(env)+1,max(env)+7)); carry=max(target)+1
    initial={}; expected={}
    wordmask=63<<target[0]
    for x in range(16):
        for v in range(16):
            for z in (0,1,31,63):
                i=x+sum(((v>>k)&1)*((1<<q)+(1<<env[k])) for k,q in enumerate(d))+(z<<target[0])
                amplitude=complex(1 if x&1 else -1,1 if z&1 else -1)/math.sqrt(2048)
                initial[i]=amplitude
                expected[(i&~wordmask)|(((z+table[x])&63)<<target[0])]=amplitude
    cdkm(e,y,target,carry)
    payload_ids=[e.mx(q) for q in y]
    fs=[]
    for seed in range(2):
        state,_,outcomes=vector_run(e.gates,initial,seed,return_outcomes=True)
        mask=sum(outcomes[m]<<k for k,m in enumerate(payload_ids))
        fix,_,anc=phasefix_emit(4,lambda x:(table[x]&mask).bit_count()&1)
        mapping={q:q for q in J}
        mapping.update({q:carry+1+i for i,q in enumerate(anc)})
        gates=remap(fix.gates,mapping)
        state,_=vector_run(gates,state,seed+80)
        fs.append(fidelity(expected,state))
    require(all(1-f<1e-14 for f in fs),'joint QROM, CDKM and phasefix')
    return dict(trajectories=2,minimum_fidelity=min(fs),maximum_infidelity=max(1-f for f in fs),
                target_bits=6,Bell_dirty_wires=4,operation='lookup_add_unlookup')


def remap(gates,mapping,measurement_offset=0):
    out=[]
    for g in gates:
        measured=g[0] in ('M_X','Z_if','CZ_if')
        wires=g[1:-1] if measured else g[1:]
        out.append((g[0],*(mapping[q] for q in wires),*((g[-1]+measurement_offset,) if measured else ())))
    return out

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

def cdkm(e, a, b, carry, subtract=False):
    """Cuccaro MAJ/UMA modulo 2**n; source and one clean carry restored."""
    require(len(a) == len(b) and len(a) > 0, 'CDKM dimensions')
    require(len(set(a+b+[carry])) == 2*len(a)+1, 'CDKM alias')
    if subtract:
        for q in b:
            e.emit('X', q)
    for k in range(len(a)):
        prev = carry if k == 0 else a[k-1]
        e.emit('CX', a[k], b[k])
        e.emit('CX', a[k], prev)
        e.emit('CCX', b[k], prev, a[k])
    for k in reversed(range(len(a))):
        prev = carry if k == 0 else a[k-1]
        e.emit('CCX', b[k], prev, a[k])
        e.emit('CX', a[k], prev)
        e.emit('CX', prev, b[k])
    if subtract:
        for q in b:
            e.emit('X', q)


class Coins:
    """One fresh 64-bit PRNG draw per measurement; records all draws."""
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.calls = 0
        self.hash = hashlib.sha256()
    def getrandbits(self, n):
        require(n == 64, 'IL-06 requires 64-bit event masks')
        v = self.rng.getrandbits(n)
        self.calls += 1
        self.hash.update(v.to_bytes(8, 'little'))
        return v


def iid_probe(static=False):
    # Two identical temporary ANDs with independent measurement erasures.
    # Omitting both corrections is invisible under a reused mask.
    gates = [('CCX',0,1,2),('M_X',2,0),('Reset',2),
             ('CCX',0,1,2),('M_X',2,1),('Reset',2)]
    coins = Coins(18006)
    phase = bits_run(gates, [MASK,MASK,0], coins, static=0 if static else None)
    if not static:
        require(coins.calls == 2 and phase != 0, 'IL-06 static-mask blind spot')
    return {'mask_draws':coins.calls, 'error_lanes':phase.bit_count(),
            'coin_sha256':coins.hash.hexdigest()}


@functools.lru_cache(None)
def seam_check(blocks=1563, mutate=False):
    rng = random.Random(18018)
    n = 256
    e = Emitter()
    cdkm(e, list(range(n)), list(range(n,2*n)), 2*n)
    gates = list(e.gates)
    if mutate:
        del gates[next(i for i,g in enumerate(gates) if g[0] == 'CCX')]
    errors = clean = 0
    boundaries = [0,1,(1<<n)-1] + [v for k in (1,2,31,32,63,64,127,128,254,255)
                                               for v in ((1<<k)-1,1<<k,(1<<k)+1)]
    for j in range(blocks):
        xs = [rng.getrandbits(n) for _ in range(64)]
        ys = [rng.getrandbits(n) for _ in range(64)]
        if j == 0:
            xs[:len(boundaries)] = boundaries
            ys[:len(boundaries)] = [1]*len(boundaries)
        for subtract in (False,True):
            stream = gates
            if subtract:
                stream = [('X',q) for q in range(n,2*n)] + gates + [('X',q) for q in range(n,2*n)]
            values = pack(xs,n)+pack(ys,n)+[0]
            phase = bits_run(stream,values,Coins(18000+j))
            target = pack([(y-x if subtract else y+x) % (1<<n) for x,y in zip(xs,ys)],n)
            bad = phase
            for x,y in zip(values[:n],pack(xs,n)):
                bad |= x^y
            for x,y in zip(values[n:2*n],target):
                bad |= x^y
            errors += bad.bit_count()
            clean += values[-1].bit_count()
    if not mutate:
        require(errors == clean == 0, 'CDKM verification')
    return {'shots_per_direction':blocks*64, 'directions':2, 'data_phase_errors':errors,
            'clean_errors':clean,'clean_ancillas':1,'stream':e.summary(),
            'M_X_gates':0, 'IL06':'VACUOUS_FOR_UNITARY_CDKM; tested separately on QROM AND erasures',
            'boundary_values':len(boundaries)}


class Lifetime:
    def __init__(self, cap):
        self.cap = cap
        self.live = {}
        self.borrowed = set()
        self.peak = 0
        self.histogram = Counter()
        self.hash = hashlib.sha256()
    def allocate(self, wires, owner):
        wires = list(wires)
        require(len(set(wires)) == len(wires), 'duplicate allocation')
        require(not set(wires)&self.live.keys(), 'allocation overlap')
        require(len(self.live)+len(wires) <= self.cap, 'wire-lifetime overflow')
        self.live.update((q,owner) for q in wires)
        self.peak = max(self.peak,len(self.live))
    def borrow(self, wires, forbidden):
        require(all(w in self.live for w in wires), 'borrow dead wire')
        require(not set(wires)&(set(forbidden)|self.borrowed), 'active borrow overlap')
        self.borrowed.update(wires)
    def release(self, wires):
        require(set(wires) <= self.borrowed, 'release nonborrowed')
        self.borrowed.difference_update(wires)
    def free(self, wires):
        require(not set(wires)&self.borrowed, 'free borrowed wire')
        require(all(w in self.live for w in wires), 'free dead wire')
        for q in wires:
            del self.live[q]
    def emit(self, gate):
        require(gate[0] in ('X','CX','CCX','H','Z','M_X','CZ_if','Reset'), 'non-elementary gate')
        wires = gate[1:-1] if gate[0] in ('M_X','CZ_if') else gate[1:]
        require(len(set(wires)) == len(wires), 'gate alias')
        require(all(w in self.live for w in wires), 'use dead wire')
        self.histogram[gate[0]] += 1
        self.hash.update((repr(gate)+'\n').encode())
    def consume(self, gates):
        for g in gates:
            # Expand diagonal CZ to the requested elementary alphabet.
            if g[0] == 'CZ':
                for t in (('H',g[2]),('CX',g[1],g[2]),('H',g[2])):
                    self.emit(t)
            else:
                self.emit(g)


def allocation_probe(kind):
    a = Lifetime(851)
    a.allocate(range(512),'coordinates')
    a.allocate(range(512,528),'address')
    a.allocate(range(528,784),'payload')
    if kind == 'legacy':
        a.allocate(range(784,977),'legacy193')
    elif kind == 'packet':
        # mu=200,L=4: 800 dirty wires; only 512 existing idle wires.
        a.allocate(range(784,784+800-512),'extra_dirty')
    elif kind == 'overlap':
        a.borrow([528],[528])
    else:
        raise ValueError('unknown allocation probe')


@functools.lru_cache(None)
def wrapper(cap=851, quick=False):
    require(cap in (851,976), 'wrapper cap')
    # Five sequential coordinate loads avoid the old 512-bit live payload.
    w,b,mu,L = 16,256,128,4
    table = [1<<((x*73+(x>>5)*19)%b) for x in range(1<<w)]
    e,J,y,d,h = dense_emit(w,b,mu,L,table.__getitem__)
    receipts = [] if quick else [slice_check(e,w,b,mu,L,x,table) for x in (0,0xA73B,65535)]
    tracker = Lifetime(cap)
    core = list(range(512)); address=list(range(512,528)); payload=list(range(528,784))
    helper=list(range(784,784+len(h)))
    mapping = dict(zip(J+y+d+h,address+payload+core+helper))
    dense = remap([g for g in e.gates if g[0]=='CCX'] if quick else e.gates,mapping)
    measurements = 0
    episodes=[]
    for episode in range(5):
        before=tracker.histogram.copy()
        tracker.allocate(core,'coordinates')
        tracker.allocate(address,'address')
        tracker.allocate(payload,'payload')
        tracker.allocate(helper,'QROM_helpers')
        tracker.borrow(core,address+payload+helper)
        tracker.consume(remap(dense,{q:q for q in tracker.live},measurements))
        measurements += e.measurements
        tracker.release(core)
        tracker.free(helper)
        tracker.allocate([784],'CDKM_carry')
        seam=Emitter()
        cdkm(seam,payload,core[256*(episode%2):256*(episode%2)+256],784,episode!=2)
        tracker.consume(seam.gates)
        tracker.free([784])
        erasure=Emitter()
        for q in payload:
            erasure.mx(q)
        tracker.consume(remap(erasure.gates,{q:q for q in payload},measurements))
        measurements += erasure.measurements
        tracker.free(payload)
        # Concrete classical branch specialization; one independent bit per M_X.
        coin=Coins(18070+episode)
        mask=sum((coin.getrandbits(64)&1)<<k for k in range(b))
        fix,fj,fh=phasefix_emit(w,lambda x:(table[x]&mask).bit_count()&1)
        anc=list(range(528,528+len(fh)))
        tracker.allocate(anc,'unlookup_helpers')
        tracker.consume(remap(fix.gates,dict(zip(fj+fh,address+anc)),measurements))
        measurements += fix.measurements
        tracker.free(anc); tracker.free(address); tracker.free(core)
        episodes.append({'episode':episode,'histogram':dict(sorted((tracker.histogram-before).items())),
                         'payload_mask_sha256':coin.hash.hexdigest()})
    require(not tracker.live and not tracker.borrowed,'lifetime leak')
    # Baseline is explicitly the five SAME mod-2**256 seams run without QROM.
    credit=5*512
    if quick:
        gross = tracker.histogram['CCX']
        return dict(measured_wrapper_peak_Q=tracker.peak, gross_CCX=gross, net_over_same_CDKM_baseline_CCX=gross-credit)
    return {'cap_Q':cap,'measured_wrapper_peak_Q':tracker.peak,'w':w,'b':b,'mu':mu,'L':L,
            'dirty_wires':len(core),'clean_seam_ancillas':1,'episodes':episodes,
            'histogram':dict(sorted(tracker.histogram.items())), 'instructions':sum(tracker.histogram.values()),
            'stream_sha256':tracker.hash.hexdigest(),'gross_CCX':tracker.histogram['CCX'],
            'standalone_CDKM_baseline_CCX':credit,'net_over_same_CDKM_baseline_CCX':tracker.histogram['CCX']-credit,
            'slice_checks':receipts,'point_addition_integration':'NOT_CERTIFIED',
            'scope':'Emitted five-load modulo-word wrapper; sparse stress table and concrete measurement branches. Not modular PA substitution.'}



def packed_eea(row):
    """Assemble one point addition from nine compiled block counts."""
    blocks = row['blocks']
    total = sum(blocks[name] for name in (
        'add_const_x_minus_x2', 'cadd_const_y_minus_y2', 'idiv_fig15', 'squ_minus',
        'cadd_const_x_plus_3x2', 'imul_fig15', 'cneg_modp', 'add_const_x_plus_x2',
        'cadd_const_y_minus_y2_final'))
    return total


if __name__ == '__main__':
    print(json.dumps(wrapper(), indent=2))
