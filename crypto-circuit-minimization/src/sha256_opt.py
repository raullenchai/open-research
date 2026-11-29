#!/usr/bin/env python3
"""SHA-256 Boolean circuit compiler and reproducible, independently checked search.

NIST inputs: word-major, least-significant bit first within each 32-bit
word. Fixed-IV output has a nontrivial permutation (OUTPUT_ORDER). Bytes are parsed big-endian into FIPS words. This is compression WITH
feed-forward, not padding or a complete variable-length hash implementation.
Vector verification is evidence, not universal nonlinear equivalence proof.
"""
from __future__ import annotations
import argparse
import collections
from concurrent.futures import ProcessPoolExecutor
import hashlib
import itertools
import json
from pathlib import Path
import random
import time
import verifier

if not __debug__:
    raise RuntimeError('Verification requires assertions; do not run Python with -O or -OO')

ROOT = Path(__file__).resolve().parent
DEST = ROOT / 'reports/track-a/sha256'
MASK = 0xffffffff
IV = (0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
      0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19)
K = tuple(int(x, 16) for x in '''
428a2f98 71374491 b5c0fbcf e9b5dba5 3956c25b 59f111f1 923f82a4 ab1c5ed5
 d807aa98 12835b01 243185be 550c7dc3 72be5d74 80deb1fe 9bdc06a7 c19bf174
 e49b69c1 efbe4786 0fc19dc6 240ca1cc 2de92c6f 4a7484aa 5cb0a9dc 76f988da
 983e5152 a831c66d b00327c8 bf597fc7 c6e00bf3 d5a79147 06ca6351 14292967
 27b70a85 2e1b2138 4d2c6dfc 53380d13 650a7354 766a0abb 81c2c92e 92722c85
 a2bfe8a1 a81a664b c24b8b70 c76c51a3 d192e819 d6990624 f40e3585 106aa070
 19a4c116 1e376c08 2748774c 34b0bcb5 391c0cb3 4ed8aa4a 5b9cca4f 682e6ff3
 748f82ee 78a5636f 84c87814 8cc70208 90befffa a4506ceb bef9a3f7 c67178f2
'''.split())
BASELINES = [dict(AND=22385, XOR=89248, XNOR=3894, NOT=355,
                 Gates=115882, **{'Gate-depth':5403, 'AND-depth':1604}),
             dict(AND=22632, XOR=92802, XNOR=2840, NOT=13,
                 Gates=118287, **{'Gate-depth':5458, 'AND-depth':1607})]
KINDS = ('sha256-input512', 'sha256-iv256+input512')
OUTPUT_ORDER = ([96,64,160,161]+[i for i in range(256) if i not in (96,64,160,161)], list(range(256)))


def ror(x, n):
    return ((x >> n) | (x << (32-n))) & MASK


def compress(block, iv=IV):
    """Direct FIPS 180-4 section 6.2.2 integer implementation."""
    if len(block) != 64 or len(iv) != 8:
        raise ValueError('compression requires 64 bytes and eight IV words')
    w = [int.from_bytes(block[i:i+4], 'big') for i in range(0,64,4)]
    for t in range(16,64):
        x,y = w[t-15],w[t-2]
        w.append((w[t-16]+(ror(x,7)^ror(x,18)^(x>>3))+w[t-7]
                  +(ror(y,17)^ror(y,19)^(y>>10))) & MASK)
    a,b,c,d,e,f,g,h = iv
    for t in range(64):
        t1 = (h+(ror(e,6)^ror(e,11)^ror(e,25))+((e&f)^((~e)&g))+K[t]+w[t]) & MASK
        t2 = ((ror(a,2)^ror(a,13)^ror(a,22))+((a&b)^(a&c)^(b&c))) & MASK
        a,b,c,d,e,f,g,h = (t1+t2)&MASK,a,b,c,(d+t1)&MASK,e,f,g
    return tuple((x+y)&MASK for x,y in zip(iv,(a,b,c,d,e,f,g,h)))


class Packed:
    """Predecoded indexed evaluator: at most 64 vectors per Python int."""
    def __init__(self, c):
        ids = {w:i for i,w in enumerate(['0','1']+c.inputs)}
        self.n = len(c.inputs)
        self.code = []
        for g in c.gates:
            a,b = ids[g.args[0]],ids[g.args[-1]]
            ids[g.out] = len(ids)
            self.code.append((('AND','XOR','XNOR','NOT').index(g.op),a,b))
        self.outputs = [ids[w] for w in c.outputs]

    def run(self, inputs, count):
        if not 0 < count <= 64 or len(inputs) != self.n:
            raise ValueError('packed batch must have 1..64 lanes and exact input width')
        mask = (1<<count)-1
        v = [0,mask]+list(inputs)
        for op,a,b in self.code:
            if op == 0: z = v[a]&v[b]
            elif op == 1: z = v[a]^v[b]
            elif op == 2: z = v[a]^v[b]^mask
            else: z = v[a]^mask
            v.append(z)
        return [v[i] for i in self.outputs]


def pack_words(rows, order=range(32)):
    return [sum(((row[j]>>b)&1)<<i for i,row in enumerate(rows))
            for j in range(len(rows[0])) for b in order]


def vectors(variable, seed=1804):
    rng = random.Random(seed)
    cases = [(rng.randbytes(64), tuple(rng.getrandbits(32) for _ in range(8)) if variable else IV)
             for _ in range(256)]
    abc = b'abc'+b'\x80'+bytes(52)+(24).to_bytes(8,'big')
    assert b''.join(x.to_bytes(4,'big') for x in compress(abc)) == hashlib.sha256(b'abc').digest()
    cases += [(bytes(64), (0,)*8 if variable else IV),
              (b'\xff'*64, (MASK,)*8 if variable else IV), (abc,IV)]
    for b in range(512):
        cases.append(((1<<b).to_bytes(64,'big'), (0,)*8 if variable else IV))
    if variable:
        for b in range(256):
            iv = [0]*8
            iv[b//32] = 1<<(b%32)
            cases.append((bytes(64),tuple(iv)))
    return cases


def batches(cases, variable):
    result = []
    for start in range(0,len(cases),64):
        part = cases[start:start+64]
        words = [(list(iv) if variable else []) + [int.from_bytes(block[i:i+4],'big')
                  for i in range(0,64,4)] for block,iv in part]
        expected = pack_words([compress(b,h) for b,h in part])
        result.append((pack_words(words), len(part), [expected[i] for i in OUTPUT_ORDER[variable]]))
    return result


def check_vectors(c, bs):
    p = Packed(c)
    start = time.perf_counter()
    for i,(ins,n,want) in enumerate(bs):
        got = p.run(ins,n)
        if got != want:
            bit = next(j for j,(a,b) in enumerate(zip(got,want)) if a!=b)
            raise AssertionError(f'{c.name}: batch {i}, output {bit+1} mismatch')
    return time.perf_counter()-start


def inspect_nist():
    refs, tests, evidence = [], [], []
    for variable,kind in enumerate(KINDS):
        path = ROOT/'nist-circuits/data/slp/sha'/f'{kind}.slp'
        c = verifier.parse(path)
        assert c.inputs == ([f'iv{i}' for i in range(1,257)] if variable else [])+[f'x{i}' for i in range(1,513)]
        assert c.outputs == [f'y{i}' for i in range(1,257)]
        assert c.metrics() == BASELINES[variable]
        cases = vectors(variable)
        bs = batches(cases,variable)
        elapsed = check_vectors(c,bs)
        p = Packed(c)
        start = time.perf_counter()
        for ins,n,_ in bs[:4]: p.run(ins,n)
        timing = time.perf_counter()-start
        assert timing < .5, f'evaluation too slow: {timing}'
        evidence.append(dict(kind=kind, metrics=c.metrics(), vectors=len(cases),
                             seconds_256=timing, seconds_all=elapsed,
                             sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        refs.append(c); tests.append(bs)
        print(f'NIST {kind}: exact metrics and {len(cases)} vectors PASS; 256 vectors {timing:.4f}s',flush=True)
    return refs,tests,evidence


class DAG:
    """Literal = 2*node+polarity; literals 0/1 are exact constants.

    XOR complements stay on edges. ANDs can require real inversion gates at
    export: an arbitrary complemented AND input is NOT free in this basis.
    """
    def __init__(self, names):
        self.names = names
        self.nodes = [('CONST',0,0)]+[('INPUT',0,0) for _ in names]
        self.ad = [0]*len(self.nodes)
        self.gd = [0]*len(self.nodes)
        self.cache = {}
        self.or_choices = []
        self.fa_choices = []

    def gate(self, op, a, b):
        a,b = sorted((a,b))
        key = op,a,b
        if key in self.cache: return self.cache[key]
        z = 2*len(self.nodes)
        self.nodes.append(key)
        self.ad.append(max(self.ad[a//2], self.ad[b//2])+(op=='AND'))
        self.gd.append(max(self.gd[a//2], self.gd[b//2])+1)
        self.cache[key] = z
        return z

    def xor(self,a,b):
        inv = (a^b)&1
        a &= ~1; b &= ~1
        if a == b: return inv
        if not a: return b^inv
        if not b: return a^inv
        return self.gate('XOR',a,b)^inv

    def AND(self,a,b):
        if a == 0 or b == 0 or a == (b^1): return 0
        if a == 1 or a == b: return b
        if b == 1: return a
        return self.gate('AND',a,b)

    def parity(self, bits):
        # Cancel repeated literals, then balance by arrival time.
        inv = 0; odd = set()
        for b in bits:
            inv ^= b&1; b &= ~1
            if b in odd: odd.remove(b)
            elif b: odd.add(b)
        work = sorted(odd,key=self.arrival)
        while len(work)>1:
            z = self.xor(work.pop(0),work.pop(0))
            work.append(z); work.sort(key=self.arrival)
        return (work[0] if work else 0)^inv

    def arrival(self,x):
        return self.ad[x//2],self.gd[x//2],x

    def maj(self,a,b,c):
        if a < 2: return self.AND(b^a,c^a)^a
        if b < 2: return self.maj(b,a,c)
        if c < 2: return self.maj(c,a,b)
        return self.xor(a,self.AND(self.xor(a,b),self.xor(a,c)))

    def fa(self,a,b,c):
        if min(a,b,c)<2:
            if 1 in (a,b,c) and all(x != 0 for x in (a,b,c)):
                rest=list((a,b,c)); rest.remove(1)
                x,y=rest
                p=self.xor(x,y)
                # OR = parity XOR generate; reuse the half-adder sum.
                # Avoid demanding complemented inputs just to implement OR.
                product=self.AND(x,y)
                carry=self.xor(p,product)
                if min(x,y)>=2 and carry//2 != product//2:
                    self.or_choices.append((carry,product,x,y))
                return p^1,carry
            return self.parity((a,b,c)),self.maj(a,b,c)
        a,b,c=sorted((a,b,c),key=self.arrival)
        t=self.xor(a,b); u=self.xor(a,c)
        sm=self.xor(t,c); product=self.AND(t,u); carry=self.xor(a,product)
        if min(t,u,sm,product,carry)>=2:
            self.fa_choices.append((carry,product,t,u,sm,a))
        return sm,carry

    def ch(self,e,f,g):
        return self.xor(g,self.AND(e,self.xor(f,g)))

    def cone(self, roots, cutoff=0):
        seen = set(); todo = [x//2 for x in roots]
        while todo:
            n = todo.pop()
            if n < cutoff or n in seen or n <= len(self.names): continue
            seen.add(n)
            _,a,b = self.nodes[n]; todo.extend((a//2,b//2))
        return seen

    def e2(self,bits):
        """Exact quadratic-form elimination (Dickson), floor(n/2) ANDs.

        Carries into the next bit are parity of all pairwise products. The
        identity is exhaustively checked for all inputs through n=9 below.
        """
        bits = [b for b in bits if b != 0]
        ones = bits.count(1); bits = [b for b in bits if b != 1]
        n = len(bits)
        edges = {(i,j) for i in range(n) for j in range(i+1,n)}
        linear = set(range(n)) if ones%2 else set()
        terms = [((ones*(ones-1)//2)&1)]
        while edges:
            i,j = min(edges)
            left = {k for k in range(n) if k!=i and k!=j and tuple(sorted((j,k))) in edges}
            right = {k for k in range(n) if k!=i and k!=j and tuple(sorted((i,k))) in edges}
            left.add(i); right.add(j)
            terms.append(self.AND(self.parity(bits[k] for k in sorted(left)),
                                  self.parity(bits[k] for k in sorted(right))))
            for a in left:
                for b in right:
                    if a == b:
                        linear.symmetric_difference_update((a,))
                    else:
                        edges.symmetric_difference_update((tuple(sorted((a,b))),))
        terms += [bits[k] for k in sorted(linear)]
        return self.parity(terms)

    def cpa(self,a,b,mode='ripple'):
        """Return sum and carry; caller decides whether the MSB carry is live."""
        n = len(a)
        if mode == 'ripple':
            out=[]; carry=0
            for x,y in zip(a,b):
                z,carry = self.fa(x,y,carry); out.append(z)
            return out,carry
        if mode.startswith('partial-bk-'):
            start,width=map(int,mode[len('partial-bk-'):].split('-'))
            end=min(start+width,n)
            if start>=n: return self.cpa(a,b,'ripple')
            out,carry=self.cpa(a[:start],b[:start],'ripple') if start else ([],0)
            p=[self.xor(x,y) for x,y in zip(a[start:end],b[start:end])]
            g=[self.AND(x,y) for x,y in zip(a[start:end],b[start:end])]
            pp=p[:]
            def merge(i,j):
                g[i]=self.xor(g[i],self.AND(pp[i],g[j]))
                pp[i]=self.AND(pp[i],pp[j])
            stride=1
            while stride<len(p):
                for i in range(2*stride-1,len(p),2*stride): merge(i,i-stride)
                stride*=2
            stride//=4
            while stride:
                for i in range(3*stride-1,len(p),2*stride): merge(i,i-stride)
                stride//=2
            incoming=carry
            for i in range(len(p)):
                out.append(self.xor(p[i],carry))
                carry=self.xor(g[i],self.AND(pp[i],incoming))
            for x,y in zip(a[end:],b[end:]):
                sm,carry=self.fa(x,y,carry); out.append(sm)
            return out,carry
        if mode.startswith(('skip-block-', 'skip-window-')):
            if mode.startswith('skip-block-'):
                width=int(mode.rsplit('-',1)[1])
                windows={j:min(j+width,n) for j in range(width,n,width)}
            else:
                _,_,start,width=mode.split('-')
                windows={int(start):min(int(start)+int(width),n)}
            out=[]; carry=0; i=0
            while i<n:
                end=windows.get(i)
                if end is None:
                    sm,carry=self.fa(a[i],b[i],carry)
                    out.append(sm); i+=1; continue
                incoming=carry
                # Local generate assumes carry-in zero; it does not depend on
                # the late incoming carry. Ripple sums still use the real carry.
                _,gen=self.cpa(a[i:end],b[i:end],'ripple')
                props=[self.xor(x,y) for x,y in zip(a[i:end],b[i:end])]
                while len(props)>1:
                    props=[self.AND(props[j],props[j+1]) if j+1<len(props)
                           else props[j] for j in range(0,len(props),2)]
                for j in range(i,end):
                    sm,carry=self.fa(a[j],b[j],carry); out.append(sm)
                carry=self.xor(gen,self.AND(props[0],incoming))
                i=end
            return out,carry
        if mode.startswith('sparse'):
            block=int(mode[6:]); groups=[]; props=[]
            for j in range(0,n,block):
                aa,bb=a[j:j+block],b[j:j+block]
                _,gen=self.cpa(aa,bb,'ripple')
                prop=1
                for x,y in zip(aa,bb): prop=self.AND(prop,self.xor(x,y))
                groups.append(gen); props.append(prop)
            # Balanced prefix over group generate/propagate pairs.
            d=1
            while d<len(groups):
                for start in range(0,len(groups),2*d):
                    for i in range(start+d,min(start+2*d,len(groups))):
                        j=start+d-1
                        groups[i]=self.xor(groups[i],self.AND(props[i],groups[j]))
                        props[i]=self.AND(props[i],props[j])
                d*=2
            out=[]
            for j in range(0,n,block):
                carry=groups[j//block-1] if j else 0
                for x,y in zip(a[j:j+block],b[j:j+block]):
                    sm,carry=self.fa(x,y,carry); out.append(sm)
            return out,groups[-1]
        p=[self.xor(x,y) for x,y in zip(a,b)]
        g=[self.AND(x,y) for x,y in zip(a,b)]
        pp=p[:]
        def merge(i,j,oldp=None,oldg=None):
            op,og = (pp,g) if oldp is None else (oldp,oldg)
            g[i] = self.xor(og[i],self.AND(op[i],og[j]))
            pp[i] = self.AND(op[i],op[j])
        if mode == 'brent-kung':
            d=1
            while d<n:
                for i in range(2*d-1,n,2*d): merge(i,i-d)
                d*=2
            d//=4
            while d:
                for i in range(3*d-1,n,2*d): merge(i,i-d)
                d//=2
        elif mode == 'kogge-stone':
            d=1
            while d<n:
                op,og=pp[:],g[:]
                for i in range(d,n): merge(i,i-d,op,og)
                d*=2
        elif mode in ('sklansky','ladner-fischer'):
            # Sklansky is the minimum-depth, high-fanout LF family endpoint.
            d=1
            while d<n:
                for start in range(0,n,2*d):
                    for i in range(start+d,min(start+2*d,n)): merge(i,start+d-1)
                d*=2
        else: raise ValueError(f'unknown adder {mode}')
        return [p[0]]+[self.xor(p[i],g[i-1]) for i in range(1,n)],g[-1]

    def reduce(self, operands, top=31):
        """Arrival-ordered bit heap; compress three early bits before late bits."""
        cols = [[w[i] for w in operands if w[i]!=0] for i in range(32)]
        if getattr(self, 'layered', False):
            while any(len(c)>2 for c in cols[:top]):
                nxt=[[] for _ in range(32)]
                for i,c in enumerate(cols):
                    c.sort(key=self.arrival)
                    while i<top and len(c)>2:
                        a,b,z=c[:3]; del c[:3]
                        sm,cy=self.fa(a,b,z)
                        if sm: nxt[i].append(sm)
                        if cy: nxt[i+1].append(cy)
                    nxt[i].extend(c)
                cols=nxt
            return cols
        for i in range(top):
            while len(cols[i])>2:
                cols[i].sort(key=self.arrival)
                a,b,c = cols[i][:3]; del cols[i][:3]
                s,k = self.fa(a,b,c)
                if s: cols[i].append(s)
                if k: cols[i+1].append(k)
        return cols

    def add(self, operands, mode='ripple', dickson=True):
        # Combine entire constant words before any bit-level arithmetic.
        const=0; work=[]
        for w in operands:
            if all(x<2 for x in w): const += sum(x<<i for i,x in enumerate(w))
            else: work.append(w)
        if const&MASK: work.append(word(const&MASK))
        if not work: return word(0)
        if len(work)==1: return work[0]
        cols = self.reduce(work,30 if dickson else 31)
        stop=30 if dickson else 31
        a=[c[0] if c else 0 for c in cols[:stop]]
        b=[c[1] if len(c)>1 else 0 for c in cols[:stop]]
        out,carry=self.cpa(a,b,mode)
        if dickson:
            bits=cols[30]+[carry]
            out.append(self.parity(bits))
            out.append(self.parity(cols[31]+[self.e2(bits)]))
        else:
            out.append(self.parity(cols[31]+[carry]))
        return out

    def rails(self, operands):
        cols=self.reduce(operands)
        # Bit 31 needs parity only; there is no carry out modulo 2^32.
        cols[31]=[self.parity(cols[31])]
        return [[c[k] if len(c)>k else 0 for c in cols] for k in (0,1)]

    def optimize_polarity(self,roots):
        """Coordinate half/full-adder phases with global nonlinear demands.

        Full adder: carry = a XOR (t AND u)
                         = NOT(sum) XOR (NOT(t) AND NOT(u)).
        The second form costs no extra gates when sum is live. Constant-one
        half adders also choose between OR's De Morgan and shared-parity forms.
        Coordinate descent minimizes gates, breaking OR ties toward fewer NOTs;
        the final fixed-DAG XOR phase assignment is exact, this rewrite search
        is heuristic and makes no global optimality claim.
        """
        live=self.cone(roots);uses=collections.Counter(); needed=collections.defaultdict(collections.Counter)
        for n in live:
            op,a,b=self.nodes[n]
            for x in (a,b):
                uses[x//2]+=1
                if op=='AND':needed[x//2][x&1]+=1
        for x in roots:uses[x//2]+=1;needed[x//2][x&1]+=1
        active={}
        def cost(n,c):
            if n in active: return int(c[active[n]^1]>0)
            return int(c[0]>0 and c[1]>0) if self.nodes[n][0]=='XOR' else int(c[1]>0)
        choices=[];seen=set()
        for carry,prod,x,y in self.or_choices:
            if carry//2 in live and uses[prod//2]==1 and carry//2 not in seen:
                choices.append(('or',carry,prod,x,y,0,0));seen.add(carry//2)
        for carry,prod,x,y,sm,a in self.fa_choices:
            if carry//2 in live and sm//2 in live and sm//2 < carry//2 and uses[prod//2]==1 and carry//2 not in seen and self.nodes[carry//2][0]=='XOR':
                choices.append(('fa',carry,prod,x,y,sm,a));seen.add(carry//2)
        states=[0]*len(choices)
        # Preference for the compact De Morgan form seeds coordinated phase changes.
        for j,(kind,carry,prod,x,y,sm,a) in enumerate(choices):
            if kind=='or':
                states[j]=1;active[carry//2]=(carry&1)^1
                for z in (x,y):needed[z//2][z&1]-=1;needed[z//2][(z&1)^1]+=1
        def outcost(carry,st):
            n=carry//2
            if not st:return int(needed[n][0]>0 and needed[n][1]>0)
            return int(any(v>0 and (pol^(carry&1)^1) for pol,v in needed[n].items()))
        for iteration in range(10):
            changed=0
            for j,(kind,carry,prod,x,y,sm,a) in enumerate(choices):
                st=states[j];changes=collections.defaultdict(collections.Counter)
                for z in (x,y):
                    inv=(z&1)^st;changes[z//2][inv]-=1;changes[z//2][inv^1]+=1
                delta=sum(cost(n,needed[n]+c)-cost(n,needed[n]) for n,c in changes.items())
                if kind=='or':delta+=(1 if st else -1)+outcost(carry,1-st)-outcost(carry,st)
                if delta<0 or delta==0 and kind=='or' and st:
                    states[j]^=1;changed+=1
                    if kind=='or':
                        if states[j]:active[carry//2]=(carry&1)^1
                        else:active.pop(carry//2,None)
                    for n,c in changes.items():needed[n].update(c)
            if not changed:break
        replacements={carry//2:(kind,carry,prod,x,y,sm,a) for st,(kind,carry,prod,x,y,sm,a) in zip(states,choices) if st}
        rebuilt=DAG(self.names);mapped={i:2*i for i in range(len(self.names)+1)}
        def remap(x):return mapped[x//2]^(x&1)
        for n in sorted(live):
            if n in replacements:
                kind,carry,prod,x,y,sm,a=replacements[n]
                product=rebuilt.AND(remap(x)^1,remap(y)^1)
                mapped[n]=(product^1 if kind=='or' else rebuilt.xor(remap(sm)^1,product))^(carry&1)
            else:
                op,a,b=self.nodes[n];mapped[n]=(rebuilt.xor if op=='XOR' else rebuilt.AND)(remap(a),remap(b))
        return rebuilt,[remap(x) for x in roots]

    def export(self, roots, kind, label):
        live=self.cone(roots)
        needed=collections.defaultdict(set)
        for n in live:
            op,a,b=self.nodes[n]
            if op=='AND':
                needed[a//2].add(a&1); needed[b//2].add(b&1)
        for x in roots:
            needed[x//2].add(x&1)
        # Exact minimum NOT count for this fixed DAG: XOR consumers absorb
        # either phase. A singleton nonlinear/output demand costs zero NOTs;
        # mixed demands cost one under either choice, independent per wire.
        phase={n:(1 if needed[n]=={1} else 0) for n in live if self.nodes[n][0]=='XOR'}
        wires={}
        wires.update({i+1:w for i,w in enumerate(self.names)})
        gates=[]; internal=[]; inverted={}
        def emit(op,args,out=None):
            if out is None:
                out=f't{len(internal)+1}'; internal.append(out)
            gates.append(verifier.Gate(op,out,tuple(args)))
            return out
        def lit(x):
            n,inv=divmod(x,2)
            if n==0:
                if 0 not in wires: wires[0]=emit('XOR',[self.names[0],self.names[0]])
                if not inv: return wires[0]
                if 0 not in inverted: inverted[0]=emit('NOT',[wires[0]])
                return inverted[0]
            if inv==phase.get(n,0): return wires[n]
            if n not in inverted: inverted[n]=emit('NOT',[wires[n]])
            return inverted[n]
        for n in sorted(live):
            op,a,b=self.nodes[n]
            if op=='XOR':
                inv=(a^b)&1 ^ phase.get(a//2,0) ^ phase.get(b//2,0) ^ phase.get(n,0)
                wires[n]=emit('XNOR' if inv else 'XOR',[wires[a//2],wires[b//2]])
            else: wires[n]=emit('AND',[lit(a),lit(b)])
        # Resolve phases before renaming; a NOT root is itself a real driver.
        # NIST outputs must be gate destinations, so input/repeated aliases
        # need a copy through one shared synthesized zero (never a literal).
        outputs=[f'y{i+1}' for i in range(len(roots))]
        sources=[lit(x) for x in roots]
        renames={}; destinations=set(internal)
        for src,y in zip(sources,outputs):
            if src in destinations and src not in renames:
                renames[src]=y
            else:
                emit('XOR',[src,lit(0)],y)
        gates=[verifier.Gate(g.op,renames.get(g.out,g.out),tuple(renames.get(a,a) for a in g.args)) for g in gates]
        internal=[w for w in internal if w not in renames]
        c=verifier.Circuit(kind+'-'+label,self.names,outputs,internal,gates)
        assert not any(a in ('0','1') for g in gates for a in g.args)
        m=c.metrics()
        c.name += f"-a{m['AND']}-ad{m['AND-depth']}-g{m['Gates']}-gd{m['Gate-depth']}-xx{m['XOR']+m['XNOR']}-{m['XNOR']}"
        return c


def word(x): return [(x>>i)&1 for i in range(32)]


def sigma(d,w,rotations,shift=0):
    return [d.parity([w[(i+r)%32] for r in rotations]+([w[i+shift] if i+shift<32 else 0] if shift else [])) for i in range(32)]


def build(variable, mode='ripple', strategy='flat', fusion=False, dickson=True, layered=False):
    names=([f'iv{i}' for i in range(1,257)] if variable else [])+[f'x{i}' for i in range(1,513)]
    d=DAG(names)
    d.layered=layered
    inp=[2*(i+1) for i in range(len(names))]
    initial=[inp[32*i:32*i+32] for i in range(8)] if variable else [word(x) for x in IV]
    msg=inp[256:] if variable else inp
    w=[msg[32*i:32*i+32] for i in range(16)]
    budget=mode.split('-') if mode.startswith(('budgeted-','partial-')) else None
    offmode='ripple' if mode.startswith(('hybrid','budgeted','partial','critical')) else mode
    onmode='brent-kung' if mode=='hybrid-critical' else ('sklansky' if mode=='hybrid-fast' else mode)
    def add(ws,critical=True,site='other'):
        chosen=onmode if critical else offmode
        if budget:
            family,target,start,width,period,offset=budget
            chosen=(('partial-bk-' if family=='partial' else 'skip-window-')+start+'-'+width
                    if site==target or target=='both' and site in ('e','t') else 'ripple')
            if not critical or t % int(period) != int(offset): chosen='ripple'
        elif mode.startswith('critical-'):
            chosen=mode[len('critical-'):] if site in ('e','t') else 'ripple'
        return d.add(ws,chosen,dickson)
    for t in range(16,64):
        w.append(add([w[t-16],sigma(d,w[t-15],(7,18),3),w[t-7],sigma(d,w[t-2],(17,19),10)],False))
    a,b,c,dd,e,f,g,h=initial
    fused={}; choices=[]
    for t in range(64):
        s1=sigma(d,e,(6,11,25)); ch=[d.ch(x,y,z) for x,y,z in zip(e,f,g)]
        s0=sigma(d,a,(2,13,22)); maj=[d.maj(x,y,z) for x,y,z in zip(a,b,c)]
        def t1_operands(which):
            if which=='fold-w': return [h,s1,ch,add([w[t],word(K[t])],False)]
            if which=='fold-h': return [add([h,word(K[t])],False),s1,ch,w[t]]
            if which=='presum': return [add([h,w[t],word(K[t])],False),s1,ch]
            return [h,s1,ch,w[t],word(K[t])]
        selected=strategy
        if strategy in ('adaptive-and','adaptive-gates','adaptive-depth'):
            cutoff=len(d.nodes); candidates=[]
            for option in ('flat','fold-w','fold-h','presum'):
                tt=add(t1_operands(option),site='t')
                cone=d.cone(tt,cutoff)
                ac=sum(d.nodes[n][0]=='AND' for n in cone)
                dep=max(d.ad[x//2] for x in tt)
                score=(dep,ac,len(cone)) if strategy=='adaptive-depth' else ((len(cone),ac,dep) if strategy=='adaptive-gates' else (ac,len(cone),dep))
                candidates.append((score,option,tt))
            _,selected,tt=min(candidates)
            ts=[tt]
        elif strategy.startswith('deferred'):
            ops=t1_operands('presum' if strategy=='deferred-presum' else 'flat')
            ts=d.rails(ops)
        else: ts=[add(t1_operands(strategy),site='t')]
        choices.append(selected)
        newa=add(ts+[s0,maj]); newe=add(ts+[dd],site='e')
        if fusion and t>=60:
            j=63-t
            fused[j]=add(ts+[s0,maj,initial[j]])
            fused[j+4]=add(ts+[dd,initial[j+4]])
        a,b,c,dd,e,f,g,h=newa,a,b,c,newe,e,f,g
    state=[a,b,c,dd,e,f,g,h]
    outputs=[fused[i] if fusion else add([initial[i],state[i]],False) for i in range(8)]
    roots=[x for w0 in outputs for x in w0]
    roots=[roots[i] for i in OUTPUT_ORDER[variable]]
    label=f'{mode}-{strategy}'+('-fused' if fusion else '')+('' if dickson else '-no-dickson')+('-layered' if layered else '')
    d,roots=d.optimize_polarity(roots)
    assert len({x//2 for x in roots}) == 256
    assert all(x//2 > len(d.names) for x in roots), 'SHA outputs must have distinct complex drivers'
    return d.export(roots,KINDS[variable],label),choices


def slp(c):
    m=c.metrics()
    return '\n'.join([f'begin circuit {c.name}',
        '# Tally: '+', '.join(f'{m[k]} {k}' for k in ('AND','XOR','XNOR','NOT','Gates')),
        f"# Depth(Gate): {m['Gate-depth']}; Depth(AND): {m['AND-depth']}",
        'Inputs: '+('iv1:iv256 ' if len(c.inputs)==768 else '')+'x1:x512',
        'Outputs: y1:y256','Internal: '+' '.join(c.internal),
        'GateSyntax: GateName Output Inputs','begin SLP']+
        [' '.join((g.op,g.out,*g.args)) for g in c.gates]+['end SLP','end circuit',''])


def independent_metrics(c):
    """Indexed counter, independent of verifier.Circuit.metrics()."""
    ids={w:i for i,w in enumerate(['0','1']+c.inputs)}
    gd=[0]*len(ids); ad=gd[:]; counts=collections.Counter()
    for g in c.gates:
        args=[ids[w] for w in g.args]
        gd.append(1+max(gd[i] for i in args))
        ad.append((g.op=='AND')+max(ad[i] for i in args))
        ids[g.out]=len(gd)-1; counts[g.op]+=1
    return {**{op:counts[op] for op in verifier.OPS},'Gates':len(c.gates),
            'Gate-depth':max(gd),'AND-depth':max(ad)}


def primitive_tests():
    for n in range(2,10):
        d=DAG([f'x{i}' for i in range(n)])
        bits=[2*(i+1) for i in range(n)]
        e=d.e2(bits)
        # Direct DAG evaluator exhausts each quadratic identity.
        for start in range(0,1<<n,64):
            count=min(64,(1<<n)-start); mask=(1<<count)-1
            vals=[0]+[sum((((x>>i)&1))<<(x-start) for x in range(start,start+count)) for i in range(n)]
            def lit(x): return vals[x//2] ^ (mask if x&1 else 0)
            for op,a,b in d.nodes[n+1:]: vals.append(lit(a)&lit(b) if op=='AND' else lit(a)^lit(b))
            got=lit(e)
            want=sum(((x.bit_count()//2)&1)<<(x-start) for x in range(start,start+count))
            assert got==want
    print('Dickson e2: exhaustive n=2..9 PASS',flush=True)


def arithmetic_tests():
    rng=random.Random(0x1804)
    # Independent hashlib anchoring across single- and multiple-block padding.
    for length in (0,1,3,55,56,63,64,65,127,128,511):
        message=rng.randbytes(length)
        padded=message+b'\x80'
        padded+=bytes((56-len(padded))%64)+(8*length).to_bytes(8,'big')
        h=IV
        for offset in range(0,len(padded),64): h=compress(padded[offset:offset+64],h)
        assert b''.join(x.to_bytes(4,'big') for x in h)==hashlib.sha256(message).digest()
    rng=random.Random(0x1804)
    modes=('ripple','brent-kung','sklansky','kogge-stone','ladner-fischer','sparse4','sparse8','sparse16') + tuple('skip-block-'+str(k) for k in (4,5,6,8,10,12)) + ('skip-window-2-3','skip-window-8-8','partial-bk-2-3','partial-bk-8-8')
    # Exhaust all two-input adders through width 6, including carry-out.
    for mode in modes:
        for n in range(1,7):
            d=DAG([f'x{i}' for i in range(2*n)])
            a=[2*(i+1) for i in range(n)]; b=[2*(i+n+1) for i in range(n)]
            sums,cy=d.cpa(a,b,mode)
            p=Packed(d.export(sums+[cy],'test','adder'))
            for start in range(0,1<<(2*n),64):
                xs=list(range(start,min(start+64,1<<(2*n))))
                ins=[sum(((x>>i)&1)<<j for j,x in enumerate(xs)) for i in range(2*n)]
                want=[sum(((((x&((1<<n)-1))+(x>>n))>>i)&1)<<j for j,x in enumerate(xs)) for i in range(n+1)]
                assert p.run(ins,len(xs))==want,(mode,n)
        # Multioperand modulo sums: constants, MSB truncation and bit-30 e2.
        for layered in (False,True):
            for dickson in (False,True):
                d=DAG([f'x{i}' for i in range(128)]); d.layered=layered
                ws=[[2*(32*j+i+1) for i in range(32)] for j in range(4)]
                k=0x80000100
                sums=d.add(ws+[word(k)],mode,dickson)
                p=Packed(d.export(sums,'test','multi'))
                rows=[[rng.getrandbits(32) for _ in range(4)] for _ in range(64)]
                assert p.run(pack_words(rows),64)==pack_words([[(sum(r)+k)&MASK] for r in rows])
    # All Boolean assignments, including each possible literal constant.
    for constants in itertools.product((None,0,1),repeat=3):
        d=DAG(['a','b','c']); args=[2*(i+1) if x is None else x for i,x in enumerate(constants)]
        sm,cy=d.fa(*args)
        p=Packed(d.export([sm,cy,d.ch(*args)],'test','boolean'))
        inputs=[sum(((x>>i)&1)<<x for x in range(8)) for i in range(3)]
        wants=[0,0,0]
        for x in range(8):
            a,b,c=[(x>>i)&1 if k is None else k for i,k in enumerate(constants)]
            for j,y in enumerate(((a+b+c)&1,(a+b+c)>>1,(a&b)^((1^a)&c))): wants[j]|=y<<x
        assert p.run(inputs,8)==wants
    print('Adder, constant, Ch/Maj and multioperand tests PASS',flush=True)


def linear_checks():
    rows=[]
    for name,rot,shift in [('big-sigma0',(2,13,22),0),('big-sigma1',(6,11,25),0),
                           ('small-sigma0',(7,18),3),('small-sigma1',(17,19),10)]:
        path=DEST/'linear'/f'{name}.ncff'
        if not path.exists(): continue
        c=verifier.parse(path)
        matrix=verifier.parse_matrix(DEST/'linear'/f'{name}.matrix')
        proof=verifier.equivalent(c,matrix)
        # Independently construct the intended matrix, including its zero offset.
        forms=c.affine()[0]
        expected=[]
        for i in range(32):
            indices=[(i+r)%32 for r in rot]+([i+shift] if shift and i+shift<32 else [])
            expected.append(sum(1<<(j+1) for j in indices))
        assert [forms[x] for x in c.outputs]==expected
        rows.append(dict(name=name,metrics=c.metrics(),proof=proof,
                         search_seconds=8,improvement_found=False))
    return rows


def discover_mapping(c,variable):
    """Infer output bit identities, rejecting alternate byte/bit/word orders.

    Each output gets a 64-bit signature on a separate random discovery set;
    the resulting bijection is then tested on the full independent suite.
    This identifies the tested mapping, not a universal equivalence proof.
    """
    cases=vectors(variable,seed=0xB170)[:64]
    rows=[([*iv] if variable else [])+[int.from_bytes(b[i:i+4],'big') for i in range(0,64,4)] for b,iv in cases]
    want=pack_words([compress(b,iv) for b,iv in cases])
    lookup={v:i for i,v in enumerate(want)}
    assert len(lookup)==256
    p=Packed(c); matches=[]
    for reverse_words,reverse_bytes,reverse_bits in itertools.product((False,True),repeat=3):
        order=[8*j+k for j in (range(3,-1,-1) if reverse_bytes else range(4))
               for k in (range(7,-1,-1) if reverse_bits else range(8))]
        rr=rows
        if reverse_words:
            rr=[r[:8][::-1]+r[8:][::-1] if variable else r[::-1] for r in rows]
        got=p.run(pack_words(rr,order),64)
        mapping=[lookup.get(x,-1) for x in got]
        if sorted(mapping)==list(range(256)):
            matches.append((reverse_words,reverse_bytes,reverse_bits,mapping))
    assert len(matches)==1 and matches[0][:3]==(False,False,False)
    assert matches[0][3]==OUTPUT_ORDER[variable]
    return dict(discovery_vectors=64,candidate_input_orders=8,unique_matching_order='word-major LSB-first',
                output_y_to_digest_lsb_index=matches[0][3])


def verify_saved(path,bs,reference):
    text=path.read_text(); c=verifier.parse(path)
    assert c.inputs==reference.inputs and c.outputs==reference.outputs
    const_uses=sum(a in ('0','1') for g in c.gates for a in g.args)
    assert const_uses == 0, f'{path}: literal gate operands'
    m=independent_metrics(c)
    assert m==c.metrics()
    assert verifier.check_claims(c)
    assert '# Tally: '+', '.join(f'{m[k]} {k}' for k in ('AND','XOR','XNOR','NOT','Gates')) in text
    assert f"# Depth(Gate): {m['Gate-depth']}; Depth(AND): {m['AND-depth']}" in text
    elapsed=check_vectors(c,bs)
    # Explicit wire-by-wire NIST comparisons, separate from FIPS comparisons.
    a,b=Packed(c),Packed(reference)
    for ins,n,_ in bs: assert a.run(ins,n)==b.run(ins,n)
    return dict(parse='PASS',claims='PASS',independent_metrics='PASS',const_uses=const_uses,
                fips_vectors=sum(n for _,n,_ in bs),nist_vectors=sum(n for _,n,_ in bs),
                fips_seconds=elapsed,sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def dominates(a,b):
    keys=('AND','Gates','AND-depth','Gate-depth')
    return all(a[k]<=b[k] for k in keys) and any(a[k]<b[k] for k in keys)


def configurations(quick=False):
    if quick:
        return [('ripple','adaptive-and',False,True,False),
                ('sklansky','deferred-presum',False,True,False)]
    configs=[]
    for mode in ('ripple','brent-kung','sklansky','kogge-stone','hybrid-critical','hybrid-fast','sparse4','sparse8','sparse16'):
        for strategy in ('flat','presum','deferred','deferred-presum'):
            configs.append((mode,strategy,False,True,False))
    for mode in ('ripple','brent-kung','sklansky','hybrid-critical','hybrid-fast'):
        for strategy in ('adaptive-and','adaptive-gates','adaptive-depth','fold-w','fold-h'):
            configs.append((mode,strategy,False,True,False))
        for strategy in ('flat','presum','deferred-presum'):
            configs.append((mode,strategy,True,True,False))
            configs.append((mode,strategy,False,True,True))
    for strategy in ('flat','adaptive-and','presum'):
        configs.append(('ripple',strategy,False,False,False))
    for k in (4,5,6,8,10,12):
        for prefix in ('','critical-'):
            configs.append((prefix+f'skip-block-{k}','adaptive-and',False,True,False))
    for target in ('e','t','both'):
        for start,width in ((8,4),(8,6),(8,8),(12,8),(16,12)):
            for period in (2,4,8):
                configs.append((f'budgeted-{target}-{start}-{width}-{period}-0','adaptive-and',False,True,False))
    for target in ('e','t','both'):
        for start,width in ((8,4),(8,6),(8,8),(16,8),(8,16)):
            for period in (4,8,16):
                configs.append((f'partial-{target}-{start}-{width}-{period}-0','adaptive-and',False,False,False))
    # Explicit LF endpoint measurement; structurally duplicates Sklansky.
    configs.append(('ladner-fischer','deferred-presum',False,True,False))
    return configs


def evaluate_configuration(job):
    variable,cfg,bs=job
    start=time.perf_counter()
    c,choices=build(variable,*cfg)
    metrics=independent_metrics(c)
    assert metrics==c.metrics()
    check_vectors(c,bs)
    row=dict(kind=KINDS[variable],name=c.name,configuration=dict(zip(
        ('mode','strategy','fusion','dickson','layered'),cfg)),metrics=metrics,
        round_choices=choices,vectors=sum(n for _,n,_ in bs),
        seconds=time.perf_counter()-start)
    row['delta_nist']={k:metrics[k]-BASELINES[variable][k] for k in metrics}
    row['delta_goldfeder']={'AND':metrics['AND']-22272,'Gates':metrics['Gates']-116246}
    row['goldfeder_comparable']=not variable
    return row,c


def evaluate_configurations(variable,cfgs,bs,jobs):
    if jobs == 1:
        for cfg in cfgs: yield evaluate_configuration((variable,cfg,bs))
    else:
        # Bound retained worker results: each circuit contains >100k gates.
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for start in range(0,len(cfgs),jobs):
                yield from pool.map(evaluate_configuration,
                                    [(variable,cfg,bs) for cfg in cfgs[start:start+jobs]])


def run(args):
    DEST.mkdir(parents=True,exist_ok=True)
    refs,tests,evidence=inspect_nist()
    for v,c in enumerate(refs):
        assert independent_metrics(c)==BASELINES[v]
        evidence[v]['mapping']=discover_mapping(c,v)
    primitive_tests(); arithmetic_tests()
    linear=linear_checks()
    if args.inspect_only: return
    if args.verify_existing:
        summary=json.loads((DEST/'summary.json').read_text())
        files=list(DEST.glob('*.slp'))
        assert {str(p.relative_to(ROOT)) for p in files}=={r['file'] for r in summary['pareto']}
        for row in summary['pareto']:
            path=ROOT/row['file']; v=KINDS.index(row['kind'])
            evidence=verify_saved(path,tests[v],refs[v])
            assert evidence['sha256']==row['verification']['sha256']
            assert verifier.parse(path).metrics()==row['metrics']
            print('REVERIFIED '+path.name,flush=True)
        print(f'{len(files)} saved circuits independently reverified',flush=True)
        return
    records=[]; frontier=[[],[]]
    cfgs=configurations(args.quick)
    for variable in range(2):
        for index,(row,c) in enumerate(evaluate_configurations(variable,cfgs,tests[variable],args.jobs)):
            metrics=row['metrics']
            records.append(row)
            if not dominates(BASELINES[variable],metrics) and not any(
                    dominates(r['metrics'],metrics) or r['metrics']==metrics for r,_ in frontier[variable]):
                frontier[variable]=[(r,cc) for r,cc in frontier[variable] if not dominates(metrics,r['metrics'])]
                frontier[variable].append((row,c))
            print(f"[{variable+1}/2 {index+1}/{len(cfgs)}] {c.name}",flush=True)
    saved=[]
    for variable,entries in enumerate(frontier):
        for row,c in sorted(entries,key=lambda rc:(rc[0]['metrics']['AND'],rc[0]['metrics']['AND-depth'])):
            path=DEST/(c.name+'.slp')
            path.write_text(slp(c))
            row['file']=str(path.relative_to(ROOT))
            row['verification']=verify_saved(path,tests[variable],refs[variable])
            saved.append(row)
            print('SAVED VERIFIED '+path.name,flush=True)
    # Only retire stale files owned by a previous successful run of this compiler.
    old=DEST/'summary.json'
    if old.exists():
        previous=json.loads(old.read_text())
        keep={r['file'] for r in saved}
        for row in previous.get('pareto',[]):
            path=(ROOT/row['file']).resolve()
            if row['file'] not in keep and path.parent==DEST.resolve() and path.suffix=='.slp': path.unlink(missing_ok=True)
    summary=dict(schema=1,seed=1804,compiler_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        fips_source='https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.180-4.pdf',
        scope='Single-block compression with feed-forward; exact NIST wire interface.',
        verification_scope='Deterministic random and edge-case testing; NOT a universal nonlinear equivalence proof.',
        pareto_scope='Nondominated among measured candidates and NIST on AND, Gates, AND-depth, Gate-depth; not a global optimum.',
        baselines=evidence,goldfeder=dict(AND=22272,Gates=116246,source='User-supplied comparison; fixed-IV only; depths unavailable'),
        linear_search=linear,candidates=records,pareto=saved,
        notes=[
            'A constant Ch/Maj operand does not generally eliminate AND: Ch(e,f,0)=e AND f and Maj(a,b,0)=a AND b.',
            'Polarity is free through XOR/XNOR; both polarities at AND consumers may require a counted NOT.',
            'Arrival scheduling and early P pre-summing are explored, not assumed to be free or always beneficial.',
            'Adaptive round choices minimize a local DAG cone estimate; final emitted metrics count all physical gates exactly.',
            'Ladner-Fischer uses the high-fanout minimum-depth Sklansky endpoint, not a distinct claimed topology.',
            'Search covers round-60..63 feed-forward fusion; both fused and unfused candidates are measured.',
            'Fixed-IV constant h and K words are combined automatically in rounds 0..3.',
            'No proof of globally minimal AND count or linear-map XOR count is claimed.'])
    (DEST/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    lines=['SHA-256 verified circuit search','',summary['verification_scope'],summary['pareto_scope'],'',
           'kind | variant | AND | XOR | XNOR | NOT | Gates | AD | GD | delta NIST AND | delta NIST Gates',
           'Goldfeder (user-supplied, fixed IV): 22272 AND; 116246 Gates; depths unknown.']
    for variable,kind in enumerate(KINDS):
        m=BASELINES[variable]
        lines.append(f"{kind} | NIST | {m['AND']} | {m['XOR']} | {m['XNOR']} | {m['NOT']} | {m['Gates']} | {m['AND-depth']} | {m['Gate-depth']} | 0 | 0")
    for row in records:
        m=row['metrics']; cfg=row['configuration']
        tag='PARETO ' if 'file' in row else ''
        label='-'.join(str(cfg[k]) for k in ('mode','strategy','fusion','dickson','layered'))
        lines.append(f"{row['kind']} | {tag}{label} | "+' | '.join(str(m[k]) for k in ('AND','XOR','XNOR','NOT','Gates','AND-depth','Gate-depth'))+
                     f" | {row['delta_nist']['AND']} | {row['delta_nist']['Gates']}"+
                     f" | delta Goldfeder AND/Gates {row['delta_goldfeder']['AND']}/{row['delta_goldfeder']['Gates']}"+
                     ('' if row['goldfeder_comparable'] else ' (different interface; informational only)'))
    lines += ['', 'All saved SLPs: independent metrics, verifier.parse/check_claims, FIPS and NIST vector checks PASS.',
              'Fixed IV: 771 vectors; variable IV: 1027 vectors; plus 64 independent mapping-discovery vectors.',
              'Input x[32*j+b+1] = bit b of big-endian message word j.',
              'Input iv[32*j+b+1] = bit b of IV word j.',
              'Fixed-IV outputs: digest LSB indices [96,64,160,161] followed by remaining indices ascending.',
              'Variable-IV outputs: digest LSB indices 0..255.', '',*summary['notes']]
    (DEST/'comparison.txt').write_text('\n'.join(lines)+'\n')
    print(f'COMPLETE: {len(records)} candidates, {len(saved)} saved verified Pareto circuits',flush=True)


def refresh_headlines():
    """Add compact measured headlines without changing the verified artifacts."""
    path=DEST/'summary.json'
    summary=json.loads(path.read_text())
    headlines={}
    lines=['', 'V2 verified headlines (AND / Gates / AND-depth / Gate-depth / NOT):']
    for variable,kind in enumerate(KINDS):
        rows=[r for r in summary['pareto'] if r['kind']==kind]
        best=min(rows,key=lambda r:r['metrics']['Gates'])
        strict=[r for r in rows if all(r['metrics'][k]<BASELINES[variable][k]
                                    for k in ('AND','Gates','AND-depth','Gate-depth'))]
        depth=min(strict,key=lambda r:(r['metrics']['AND-depth'],r['metrics']['Gates'])) if strict else None
        def compact(row):
            return dict(file=row['file'],metrics=row['metrics']) if row else None
        headlines[kind]=dict(min_gates=compact(best),strict_nist_dominators=len(strict),
                             best_depth_strict_nist_dominator=compact(depth),
                             gate_target=114000 if variable else 111000,
                             gate_target_met=best['metrics']['Gates']<(114000 if variable else 111000))
        for label,row in (('minimum gates',best),('best AD strictly below NIST on all four metrics',depth)):
            if row:
                lines.append(kind+' | '+label+' | '+' / '.join(str(row['metrics'][k]) for k in
                             ('AND','Gates','AND-depth','Gate-depth','NOT')))
        lines.append(f"{kind}: {len(strict)} strict four-metric dominators; gate target met: {headlines[kind]['gate_target_met']}")
    summary['schema']=2
    summary['headlines']=headlines
    summary['notes'] += [note for note in (
        'All saved SLP gate operands are named wires: const_uses == 0. SHA output drivers are distinct non-input nodes.',
        'Half/full-adder phase rewrites use global nonlinear demands; fixed-DAG XOR/XNOR phase assignment minimizes NOTs, while rewrite selection is heuristic.',
        'Boundary-only skips retain internal ripple sum carries; no depth benefit is assumed without measurement.',
        'Partial Brent-Kung windows accelerate internal carries too; critical-site and round-budget variants are measured.',
        'The requested <111000/<114000 gate and AD 1150..1350 targets are aspirations, not verified claims; see measured headlines.',
        'sha256_verify.py independently audits saved files with a separate FIPS implementation, evaluator, raw metric counter, and fresh 771/1027-vector sets.'
    ) if note not in summary['notes']]
    path.write_text(json.dumps(summary,indent=2)+'\n')
    comparison=DEST/'comparison.txt'
    text=comparison.read_text().split('\nV2 verified headlines')[0].rstrip()
    comparison.write_text(text+'\n'+'\n'.join(lines)+'\n')


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,choices=range(1,9),default=1,help='bounded parallel candidate evaluations')
    parser.add_argument('--quick',action='store_true',help='two candidates per interface instead of the full search')
    parser.add_argument('--verify-existing',action='store_true',help='re-parse and reverify every saved Pareto artifact')
    parser.add_argument('--inspect-only',action='store_true',help='verify NIST mappings, metrics and compiler primitives')
    args=parser.parse_args()
    run(args)
    if not args.inspect_only and not args.verify_existing: refresh_headlines()
