#!/usr/bin/env python3
"""Reproducible constant-free permutation circuits and bounded exact SAT synthesis.

No heuristic upper bound is labelled optimal. SAT certificates are independently
checked against the CNF and all truth-table rows; UNSAT requires a DRAT checker.
Bit interface: lane-major, bit 0 first; Keccak lane index x+5*y.
Run: python3 ascon_keccak_opt.py all
     python3 ascon_keccak_opt.py sat --core chi --gates 14 --seconds 300
     python3 ascon_keccak_opt.py sat --core chi --gates 14 --input-mask free --output-mask free
"""
from __future__ import annotations
import argparse
import collections
import hashlib
import heapq
import itertools
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import time
import verifier
from sat_window_opt import CNF, neg

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'reports/track-a/ascon-keccak'
MASK = (1 << 64) - 1
ROT = ((19, 28), (61, 39), (1, 6), (10, 17), (7, 41))
SBOX = tuple(int(x, 16) for x in '4 b 1f 14 1a 15 9 2 1b 5 8 12 1d 3 6 1c 1e 13 7 e 0 d 11 18 10 c 1 19 16 a f 17'.split())
RC = (0x0000000000000001,0x0000000000008082,0x800000000000808A,0x8000000080008000,
      0x000000000000808B,0x0000000080000001,0x8000000080008081,0x8000000000008009,
      0x000000000000008A,0x0000000000000088,0x0000000080008009,0x000000008000000A,
      0x000000008000808B,0x800000000000008B,0x8000000000008089,0x8000000000008003,
      0x8000000000008002,0x8000000000000080,0x000000000000800A,0x800000008000000A,
      0x8000000080008081,0x8000000000008080,0x0000000080000001,0x8000000080008008)
RHO = ((0,36,3,41,18),(1,44,10,45,2),(62,6,43,15,61),(28,55,25,21,56),(27,20,39,8,14))
SOURCES = {'ascon': 'https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.800-232.pdf',
           'ascon_kat': 'https://raw.githubusercontent.com/ascon/ascon-c/main/crypto_hash/asconhash256/LWC_HASH_KAT_128_256.txt',
           'keccak': 'https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.202.pdf'}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2) + '\n')
    tmp.replace(path)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def ror(x, n):
    return ((x >> n) | (x << (64-n))) & MASK

def ascon_ref(state):
    """Independent table-based SP 800-232 reference (not builder equations)."""
    s = list(state)
    for r in range(12):
        s[2] ^= ((15-r) << 4) | r
        t = [0]*5
        for z in range(64):
            v = SBOX[sum(((s[i] >> z) & 1) << (4-i) for i in range(5))]
            for i in range(5):
                t[i] |= ((v >> (4-i)) & 1) << z
        s = [x ^ ror(x,a) ^ ror(x,b) for x,(a,b) in zip(t,ROT)]
    return s

def ascon_hash(msg):
    s = ascon_ref([0x0000080100cc0002,0,0,0,0])
    padded = msg + b'\x01' + bytes((-len(msg)-1) % 8)
    for j in range(0,len(padded),8):
        s[0] ^= int.from_bytes(padded[j:j+8], 'little')
        s = ascon_ref(s)
    out = b''
    for j in range(4):
        out += s[0].to_bytes(8,'little')
        if j != 3:
            s = ascon_ref(s)
    return out

def keccak_ref(state):
    """FIPS 202 word reference; rho offsets derived by the traversal algorithm."""
    a = list(state)
    for rc in RC:
        c = [a[x]^a[x+5]^a[x+10]^a[x+15]^a[x+20] for x in range(5)]
        d = [c[(x-1)%5] ^ ror(c[(x+1)%5],63) for x in range(5)]
        a = [v ^ d[i%5] for i,v in enumerate(a)]
        b = [0]*25
        b[0] = a[0]
        x,y = 1,0
        for t in range(24):
            n = ((t+1)*(t+2)//2) % 64
            b[y+5*((2*x+3*y)%5)] = ror(a[x+5*y],(64-n)%64)
            x,y = y,(2*x+3*y)%5
        a = [b[x+5*y] ^ ((~b[(x+1)%5+5*y]) & b[(x+2)%5+5*y]) for y in range(5) for x in range(5)]
        a[0] ^= rc
    return a

def sha3_states(msg):
    p = bytearray(msg)
    p.append(6)
    p.extend(bytes((-len(p))%136))
    p[-1] |= 128
    a, states = [0]*25, []
    for i in range(0,len(p),136):
        for j in range(17):
            a[j] ^= int.from_bytes(p[i+8*j:i+8*j+8], 'little')
        states.append(a[:])
        a = keccak_ref(a)
    return b''.join(x.to_bytes(8,'little') for x in a)[:32], states

class Builder:
    """Signed wires; XOR/XNOR absorb polarity without constants.

    In no-NOT mode, (~a)&b becomes (a&b)^b. This is an upper-bound
    construction, not a claim that global polarity optimization was solved.
    """
    def __init__(self, n, optimized=False, balanced=True):
        self.inputs = [f'x{i}' for i in range(n)]
        self.gates = []
        self.depth = dict.fromkeys(self.inputs,0)
        self.cache = {}
        self.optimized, self.balanced = optimized, balanced
    def gate(self, op, *args):
        if len(args)==2:
            args = tuple(sorted(args))
        key = (op,args)
        if self.optimized and key in self.cache:
            return self.cache[key]
        w = f't{len(self.gates)}'
        self.gates.append(verifier.Gate(op,w,args))
        self.depth[w] = 1+max(self.depth[a] for a in args)
        self.cache[key] = w
        return w
    def inv(self,a):
        if self.optimized:
            return a[0], a[1]^1
        return self.gate('NOT',self.materialize(a)),0
    def materialize(self,a):
        if not a[1]:
            return a[0]
        # Copy a complemented XOR producer; liveness pruning removes its
        # old polarity if no other consumer needs it.
        if self.optimized and a[0].startswith('t'):
            g=self.gates[int(a[0][1:])]
            if g.op in ('XOR','XNOR'):
                return self.gate('XNOR' if g.op=='XOR' else 'XOR',*g.args)
        return self.gate('NOT',a[0])
    def xor(self,a,b):
        return self.gate('XNOR' if a[1]^b[1] else 'XOR',a[0],b[0]),0
    def land(self,a,b):
        if not self.optimized:
            return self.gate('AND',self.materialize(a),self.materialize(b)),0
        w = (self.gate('AND',a[0],b[0]),0)
        if a[1]:
            w = self.xor(w,(b[0],0))
        if b[1]:
            w = self.xor(w,(a[0],0))
        return w[0],w[1]^(a[1]&b[1])
    def parity(self,terms):
        if not self.balanced:
            w = terms[0]
            for a in terms[1:]: w = self.xor(w,a)
            return w
        q = [(self.depth[w],i,(w,p)) for i,(w,p) in enumerate(terms)]
        heapq.heapify(q)
        serial = len(q)
        while len(q)>1:
            a,b = heapq.heappop(q)[2],heapq.heappop(q)[2]
            w = self.xor(a,b)
            heapq.heappush(q,(self.depth[w[0]],serial,w)); serial += 1
        return q[0][2]
    def finish(self,outputs,name):
        outputs=list(outputs)
        if self.optimized:
            # A complemented affine output can change polarity in place if
            # its other consumers are affine too; compensate those consumers.
            for j,(w,p) in enumerate(outputs):
                if not p or not w.startswith('t') or sum(a==w for a,_ in outputs)!=1: continue
                idx=int(w[1:]); g=self.gates[idx]
                consumers=[i for i,h in enumerate(self.gates) if w in h.args]
                if g.op not in ('XOR','XNOR') or any(self.gates[i].op not in ('XOR','XNOR') for i in consumers): continue
                for i in [idx]+[i for i in consumers if self.gates[i].args.count(w)%2]:
                    h=self.gates[i]
                    self.gates[i]=verifier.Gate('XNOR' if h.op=='XOR' else 'XOR',h.out,h.args)
                outputs[j]=(w,0)
            self.cache={(g.op,g.args):g.out for g in self.gates}
        wires = [self.materialize(w) for w in outputs]
        require(len(set(wires))==len(wires),'duplicate outputs require explicit interface copies')
        require(not set(wires)&set(self.inputs),'input aliases require explicit interface copies')
        ren = {w:f'y{i}' for i,w in enumerate(wires)}
        live = set(wires)
        gates = []
        for g in reversed(self.gates):
            if g.out in live:
                gates.append(g); live.update(g.args)
        gates = [verifier.Gate(g.op,ren.get(g.out,g.out),tuple(ren.get(a,a) for a in g.args)) for g in reversed(gates)]
        outputs = [ren[w] for w in wires]
        internal = [g.out for g in gates if g.out not in outputs]
        c = verifier.Circuit(name,self.inputs,outputs,internal,gates)
        m = c.metrics()
        c.name += f"-a{m['AND']}-ad{m['AND-depth']}-g{m['Gates']}-gd{m['Gate-depth']}-xx{m['XOR']+m['XNOR']}-{m['XNOR']}"
        return c

def save(c,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    text = '\n'.join(['%NCFF-0.1-2026 (NIST Circuit File Format)',f'begin circuit {c.name}',
         'Inputs: '+' '.join(c.inputs),'Outputs: '+' '.join(c.outputs),'Internal: '+' '.join(c.internal),
         'GateSyntax: GateName Output Inputs','begin SLP']+
         [' '.join((g.op,g.out)+g.args) for g in c.gates]+['end SLP','end circuit',''])
    path.write_text(text)
    c = verifier.parse(path)
    require(verifier.check_claims(c),'metric claims missing')
    require(not any(a in ('0','1') for g in c.gates for a in g.args),'constant use')
    return c

def ain(b,x):
    x = x[:]
    x[0]=b.xor(x[0],x[4]); x[4]=b.xor(x[4],x[3]); x[2]=b.xor(x[2],x[1])
    return x

def aout(b,x):
    x = x[:]
    x[1]=b.xor(x[1],x[0]); x[0]=b.xor(x[0],x[4]); x[3]=b.xor(x[3],x[2])
    x[2]=b.inv(x[2])
    return x

def chi(b,x):
    if b.optimized:
        out=[]
        for i in range(5):
            a,c=x[(i+1)%5],x[(i+2)%5]
            product=(b.gate('AND',a[0],c[0]),0)
            terms=[x[i],product]
            if not a[1]: terms.append((c[0],0))
            if c[1]: terms.append((a[0],0))
            y=b.parity(terms)
            out.append((y[0],y[1]^((1^a[1])&c[1])))
        return out
    return [b.xor(x[i],b.land(b.inv(x[(i+1)%5]),x[(i+2)%5])) for i in range(5)]

def chi_sat13(b,x):
    """Kissat witness: input mask 31, output mask 20, 13 gates, AD=1.

    The theta output XORs supply the inverted physical inputs by XNOR.
    Output polarity is propagated into the next affine layer for free.
    This beats 15 gates, but no 12-gate UNSAT proof has been established.
    """
    x=[b.materialize((w,p^1)) for w,p in x]
    gate=b.gate
    t0=gate('AND',x[1],x[2]); t1=gate('XOR',x[2],x[3])
    t2=gate('XOR',x[0],x[4]); t3=gate('XNOR',t0,x[1])
    t4=gate('AND',x[3],x[4]); y0=gate('XOR',t3,x[0])
    t6=gate('AND',x[0],x[1]); y2=gate('XOR',t1,t4); y4=gate('XOR',t2,t6)
    t9=gate('AND',t1,x[2]); t10=gate('AND',t2,x[4])
    y3=gate('XNOR',t10,x[3]); y1=gate('XNOR',t9,x[1])
    return [(w,(20>>i)&1) for i,w in enumerate((y0,y1,y2,y3,y4))]

def asbox_17(b,x):
    """17-gate Ascon witness: input mask 10, output mask 4, AD=1, GD=4.

    Cyclic shift r=4 of chi_sat13 composed with A_in/A_out collapses
    t1,t2 to x2,x4; t3p=v0^v1 reassociates the output to depth four.
    Preceding p_L XORs supply the physical input polarities for free.
    This is a verified upper bound, not a gate-count optimality claim.
    """
    p0,p1,p2,p3,p4=[b.materialize((w,p^((10>>i)&1))) for i,(w,p) in enumerate(x)]
    gate=b.gate
    v0=gate('XOR',p4,p3)
    v1=gate('XNOR',p0,p4)
    v3=gate('XOR',p2,p1)
    t0=gate('AND',v1,p1)
    t3p=gate('XOR',v0,v1)
    t4=gate('AND',v3,p3)
    z4=gate('XNOR',t0,t3p)
    t6=gate('AND',v0,v1)
    w2=gate('XOR',p2,t4)
    w4=gate('XOR',p4,t6)
    t9=gate('AND',p2,p1)
    t10=gate('AND',p4,p3)
    z2=gate('XNOR',t10,v3)
    w1=gate('XNOR',t9,v1)
    z1=gate('XNOR',w2,w1)
    z0=gate('XOR',w1,z4)
    z3=gate('XNOR',w4,z2)
    return [(w,(4>>i)&1) for i,w in enumerate((z0,z1,z2,z3,z4))]

def asbox(b,x,variant='ascon'):
    if b.optimized and variant=='ascon':
        # 19-gate heuristic witness found by circuit-opt --mode full.
        # Exhaustively checked against Table 6; NO optimality claim.
        x0,x1,x2,x3,x4=x
        w5=b.xor(x1,x2)
        w6=b.land(w5,x1); w7=b.land(w5,x3)
        w8=b.xor(x3,x4); w9=b.land(w8,x3)
        w10=b.xor(x4,x0); w11=b.land(w10,w8); w12=b.land(w10,x1)
        w13=b.xor(w10,x2); w14=b.xor(w8,w12); w15=b.xor(w6,w13)
        w16=b.xor(x0,w11); w17=b.xor(x3,w7)
        y0=b.xor(w14,w15); w19=b.xor(w9,w5)
        y1=b.xor(w15,w17); y4=b.xor(x1,w14); y3=b.xor(w19,w16)
        y2=b.xor(b.inv(w19),w8)
        return [y0,y1,y2,y3,y4]
    if variant!='ascon-no-in': x=ain(b,x)
    x=chi(b,x)
    return aout(b,x) if variant!='ascon-no-out' else x

def linear_ascon(b,s):
    return [[b.parity([s[i][z],s[i][(z+a)%64],s[i][(z+c)%64]]) for z in range(64)] for i,(a,c) in enumerate(ROT)]

def theta(b,s,depth_optimized=False):
    if depth_optimized:
        # Split each column as four bits plus the fifth. Each output is
        # C[left] XOR (P4[right, z-1] XOR (A[x,y,z] XOR A[right,4,z-1])).
        # 11 essential input bits imply depth>=ceil(log2(11))=4; this
        # construction attains 4, at a higher XOR count (6080).
        p=[[b.parity([s[x+5*y][z] for y in range(4)]) for z in range(64)] for x in range(5)]
        c=[[b.xor(p[x][z],s[x+20][z]) for z in range(64)] for x in range(5)]
        return [[b.xor(c[(i%5-1)%5][z],b.xor(p[(i%5+1)%5][(z-1)%64],
                    b.xor(s[i][z],s[(i%5+1)%5+20][(z-1)%64]))) for z in range(64)] for i in range(25)]
    c = [[b.parity([s[x+5*y][z] for y in range(5)]) for z in range(64)] for x in range(5)]
    d = [[b.xor(c[(x-1)%5][z],c[(x+1)%5][(z-1)%64]) for z in range(64)] for x in range(5)]
    return [[b.xor(s[i][z],d[i%5][z]) for z in range(64)] for i in range(25)]

def build_permutation(kind,mode):
    b = Builder(320 if kind=='ascon' else 1600,mode!='baseline',True)
    s = [[(w,0) for w in b.inputs[j:j+64]] for j in range(0,len(b.inputs),64)]
    if kind=='ascon':
        for r in range(12):
            rc=((15-r)<<4)|r
            for z in range(8):
                if rc>>z&1: s[2][z]=b.inv(s[2][z])
            fn=asbox_17 if b.optimized and r>0 else asbox
            cols=[fn(b,[s[i][z] for i in range(5)]) for z in range(64)]
            s=linear_ascon(b,[[cols[z][i] for z in range(64)] for i in range(5)])
    else:
        for rc in RC:
            s=theta(b,s,mode=='min-depth')
            t=[[None]*64 for _ in range(25)]
            for x in range(5):
                for y in range(5):
                    t[y+5*((2*x+3*y)%5)]=[s[x+5*y][(z-RHO[x][y])%64] for z in range(64)]
            s=[[None]*64 for _ in range(25)]
            for y in range(5):
                for z in range(64):
                    fn=chi_sat13 if mode=='min-gates' else chi
                    col=fn(b,[t[x+5*y][z] for x in range(5)])
                    for x in range(5): s[x+5*y][z]=col[x]
            for z in range(64):
                if rc>>z&1:
                    if b.optimized:
                        # chi output is an XOR with one consumer: toggle its
                        # operation rather than create a complement wire.
                        w,p=s[0][z]
                        idx=int(w[1:]); g=b.gates[idx]
                        require(g.op in ('XOR','XNOR'),'iota producer is not affine')
                        b.gates[idx]=verifier.Gate('XNOR' if g.op=='XOR' else 'XOR',w,g.args)
                        # Mutation invalidates CSE mapping for this producer.
                        b.cache.pop((g.op,g.args),None)
                        s[0][z]=(w,p)
                    else: s[0][z]=b.inv(s[0][z])
    return b.finish([w for lane in s for w in lane],kind+'-'+mode)

def verify_full(path,states,ref):
    c=verifier.parse(path)
    require(verifier.check_claims(c),'metric name claims')
    require(not any(a in ('0','1') for g in c.gates for a in g.args),'constant operand')
    expected=[ref(s) for s in states]
    for start in range(0,len(states),64):
        batch=states[start:start+64]; mask=(1<<len(batch))-1
        packed=[sum(((s[j//64]>>(j%64))&1)<<i for i,s in enumerate(batch)) for j in range(len(c.inputs))]
        vals=c.evaluate(packed,mask)
        for j,w in enumerate(c.outputs):
            want=sum(((s[j//64]>>(j%64))&1)<<i for i,s in enumerate(expected[start:start+64]))
            require(vals[w]==want,f'{path}: mismatch batch {start}, bit {j}')
    return dict(status='PASS',states=len(states),random_states=256,bit_parallel_batch=64,
                metrics=c.metrics(),const_uses=0,sha256=sha(path),name_metrics_checked=True,
                scope='sampled full-permutation equivalence, not exhaustive 2^n equivalence')

def core_table(core):
    table=[]
    for r in range(32):
        x=[(r>>i)&1 for i in range(5)]
        if core=='ascon':
            v=SBOX[sum(x[i]<<(4-i) for i in range(5))]
            y=[(v>>(4-i))&1 for i in range(5)]
        else:
            if core=='ascon-no-out':
                x[0]^=x[4]; x[4]^=x[3]; x[2]^=x[1]
            y=[x[i]^((1^x[(i+1)%5])&x[(i+2)%5]) for i in range(5)]
            if core=='ascon-no-in':
                y[1]^=y[0]; y[0]^=y[4]; y[3]^=y[2]; y[2]^=1
        table.append(y)
    return table

def nonlinear_rank(table):
    """ANF rank modulo affine functions lower-bounds the number of ANDs.

    Every AND adds at most one generator to the span of non-affine wire
    functions; XOR/XNOR/NOT add none. This bound permits arbitrary AND depth.
    """
    basis={}
    for col in range(5):
        anf=[row[col] for row in table]
        for bit in range(5):
            for m in range(32):
                if m>>bit&1: anf[m]^=anf[m^(1<<bit)]
        v=sum(a<<m for m,a in enumerate(anf) if m.bit_count()>=2)
        while v:
            pivot=v.bit_length()-1
            if pivot not in basis: basis[pivot]=v; break
            v^=basis[pivot]
    return len(basis)

def verify_core(c,table,input_mask=0,output_mask=0):
    inp=[sum((((r>>i)&1)^((input_mask>>i)&1))<<r for r in range(32)) for i in range(5)]
    v=c.evaluate(inp,(1<<32)-1)
    for i,w in enumerate(c.outputs):
        want=sum((table[r][i]^((output_mask>>i)&1))<<r for r in range(32))
        require(v[w]==want,'core truth table mismatch')
    return '32/32'

# Exact finite-domain encoding. Equal operands ARE allowed: generated constants
# are in the declared basis even though literal constant operands are forbidden.
# Dead gates ARE allowed, so k is an at-most bound (padding by XOR gates).
def encode(table,k,ops,ands=5,ad=None,depth=None,input_mask=0,output_mask=0):
    f=CNF()
    def eq(a,b,*guard):
        f.add(*guard,neg(a),b); f.add(*guard,a,neg(b))
    def truth(op,a,b,z,*guard):
        for x,y in itertools.product((0,1),repeat=2):
            v=x&y if op=='AND' else 1^x if op=='NOT' else x^y^(op=='XNOR')
            f.add(*guard,neg(a) if x else a,neg(b) if y else b,z if v else neg(z))
    pins=[f.var() if input_mask=='free' else bool(input_mask>>i&1) for i in range(5)]
    pouts=[f.var() if output_mask=='free' else bool(output_mask>>i&1) for i in range(5)]
    values=[[neg(pins[i]) if r>>i&1 else pins[i] for r in range(32)] for i in range(5)]
    kinds=[]; left=[]; right=[]; levels=[]; ads=[]
    for g in range(k):
        n=5+g
        ts=[f.var() for _ in ops]; f.one(ts); kinds.append(ts)
        ls=[f.var() for _ in range(n)]; rs=[f.var() for _ in range(n)]
        f.one(ls); f.one(rs); left.append(ls); right.append(rs)
        # Symmetry for commutative gates; NOT uses lhs and fixes rhs=lhs.
        for a in range(n):
            for b in range(a): f.add(-ls[a],-rs[b])
        if 'NOT' in ops:
            t=ts[ops.index('NOT')]
            for a in range(n): eq(ls[a],rs[a],-t)
        av=[f.var() for _ in range(32)]; bv=[f.var() for _ in range(32)]; zv=[f.var() for _ in range(32)]
        for j in range(n):
            for r in range(32):
                eq(av[r],values[j][r],-ls[j]); eq(bv[r],values[j][r],-rs[j])
        for op,t in zip(ops,ts):
            for r in range(32): truth(op,av[r],bv[r],zv[r],-t)
        values.append(zv)
        if ad is not None:
            require(ad==1,'only AD<=1 is supported')
            has=f.var(); ads.append(has); at=ts[ops.index('AND')]
            f.add(-at,has)
            for j in range(5,n):
                for sel in (ls[j],rs[j]):
                    f.add(-sel,-ads[j-5],has)
                    f.add(-at,-sel,-ads[j-5])
        if depth is not None:
            lev=[f.var() for _ in range(depth)]; f.one(lev); levels.append(lev)
            for j in range(5,n):
                for d in range(depth):
                    for prev in range(d,depth):
                        for sel in (ls[j],rs[j]): f.add(-sel,-lev[d],-levels[j-5][prev])
    avs=[t[ops.index('AND')] for t in kinds]
    if ands is not None:
        f.at_most(avs,ands); f.at_most([-v for v in avs],k-ands)
    outputs=[]
    for i in range(5):
        sels=[f.var() for _ in values]; f.one(sels); outputs.append(sels)
        for j,sel in enumerate(sels):
            for r in range(32): eq(values[j][r],neg(pouts[i]) if table[r][i] else pouts[i],-sel)
    return f,dict(kinds=kinds,left=left,right=right,outputs=outputs,pins=pins,pouts=pouts)

def check_binary_drat(original, path, seconds=60):
    """Independent, fail-closed binary DRAT checker (RUP + full RAT).

    Deliberately simple occurrence-list propagation, separate from Kissat.
    Duplicate clauses are counted, deletions remove a single occurrence, and
    an empty clause must be verified. Resource exhaustion is not success.
    """
    clauses={}; by_key=collections.defaultdict(list); occ=collections.defaultdict(set)
    units=set(); serial=0; started=time.monotonic(); additions=0
    def insert(c):
        nonlocal serial
        c=tuple(dict.fromkeys(c)); key=tuple(sorted(c)); i=serial; serial+=1
        clauses[i]=c; by_key[key].append(i)
        for lit in c: occ[lit].add(i)
        if len(c)<=1: units.add(i)
    for c in original: insert(c)
    def rup(c):
        assigned={}; queue=[]
        def put(lit):
            v=abs(lit); val=lit>0
            if v in assigned: return assigned[v]==val
            assigned[v]=val; queue.append(lit); return True
        for lit in c:
            if not put(-lit): return True
        for i in units:
            cc=clauses[i]
            if not cc or not put(cc[0]): return True
        index=0
        while index<len(queue):
            lit=queue[index]; index+=1
            for i in occ[-lit]:
                cc=clauses[i]; unassigned=[]; satisfied=False
                for x in cc:
                    value=assigned.get(abs(x))
                    if value is None: unassigned.append(x)
                    elif value==(x>0): satisfied=True; break
                if satisfied: continue
                if not unassigned: return True
                if len(unassigned)==1 and not put(unassigned[0]): return True
        return False
    data=path.read_bytes(); pos=0; empty=False
    while pos<len(data):
        if time.monotonic()-started>seconds: raise TimeoutError('DRAT verification deadline')
        tag=data[pos]; pos+=1
        require(tag in (ord('a'),ord('d')),'invalid binary DRAT record')
        c=[]
        while True:
            val=0; shift=0
            while True:
                require(pos<len(data),'truncated DRAT integer')
                byte=data[pos]; pos+=1; val|=(byte&127)<<shift; shift+=7
                require(shift<=63,'oversized DRAT integer')
                if not byte&128: break
            if val==0: break
            require(val>=2,'invalid DRAT literal')
            c.append(-(val>>1) if val&1 else val>>1)
        c=list(dict.fromkeys(c)); key=tuple(sorted(c))
        if tag==ord('d'):
            require(bool(by_key[key]),'DRAT deletion of absent clause')
            i=by_key[key].pop(); cc=clauses.pop(i); units.discard(i)
            for lit in cc: occ[lit].remove(i)
            continue
        if not rup(c):
            require(bool(c),'empty clause fails RUP')
            pivot=c[0]
            for i in tuple(occ[-pivot]):
                resolvent=set(c[1:]) | (set(clauses[i]) - {-pivot})
                require(rup(resolvent),'DRAT inference fails RAT')
        insert(c); additions+=1
        if not c: empty=True
    require(empty,'DRAT proof has no verified empty clause')
    return dict(verified=True,additions=additions,seconds=time.monotonic()-started,
                checker='independent Python binary DRAT RUP/RAT checker')

def sat_run(args):
    require(subprocess.check_output([str(args.kissat),'--version'],text=True).strip()=='4.0.4','Kissat version must be 4.0.4')
    ops=['AND','XOR','XNOR']+([] if args.no_not else ['NOT'])
    table=core_table(args.core)
    cfg=dict(core=args.core,gates=args.gates,basis=ops,AND=args.ands,AD=args.ad,depth=args.depth,
             input_mask=args.input_mask,output_mask=args.output_mask)
    if args.witness:
        cfg['fixed_witness_sha256']=sha(args.witness)
        cfg['scope']='fixed structural witness certification, not unrestricted synthesis'
    ident=hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()[:12]
    folder=args.out/'sat'/f'{args.core}-k{args.gates}-{ident}'
    folder.mkdir(parents=True,exist_ok=True)
    f,enc=encode(table,args.gates,ops,args.ands,args.ad,args.depth,args.input_mask,args.output_mask)
    if args.witness:
        witness=verifier.parse(args.witness)
        require(len(witness.inputs)==5 and len(witness.outputs)==5 and len(witness.gates)==args.gates,'witness interface/count')
        wires={w:i for i,w in enumerate(witness.inputs)}
        for i,g in enumerate(witness.gates):
            require(g.op in ops and all(a in wires for a in g.args),'witness basis/constant mismatch')
            a,bb=sorted((wires[g.args[0]],wires[g.args[-1]]))
            f.add(enc['kinds'][i][ops.index(g.op)])
            f.add(enc['left'][i][a]); f.add(enc['right'][i][bb]); wires[g.out]=5+i
        for i,w in enumerate(witness.outputs): f.add(enc['outputs'][i][wires[w]])
    cnf=folder/'problem.cnf'; proof=folder/'proof.drat'; log=folder/'kissat.log'
    f.write(cnf)
    start=time.monotonic()
    cmd=[str(args.kissat),'--time='+str(max(1,math.ceil(args.seconds))),str(cnf),str(proof)]
    with log.open('w') as stream:
        try:
            run=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,timeout=args.seconds+5)
            code=run.returncode
        except subprocess.TimeoutExpired: code=0
    result=dict(config=cfg,status='UNKNOWN',optimality_proved=False,seconds=time.monotonic()-start,
                variables=f.n,clauses=len(f.clauses),cnf_sha256=sha(cnf),command=cmd,returncode=code)
    if code==10:
        assignment={abs(int(v)):int(v)>0 for line in log.read_text().splitlines() if line.startswith('v ') for v in line.split()[1:] if int(v)}
        require(all(any(assignment.get(abs(v))==(v>0) for v in clause) for clause in f.clauses),'SAT model fails CNF')
        def chosen(xs):
            found=[i for i,x in enumerate(xs) if assignment.get(x,False)]
            require(len(found)==1,'invalid one-hot model'); return found[0]
        def bit(x): return x if isinstance(x,bool) else assignment[x]
        im=sum(int(bit(v))<<i for i,v in enumerate(enc['pins']))
        om=sum(int(bit(v))<<i for i,v in enumerate(enc['pouts']))
        b=Builder(5)
        wires=[(w,0) for w in b.inputs]
        for g in range(args.gates):
            op=ops[chosen(enc['kinds'][g])]
            a=wires[chosen(enc['left'][g])][0]; bb=wires[chosen(enc['right'][g])][0]
            wires.append((b.gate(op,*((a,) if op=='NOT' else (a,bb))),0))
        # Check raw model metrics BEFORE dead-code pruning.
        raw_and=sum(g.op=='AND' for g in b.gates)
        require(args.ands is None or raw_and==args.ands,'AND count mismatch')
        out=[wires[chosen(s)] for s in enc['outputs']]
        c=b.finish(out,args.core+'-sat')
        require(args.ands is None or c.metrics()['AND']==args.ands,'dead AND gate in SAT certificate')
        require(args.ad is None or c.metrics()['AND-depth']<=args.ad,'AD mismatch')
        require(args.depth is None or c.metrics()['Gate-depth']<=args.depth,'depth mismatch')
        verify_core(c,table,im,om)
        save(c,folder/'circuit.slp')
        result.update(status='SAT',truth_table='32/32',model_cnf_checked=True,input_mask=im,output_mask=om,metrics=c.metrics())
    elif code==20:
        result['status']='UNSAT_UNCHECKED'
        checker=args.proof_checker or shutil.which('drat-trim')
        if checker:
            check=subprocess.run([str(checker),str(cnf),str(proof)],capture_output=True,text=True,timeout=max(60,args.seconds))
            (folder/'proof-check.log').write_text(check.stdout+check.stderr)
            if check.returncode==0 and 'VERIFIED' in check.stdout:
                result.update(status='UNSAT_VERIFIED',proof_checked=True)
        else:
            try:
                result['proof_check']=check_binary_drat(f.clauses,proof)
                result.update(status='UNSAT_VERIFIED',proof_checked=True)
            except (ValueError,TimeoutError) as exc:
                result['proof_check_error']=str(exc)
        result['proof_sha256']=sha(proof)
    elif code!=0:
        result['status']='ERROR'
    # Partial DRAT traces from SAT/timeout are not certificates and can be large.
    if code!=20 and proof.exists(): proof.unlink()
    dump(folder/'result.json',result)
    print(json.dumps({k:result[k] for k in ('config','status','seconds')},sort_keys=True),flush=True)
    return result

def linear_experiments(args):
    cases=['ascon-lane-'+str(i) for i in range(5)]+['ascon-fused','keccak-theta','keccak-theta-depth4']
    rows=[]
    if args.linear_case:
        require(args.linear_case in cases,'unknown linear case')
        old=args.out/'linear-results.json'
        rows=[r for r in json.loads(old.read_text()) if r['case']!=args.linear_case] if old.exists() else []
        cases=[args.linear_case]
    for case in cases:
        n=64 if 'lane' in case else 320 if case=='ascon-fused' else 1600
        b=Builder(n,False,True); x=[(w,0) for w in b.inputs]
        if 'lane' in case:
            a,c=ROT[int(case[-1])]
            out=[b.parity([x[z],x[(z+a)%64],x[(z+c)%64]]) for z in range(64)]
        elif case=='ascon-fused':
            # A_out is the LINEAR part only: the complement of lane 2 is
            # an affine offset, carried separately by signed-wire compilation.
            cols=[]
            for z in range(64):
                v=[x[i*64+z] for i in range(5)]
                v[1]=b.xor(v[1],v[0]); v[0]=b.xor(v[0],v[4]); v[3]=b.xor(v[3],v[2])
                cols.append(v)
            s=linear_ascon(b,[[cols[z][i] for z in range(64)] for i in range(5)])
            cols=[ain(b,[s[i][z] for i in range(5)]) for z in range(64)]
            out=[cols[z][i] for i in range(5) for z in range(64)]
        else:
            out=[w for lane in theta(b,[x[i:i+64] for i in range(0,n,64)],case.endswith('depth4')) for w in lane]
        folder=args.out/'linear'; folder.mkdir(parents=True,exist_ok=True)
        source=folder/(case+'-baseline.slp'); target=folder/(case+'-rbp.slp')
        original=save(b.finish(out,case),source)
        if case.endswith('depth4'):
            baseline=verifier.parse(folder/'keccak-theta-baseline.slp')
            proof=verifier.equivalent(original,baseline)
            row=dict(case=case,baseline=baseline.metrics(),candidate=original.metrics(),
                     status='PASS',equivalence=proof,const_uses=0,optimality_proved=False,
                     depth_optimality_proved=True,depth_lower_bound=4,
                     depth_lower_bound_reason='Every output has 11 essential inputs; fan-in 2 depth d has at most 2**d inputs',
                     improves_depth=True,improves_gates=False)
            rows.append(row); dump(args.out/'linear-results.json',rows)
            print(json.dumps(row),flush=True)
            continue
        cmd=[str(args.rust),'linopt',str(source),str(target),'--mode','rbp-lin','--threads','8','--seconds',str(args.linear_seconds)]
        with (folder/(case+'.log')).open('w') as log:
            try: run=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=args.linear_seconds+60)
            except subprocess.TimeoutExpired: run=None
        row=dict(case=case,baseline=original.metrics(),command=cmd,optimality_proved=False)
        if run is not None and run.returncode==0 and target.exists():
            candidate=verifier.parse(target)
            verifier.check_claims(candidate)
            row['equivalence']=verifier.equivalent(candidate,original)
            const=sum(a in ('0','1') for g in candidate.gates for a in g.args)
            row.update(status='PASS',candidate=candidate.metrics(),const_uses=const,
                       improves_gates=candidate.metrics()['Gates']<original.metrics()['Gates'],
                       improves_depth=candidate.metrics()['Gate-depth']<original.metrics()['Gate-depth'])
        else: row.update(status='TIMEOUT' if run is None else 'ERROR')
        rows.append(row); dump(args.out/'linear-results.json',rows)
        print(json.dumps(row),flush=True)
    return rows

def reference_checks():
    kats={'':'0b3be5850f2f6b98caf29f8fdea89b64a1fa70aa249b8f839bd53baa304d92b2',
          '00':'0728621035af3ed2bca03bf6fde900f9456f5330e4b5ee23e7f6a1e70291bc80',
          '0001020304050607':'b88e497ae8e6fb641b87ef622eb8f2fca0ed95383f7ffeb e167acf1099ba764f'.replace(' ','')}
    for msg,want in kats.items(): require(ascon_hash(bytes.fromhex(msg)).hex()==want,'Ascon Hash256 KAT')
    sponge=[]; hashes={}
    for msg in (b'',b'abc',bytes(range(136)),bytes(range(256))):
        digest,states=sha3_states(msg)
        require(digest==hashlib.sha3_256(msg).digest(),'SHA3-256 hashlib mismatch')
        sponge.extend(states); hashes[msg.hex()]=digest.hex()
    # Published permutation-of-zero output also cross-checks rho/pi ordering.
    zero=keccak_ref([0]*25)
    require(zero[0]==0xF1258F7940E1DDE7 and zero[-1]==0xEAF1FF7B5CECA249,'Keccak zero-state vector')
    return dict(ascon_hash256=kats,sha3_256=hashes,
                ascon_p12_zero=[f'{x:016x}' for x in ascon_ref([0]*5)],
                ascon_p12_zero_provenance='computed reference, not asserted to be a published KAT',sources=SOURCES),sponge

def verification_inputs(sponge):
    rng=random.Random(0x800232202)
    astates=[[0]*5,[MASK]*5,[0x0000080100cc0002,0,0,0,0],[0x00001000808c0001,0,0,0,0]]
    astates += [[rng.getrandbits(64) for _ in range(5)] for _ in range(256)]
    kstates=[[0]*25,[MASK]*25]+sponge+[[rng.getrandbits(64) for _ in range(25)] for _ in range(256)]
    return astates,kstates

def verify_existing(args):
    refs,sponge=reference_checks()
    astates,kstates=verification_inputs(sponge)
    results={}
    for stem,states,ref in [('ascon-p12',astates,ascon_ref),('keccak-f1600',kstates,keccak_ref)]:
        for mode in ('baseline','min-gates','min-depth'):
            path=args.out/(stem+'-'+mode+'.slp')
            results[path.name]=verify_full(path,states,ref)
    dump(args.out/'reverification.json',dict(references=refs,permutations=results,random_seed=0x800232202))
    print('PASS: all six saved permutations independently re-parsed and re-evaluated')

def build_all(args):
    refs,sponge=reference_checks()
    astates,kstates=verification_inputs(sponge)
    results={}; cores={}
    for core in ('ascon','ascon-no-in','ascon-no-out','chi'):
        for opt in (False,True):
            b=Builder(5,opt)
            x=[(w,0) for w in b.inputs]
            out=chi(b,x) if core=='chi' else asbox(b,x,core)
            c=b.finish(out,core+('-no-not' if opt else '-textbook'))
            path=args.out/'cores'/(core+('-no-not' if opt else '-textbook')+'.slp')
            c=save(c,path)
            cores[path.name]=dict(metrics=c.metrics(),verification=verify_core(c,core_table(core)),optimality_proved=False)
    b=Builder(5,True)
    y=chi_sat13(b,[(w,1) for w in b.inputs])
    c=b.finish([(w,p^((20>>i)&1)) for i,(w,p) in enumerate(y)],'chi-sat13')
    c=save(c,args.out/'cores/chi-sat13.slp')
    cores['chi-sat13.slp']=dict(metrics=c.metrics(),verification=verify_core(c,core_table('chi'),31,20),
                               input_mask=31,output_mask=20,optimality_proved=False,
                               provenance='Kissat unrestricted topology synthesis with AND=5, AD<=1, free/free masks')
    b=Builder(5,True)
    y=asbox_17(b,[(w,(10>>i)&1) for i,w in enumerate(b.inputs)])
    c=b.finish([(w,p^((4>>i)&1)) for i,(w,p) in enumerate(y)],'ascon-17')
    c=save(c,args.out/'cores/ascon-17.slp')
    cores['ascon-17.slp']=dict(metrics=c.metrics(),verification=verify_core(c,core_table('ascon'),10,4),
                              input_mask=10,output_mask=4,optimality_proved=False,
                              provenance='Cyclic shift r=4 of chi_sat13 composed with A_in/A_out; t3p=v0^v1 depth-4 reassociation')
    # Check every input/output polarity pair using signed input transforms and
    # truth tables. This verifies semantics, not 1024 exact minima.
    polarities=[]
    for im in range(32):
        for om in range(32):
            b=Builder(5,True)
            x=[(w,(im>>i)&1) for i,w in enumerate(b.inputs)]
            out=chi(b,x)
            out=[(w,p^((om>>i)&1)) for i,(w,p) in enumerate(out)]
            c=b.finish(out,'chi-polarity')
            verify_core(c,core_table('chi'),im,om)
            polarities.append(dict(input_mask=im,output_mask=om,metrics=c.metrics()))
    dump(args.out/'chi-polarity-upper-bounds.json',polarities)
    apolarities=[]
    for im in range(32):
        for om in range(32):
            b=Builder(5,True)
            out=asbox(b,[(w,(im>>i)&1) for i,w in enumerate(b.inputs)])
            c=b.finish([(w,p^((om>>i)&1)) for i,(w,p) in enumerate(out)],'ascon-polarity')
            verify_core(c,core_table('ascon'),im,om)
            if im in (0,4):
                require(c.metrics()['Gates']==19 and c.metrics()['NOT']==0,'Ascon round constant folding must be free')
            apolarities.append(dict(input_mask=im,output_mask=om,metrics=c.metrics()))
    dump(args.out/'ascon-polarity-upper-bounds.json',apolarities)
    for kind,stem,states,ref in [('ascon','ascon-p12',astates,ascon_ref),('keccak','keccak-f1600',kstates,keccak_ref)]:
        for mode in ('baseline','min-gates','min-depth'):
            path=args.out/(stem+'-'+mode+'.slp')
            save(build_permutation(kind,mode),path)
            results[path.name]=verify_full(path,states,ref)
            results[path.name]['optimality_proved']=False
            results[path.name]['construction']='textbook' if mode=='baseline' else 'signed-wire algebraic candidate; filename denotes objective, not proven minimum'
            print(json.dumps({path.name:results[path.name]}),flush=True)
            dump(args.out/'verification.json',dict(references=refs,cores=cores,permutations=results,
                 chi_polarity_pairs_exhaustively_checked=1024,
                 ascon_polarity_pairs_exhaustively_checked=1024,random_seed=0x800232202,optimality_proved=False))
    return results

def suite(args):
    """Bounded probes; UNKNOWN is persisted and never converted to UNSAT.

    A free/free query quantifies all 1024 masks simultaneously. Its UNSAT
    certificate excludes every mask at that k; SAT supplies only an upper bound
    for its decoded mask. Fixed-input/free-output probes cover all 32 inputs.
    """
    jobs=[]
    for no_not in (False,True):
        for core,k in [('ascon',18),('ascon-no-in',17),('ascon-no-out',17),('chi',14)]:
            jobs.append(dict(core=core,gates=k,no_not=no_not,ad=None,depth=None,input_mask=0,output_mask=0))
        jobs.append(dict(core='ascon',gates=18,no_not=no_not,ad=1,depth=None,input_mask=0,output_mask=0))
        # Five depth-3 output cones contain at most 5*(2**3-1)=35
        # gates. Thus this bound covers all depth<=3 circuits, not just
        # gate-minimal ones (with harmless disconnected padding).
        jobs.append(dict(core='ascon',gates=35,no_not=no_not,ad=1,depth=3,input_mask=0,output_mask=0))
        jobs.append(dict(core='ascon',gates=18,no_not=no_not,ad=1,depth=None,input_mask=4,output_mask='free'))
        jobs.append(dict(core='chi',gates=14,no_not=no_not,ad=None,depth=None,input_mask='free',output_mask='free'))
        for mask in range(32):
            jobs.append(dict(core='chi',gates=14,no_not=no_not,ad=None,depth=None,input_mask=mask,output_mask='free'))
    results=[]
    for job in jobs:
        run=argparse.Namespace(**vars(args)); vars(run).update(job)
        run.ands=5 if run.core.startswith('ascon') else None
        results.append(sat_run(run)); dump(args.out/'sat-results.json',results)
    return results

def certify(args):
    for core,k,depth in [('ascon',19,4),('chi',15,2)]:
        for no_not in (False,True):
            run=argparse.Namespace(**vars(args))
            vars(run).update(core=core,gates=k,depth=depth,ad=1,
                             ands=5,no_not=no_not,input_mask=0,output_mask=0,
                             witness=args.out/'cores'/(core+'-no-not.slp'))
            sat_run(run)
    run=argparse.Namespace(**vars(args))
    vars(run).update(core='chi',gates=5,depth=1,ad=None,ands=None,no_not=False,
                     input_mask='free',output_mask='free',witness=None)
    sat_run(run)

def summarize(args):
    v=json.loads((args.out/'verification.json').read_text()) if (args.out/'verification.json').exists() else {}
    linear=json.loads((args.out/'linear-results.json').read_text()) if (args.out/'linear-results.json').exists() else []
    sat=[json.loads(p.read_text()) for p in sorted((args.out/'sat').glob('*/result.json'))]
    summary=dict(status='PARTIAL: verified constructions; exact gate-count minima unresolved',sources=SOURCES,
                 permutations=v.get('permutations',{}),linear=linear,sat=sat,
                 optimality_proved=False,
                 limitations=['min-gates/min-depth filenames identify objectives, not proven global minima',
                 'No exact core minimum is claimed without an independently checked lower-bound proof and matching witness',
                 'Depth probes at finite k do not prove depth minima over unbounded gate counts',
                 'Heuristic failure to improve 128 XOR does not prove a circulant lower bound',
                 'Full permutation verification is sampled; only 5-bit core and affine checks are exhaustive',
                 'Baseline and candidate use the same bit interface and balanced XOR scheduling',
                 'The 13-gate SAT chi witness is integrated into the gate-count Keccak candidate; other future witnesses require explicit selection',
                 'The depth-4 theta is integrated into the depth candidate; heuristic linear outputs are measured separately'])
    summary['cores']=v.get('cores',{})
    summary['AND_lower_bounds']={core:nonlinear_rank(core_table(core)) for core in ('ascon','chi')}
    summary['AND_lower_bound_method']='ANF output rank modulo affine functions; each AND adds at most one non-affine generator'
    lower=[r for r in sat if r['status']=='UNSAT_VERIFIED' and r['config']['core']=='chi'
           and r['config']['depth']==1 and r['config']['gates']==5 and r['config']['AND'] is None
           and r['config']['input_mask']=='free' and r['config']['output_mask']=='free'
           and 'fixed_witness_sha256' not in r['config'] and 'NOT' in r['config']['basis']]
    upper=[r for r in sat if r['status']=='SAT' and r['config']['core']=='chi'
           and r['metrics']['Gate-depth']==2 and r['metrics']['NOT']==0]
    if lower and upper:
        summary['chi_gate_depth_optimum']=dict(value=2,proved=True,bases=['AND/XOR/XNOR','AND/XOR/XNOR/NOT'],
            masks='minimum over all input/output masks; also attained at masks 0/0',
            lower_bound='UNSAT with k=5, depth<=1, unrestricted AND count, free input/output polarity; five depth-1 output cones contain at most five gates',
            lower_cnf_sha256=lower[0]['cnf_sha256'],upper_cnf_sha256=upper[0]['cnf_sha256'])
    summary['source_sha256']=sha(Path(__file__))
    if v:
        v['sat_certificates']=[dict(config=r['config'],status=r['status'],cnf_sha256=r['cnf_sha256'],
                                  proof_sha256=r.get('proof_sha256'),proof_check=r.get('proof_check'),
                                  model_cnf_checked=r.get('model_cnf_checked'),truth_table=r.get('truth_table'))
                               for r in sat if r['status'] in ('SAT','UNSAT_VERIFIED')]
        v['source_sha256']=summary['source_sha256']
        dump(args.out/'verification.json',v)
    dump(args.out/'summary.json',summary)
    lines=['Ascon / Keccak verified circuit constructions (optimality UNRESOLVED)','',
           'Circuit                                Gates    AND    XOR   XNOR  NOT  GD  AD']
    for name,r in summary['permutations'].items():
        m=r['metrics']; lines.append(f"{name:38} {m['Gates']:7} {m['AND']:6} {m['XOR']:6} {m['XNOR']:6} {m['NOT']:4} {m['Gate-depth']:3} {m['AND-depth']:3}")
    lines += ['','All listed permutations: const_uses=0; parsed metric claims checked; 256 random states plus edge cases.',
              'Ascon core: 17 gates / 5 AND / AD 1 / GD 4 / zero NOT (input mask 10, output mask 4; verified upper bound).',
              'Ascon candidates: round 0 uses the 19-gate zero-NOT core; rounds 1..11 use the 17-gate core, with polarities absorbed by p_L.',
              'Chi core: 13 gates / 5 AND / AD 1 / GD 3 / zero NOT (Kissat synthesis; input mask 31, output mask 20).',
              'Chi at fixed masks 0/0: 15-gate, depth-2, zero-NOT upper bound.',
              'All 1024 input/output polarity pairs checked exhaustively for each core; this does not prove their minima.',
              'Ascon round constants and Keccak iota are folded without extra gates in the candidates.',
              'Keccak theta baseline: 3200 XOR, depth 5.','', 'Linear experiments:']
    for r in linear:
        lines.append(f"{r['case']}: {r['baseline']['Gates']} -> {r.get('candidate',{}).get('Gates','?')} gates; {r['status']}; optimality not proved")
    counts={s:sum(r['status']==s for r in sat) for s in sorted({r['status'] for r in sat})}
    lines += ['',f'SAT outcomes: {counts}', 'No exact GATE-COUNT minimum / k-1 optimality proof established in this run.']
    if 'chi_gate_depth_optimum' in summary:
        lines += ['Chi gate-depth optimum = 2: SAT witness + independently checked DRAT lower-bound proof, covering all 1024 polarity pairs.']
    lines += ['']+summary['limitations']
    (args.out/'comparison.txt').write_text('\n'.join(lines)+'\n')
    return summary

def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('command',choices=['all','build','verify','linear','sat','suite','certify','summary','self-test'])
    p.add_argument('--out',type=Path,default=OUT)
    p.add_argument('--kissat',type=Path,default=ROOT/'tools/kissat/build/kissat')
    p.add_argument('--rust',type=Path,default=ROOT/'rust-opt/target/release/circuit-opt')
    p.add_argument('--seconds',type=float,default=5,help='per SAT query wall-time budget')
    p.add_argument('--linear-seconds',type=int,default=15)
    p.add_argument('--linear-case',help='run just one named linear experiment')
    p.add_argument('--proof-checker',type=Path)
    p.add_argument('--witness',type=Path,help='certify a fixed SLP witness; explicitly restricts synthesis')
    p.add_argument('--core',choices=['ascon','ascon-no-in','ascon-no-out','chi'],default='chi')
    p.add_argument('--gates',type=int,default=14)
    p.add_argument('--ands',type=int,help='exact AND count (default: 5 for Ascon; unconstrained for chi)')
    p.add_argument('--ad',type=int,choices=[1])
    p.add_argument('--depth',type=int)
    p.add_argument('--no-not',action='store_true')
    def mask(s):
        if s=='free': return s
        n=int(s,0)
        if not 0<=n<32: raise argparse.ArgumentTypeError('mask must be 0..31 or free')
        return n
    p.add_argument('--input-mask',type=mask,default=0)
    p.add_argument('--output-mask',type=mask,default=0)
    return p

def self_test(args):
    reference_checks()
    # Independent scalar truth tables test the algebraic signed-AND compiler.
    for pa,pb in itertools.product((0,1),repeat=2):
        b=Builder(2,True)
        out=b.land(('x0',pa),('x1',pb))
        c=b.finish([out],'test')
        for a,bb in itertools.product((0,1),repeat=2):
            require(c.evaluate([a,bb])[c.outputs[0]]==((a^pa)&(bb^pb)),'signed AND')
    # SAT encoding positive and negative fixtures use the real solver, testing
    # NOT/equal operands, free phases, AD and gate-depth constraints.
    import tempfile
    cases=[('AND',1,1,1,1,False,10),('XOR',0,1,1,1,False,10),
           ('NOT',0,1,1,1,False,10),('NOT',0,1,1,1,True,20),
           ('AND',0,1,1,1,False,20)]
    for op,ands,k,ad,depth,no_not,want in cases:
        table=[]
        for r in range(32):
            x,y=r&1,(r>>1)&1
            z=x&y if op=='AND' else x^y if op=='XOR' else 1^x
            table.append([z]*5)
        f,_=encode(table,k,['AND','XOR','XNOR']+([] if no_not else ['NOT']),ands,ad,depth)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'test.cnf'; f.write(path)
            run=subprocess.run([str(args.kissat),str(path)],capture_output=True,timeout=20)
            require(run.returncode==want,f'SAT encoding fixture {op} expected {want}, got {run.returncode}')
    print('Self-tests PASS: references, signed-AND identities, real Kissat SAT/UNSAT fixtures')

def main():
    args=parser().parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    require(args.seconds>0 and args.linear_seconds>0,'positive runtime required')
    if args.ands is None and args.core.startswith('ascon'): args.ands=5
    require(args.gates>=0 and (args.ands is None or args.ands>=0) and (args.depth is None or args.depth>0),'invalid bound')
    if args.command=='self-test': self_test(args); return
    if args.command=='verify': verify_existing(args); return
    if args.command in ('all','build'): build_all(args)
    if args.command in ('all','certify'): certify(args)
    if args.command in ('all','linear'): linear_experiments(args)
    if args.command in ('all','suite'): suite(args)
    if args.command=='sat': sat_run(args)
    summarize(args)

if __name__=='__main__': main()
