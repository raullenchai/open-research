#!/usr/bin/env python3
"""Standalone saved-NCFF combinational equivalence checker (Python 3.9+).

Simulation proposes cut points; proofs use pure Tseitin SAT or ROBDD-assisted
Tseitin SAT, with optional DRAT verification (required in pure-SAT mode).
No compiler, circuit generator, verifier module, or third-party Python package
is imported. See reports/formal-equiv/README.md for the trust boundary.
"""
import argparse
import gzip
import concurrent.futures
import hashlib
import itertools
import json
import random
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SIMULATION_LANES = 2048
MASK = (1 << SIMULATION_LANES) - 1
IV = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
      0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19]
K = [int(x, 16) for x in '''428a2f98 71374491 b5c0fbcf e9b5dba5 3956c25b 59f111f1 923f82a4 ab1c5ed5
 d807aa98 12835b01 243185be 550c7dc3 72be5d74 80deb1fe 9bdc06a7 c19bf174
 e49b69c1 efbe4786 0fc19dc6 240ca1cc 2de92c6f 4a7484aa 5cb0a9dc 76f988da
 983e5152 a831c66d b00327c8 bf597fc7 c6e00bf3 d5a79147 06ca6351 14292967
 27b70a85 2e1b2138 4d2c6dfc 53380d13 650a7354 766a0abb 81c2c92e 92722c85
 a2bfe8a1 a81a664b c24b8b70 c76c51a3 d192e819 d6990624 f40e3585 106aa070
 19a4c116 1e376c08 2748774c 34b0bcb5 391c0cb3 4ed8aa4a 5b9cca4f 682e6ff3
 748f82ee 78a5636f 84c87814 8cc70208 90befffa a4506ceb bef9a3f7 c67178f2'''.split()]
RC = [int(x, 16) for x in '''1 8082 800000000000808a 8000000080008000 808b 80000001
8000000080008081 8000000000008009 8a 88 80008009 8000000a 8000808b
800000000000008b 8000000000008089 8000000000008003 8000000000008002
8000000000000080 800a 800000008000000a 8000000080008081 8000000000008080
80000001 8000000080008008'''.split()]
RHO = [[0,36,3,41,18], [1,44,10,45,2], [62,6,43,15,61],
       [28,55,25,21,56], [27,20,39,8,14]]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(obj, indent=2) + '\n')
    temp.replace(path)


class Circuit:
    def __init__(self, names):
        self.inputs = list(names)
        self.names = ['unused', 'FALSE'] + self.inputs
        self.nodes = [None] * len(self.names)
        self.cache = {}
        self.outputs = []
        self.checkpoints = []

    def gate(self, op, a, b=None):
        # Reference-only local identities; parsed candidate gates are never rewritten.
        if op == 'XOR':
            if a == b: return 1
            if a == -b: return -1
            if abs(a) == 1: return b if a == 1 else -b
            if abs(b) == 1: return a if b == 1 else -a
        if op == 'AND':
            if a == b: return a
            if a == -b or a == 1 or b == 1: return 1
            if a == -1: return b
            if b == -1: return a
        args = tuple(sorted((a, b)))
        key = (op, args)
        if key not in self.cache:
            self.cache[key] = len(self.nodes)
            self.nodes.append(key)
            self.names.append('r' + str(len(self.nodes)-1))
        return self.cache[key]

    def xor(self, *xs):
        out = xs[0]
        for x in xs[1:]: out = self.gate('XOR', out, x)
        return out

    def land(self, a, b):
        return self.gate('AND', a, b)

    def checkpoint(self, label, words):
        self.checkpoints.append((label, [x for w in words for x in w]))


def circuit_bytes(path):
    raw = path.read_bytes()
    return gzip.decompress(raw) if path.suffix == '.gz' else raw


def parse(path):
    raw = circuit_bytes(path)
    fields, gates, active, ended = {}, [], False, False
    for line_no, line in enumerate(raw.decode('ascii').splitlines(), 1):
        line = line.strip()
        if not line or line.startswith(('#', '%')): continue
        if line == 'begin SLP':
            require(not active and not ended, 'duplicate SLP')
            active = True
        elif line == 'end SLP':
            require(active, 'unexpected end SLP')
            active, ended = False, True
        elif active:
            parts = line.split()
            require(parts[0] in ('AND', 'XOR', 'XNOR', 'NOT'), 'unknown gate')
            require(len(parts) == (3 if parts[0] == 'NOT' else 4), 'gate arity')
            gates.append((parts[0], parts[1], parts[2:], line_no))
        elif ':' in line and line.split(':', 1)[0] in ('Inputs', 'Outputs', 'Internal'):
            key, text = line.split(':', 1)
            require(key not in fields, 'duplicate declaration')
            names = []
            for token in text.split():
                m = re.fullmatch(r'([A-Za-z_]+)(\d+):\1(\d+)', token)
                if m:
                    names.extend(m[1]+str(i) for i in range(int(m[2]), int(m[3])+1))
                else: names.append(token)
            fields[key] = names
        else:
            require(line.startswith(('begin circuit ', 'end circuit', 'GateSyntax:')), 'unparsed line')
    require(ended and not active and set(fields) == {'Inputs', 'Outputs', 'Internal'}, 'incomplete NCFF')
    declared = sum(fields.values(), [])
    require(len(set(declared)) == len(declared), 'duplicate wire declaration')
    c = Circuit(fields['Inputs'])
    ids = {w: i+2 for i, w in enumerate(c.inputs)}
    c.lines = {}
    for op, out, args, line in gates:
        require(out not in ids and all(a in ids for a in args), 'SSA/topology failure')
        ids[out] = len(c.nodes)
        c.lines[len(c.nodes)] = line
        c.names.append(out)
        c.nodes.append((op, tuple(ids[a] for a in args)))
    require(set(ids) == set(declared), 'declarations/drivers differ')
    c.outputs = [ids[w] for w in fields['Outputs']]
    c.file_sha256 = digest(raw)
    return c


def const(value, width=32):
    return [-1 if value >> i & 1 else 1 for i in range(width)]


def add(c, *words):
    out = words[0]
    for word in words[1:]:
        carry, result = 1, []
        for a, b in zip(out, word):
            p = c.xor(a, b)
            result.append(c.xor(p, carry))
            # Disjoint generate/propagate terms: OR is XOR.
            carry = c.xor(c.land(a, b), c.land(p, carry))
        out = result
    return out


def sigma(c, word, rotations, shift=None):
    return [c.xor(*([word[(i+r)%32] for r in rotations] +
                   ([] if shift is None else [word[i+shift] if i+shift < 32 else 1])))
            for i in range(32)]


def reference_sha(variable):
    names = ([f'iv{i}' for i in range(1,257)] if variable else []) + [f'x{i}' for i in range(1,513)]
    c = Circuit(names)
    ins = list(range(2, len(names)+2))
    initial = [ins[i*32:(i+1)*32] for i in range(8)] if variable else [const(x) for x in IV]
    msg = ins[256:] if variable else ins
    w = [msg[i*32:(i+1)*32] for i in range(16)]
    for t in range(64):
        if t >= 16:
            u = sigma(c,w[t-2],(17,19),10); v = sigma(c,w[t-15],(7,18),3)
            c.checkpoint('W[%d]-sigma1' % t,[u]); c.checkpoint('W[%d]-sigma0' % t,[v])
            w.append(add(c,u,w[t-7],v,w[t-16]))
        if t < 62: c.checkpoint('W[%d]' % t, [w[t]])
    state = initial
    for t in range(64):
        a,b,cc,d,e,f,g,h = state
        ch = [c.xor(c.land(x,y), c.land(-x,z)) for x,y,z in zip(e,f,g)]
        maj = [c.xor(c.land(x,y), c.land(x,z), c.land(y,z)) for x,y,z in zip(a,b,cc)]
        s1 = sigma(c,e,(6,11,25)); s0 = sigma(c,a,(2,13,22))
        round_cuts = True
        if round_cuts:
            for label,word in [('Sigma1',s1),('Sigma0',s0),('Ch',ch),('Maj',maj)]:
                c.checkpoint('round-%02d-%s' % (t,label), [word])
        # Chain shifted T1 checkpoints in the exact same DAG cone so every
        # shifted T1-1 or Round-63 T1+IV[4] cut is a true TWO-SIDED cut!
        if not variable and t == 63:
            t1_iv4_m1 = add(c,h,s1,ch,const((K[63]+IV[4]-1)&0xffffffff),w[63])
            t1_iv4 = add(c,t1_iv4_m1,const(1))
            t1_m1 = add(c,t1_iv4,const((-IV[4]-1)&0xffffffff))
            t1 = add(c,t1_m1,const(1))
            if round_cuts:
                c.checkpoint('round-63-T1iv4m1', [t1_iv4_m1])
                c.checkpoint('round-63-T1iv4', [t1_iv4])
                c.checkpoint('round-63-T1m1', [t1_m1])
                c.checkpoint('round-63-T1', [t1])
        else:
            t1_m1 = add(c,h,s1,ch,const((K[t]-1)&0xffffffff),w[t])
            t1 = add(c,t1_m1,const(1))
            if round_cuts:
                c.checkpoint('round-%02d-T1m1' % t, [t1_m1])
                c.checkpoint('round-%02d-T1' % t, [t1])
        t2 = add(c,s0,maj)
        state = [add(c,t1,t2),a,b,cc,add(c,d,t1),e,f,g]
        if round_cuts:
            c.checkpoint('round-%02d' % t, state)
    result = []
    for i in range(8):
        word = add(c, initial[i], state[i])
        c.checkpoint('feed-forward-%d' % i, [word])
        result.extend(word)
    order = list(range(256)) if variable else [96,64,160,161]+[i for i in range(256) if i not in (96,64,160,161)]
    c.outputs = [result[i] for i in order]
    return c


def reference_perm(kind):
    n = 320 if kind == 'ascon' else 1600
    c = Circuit([f'x{i}' for i in range(n)])
    s = [list(range(2+64*i,2+64*(i+1))) for i in range(n//64)]
    for r in range(12 if kind == 'ascon' else 24):
        if kind == 'ascon':
            rc = 0xf0 - 15*r
            s[2] = [-x if rc>>z&1 else x for z,x in enumerate(s[2])]
            u = [[] for _ in range(5)]
            for z in range(64):
                a,b,d,e,f = [lane[z] for lane in s]
                a,f,d = c.xor(a,f),c.xor(f,e),c.xor(d,b)
                v = [a,b,d,e,f]
                v = [c.xor(v[i], c.land(-v[(i+1)%5],v[(i+2)%5])) for i in range(5)]
                v[1] = c.xor(v[1],v[0]); v[0] = c.xor(v[0],v[4])
                v[3] = c.xor(v[3],v[2]); v[2] = -v[2]
                for i in range(5): u[i].append(v[i])
            s = [[c.xor(u[i][z],u[i][(z+a)%64],u[i][(z+b)%64]) for z in range(64)]
                 for i,(a,b) in enumerate([(19,28),(61,39),(1,6),(10,17),(7,41)])]
        else:
            col = [[c.xor(*(s[x+5*y][z] for y in range(5))) for z in range(64)] for x in range(5)]
            d = [[c.xor(col[(x-1)%5][z],col[(x+1)%5][(z-1)%64]) for z in range(64)] for x in range(5)]
            b = [None]*25
            for x in range(5):
                for y in range(5):
                    lane = [c.xor(s[x+5*y][z],d[x][z]) for z in range(64)]
                    b[y+5*((2*x+3*y)%5)] = [lane[(z-RHO[x][y])%64] for z in range(64)]
            s = [[c.xor(b[x+5*y][z],c.land(-b[(x+1)%5+5*y][z],b[(x+2)%5+5*y][z]))
                  for z in range(64)] for y in range(5) for x in range(5)]
            s[0] = [-v if RC[r]>>z&1 else v for z,v in enumerate(s[0])]
        c.checkpoint('round-%02d' % r, s)
    c.outputs = [x for lane in s for x in lane]
    return c


def evaluate(c, inputs, mask=MASK):
    vals = [0,0] + list(inputs)
    for node in c.nodes[len(vals):]:
        op, args = node
        xs = [vals[abs(a)] ^ (mask if a < 0 else 0) for a in args]
        if op == 'AND': v = xs[0] & xs[1]
        elif op == 'NOT': v = xs[0] ^ mask
        else: v = xs[0] ^ xs[1] ^ (mask if op == 'XNOR' else 0)
        vals.append(v)
    return vals


def value(vals, lit, mask=MASK):
    return vals[abs(lit)] ^ (mask if lit < 0 else 0)


class CNF:
    def __init__(self):
        self.n = 0
        self.clauses = []
        self.records = []
        self.diffs = []
        self.bdd_audits = []

    def var(self):
        self.n += 1
        return self.n

    def gate(self, op, args):
        z = self.var()
        # Encoder: enumerate forbidden Boolean rows, no handwritten templates.
        start = len(self.clauses)
        for bits in itertools.product((0,1), repeat=len(args)):
            if op == 'AND': out = bits[0] & bits[1]
            elif op == 'NOT': out = 1-bits[0]
            else: out = bits[0] ^ bits[1] ^ (op == 'XNOR')
            self.clauses.append(tuple([-a if b else a for a,b in zip(args,bits)] + [z if out else -z]))
        self.records.append((op, tuple(args), z, start))
        return z

    def audit(self):
        # Independent algebraic templates. AND truth-row encoding has four
        # clauses; compare its relation to the usual three-clause encoding.
        audited = set()
        for op,args,z,start in self.records:
            a = args[0]
            b = args[1] if len(args)>1 else a
            if op == 'AND': expected = [(-a,-b,z),(a,-z),(b,-z)]
            elif op == 'NOT': expected = [(a,z),(-a,-z)]
            else:
                q = -z if op == 'XNOR' else z
                expected = [(a,b,-q),(-a,-b,-q),(a,-b,q),(-a,b,q)]
            actual = self.clauses[start:start+(1<<len(args))]
            variables = sorted({abs(x) for clause in actual+expected for x in clause})
            ren = {v:i+1 for i,v in enumerate(variables)}
            pattern = tuple(tuple(ren[abs(x)]*(1 if x>0 else -1) for x in cl) for cl in actual+expected)
            if pattern in audited: continue
            audited.add(pattern)
            for bits in itertools.product((False,True),repeat=len(variables)):
                assignment = dict(zip(variables,bits))
                def holds(clauses):
                    return all(any(assignment[abs(x)] == (x>0) for x in clause) for clause in clauses)
                require(holds(actual) == holds(expected), 'independent CNF gate audit failed')
        require(self.clauses[-1] == tuple(self.diffs), 'miter clause audit failed')

    def serialize(self):
        return ('p cnf %d %d\n' % (self.n,len(self.clauses)) +
                ''.join(' '.join(map(str,c))+' 0\n' for c in self.clauses)).encode()


def solve(cnf, folder, label, args, expected=20, timeout=None):
    cnf.clauses.append(tuple(cnf.diffs))
    cnf.audit()
    raw = cnf.serialize()
    # Independent DIMACS read-back checks counts, literals, and exact clauses.
    lines = raw.decode().splitlines()
    require(lines[0].split() == ['p','cnf',str(cnf.n),str(len(cnf.clauses))], 'DIMACS header')
    for line,clause in zip(lines[1:],cnf.clauses):
        ints = list(map(int,line.split()))
        require(ints[-1] == 0 and tuple(ints[:-1]) == clause and
                all(0 < abs(x) <= cnf.n for x in ints[:-1]), 'DIMACS read-back')
    folder.mkdir(parents=True,exist_ok=True)
    path = folder / (label+'.cnf')
    path.write_bytes(raw)
    start = time.monotonic()
    drat_path = (folder / (label+'.drat')) if (getattr(args,'drat_trim',None) and expected != 10) else None
    cmd = [str(args.kissat),str(path)] + ([str(drat_path)] if drat_path else [])
    run = subprocess.run(cmd,capture_output=True,text=True,timeout=args.timeout if timeout is None else timeout)
    elapsed = time.monotonic()-start
    (folder/(label+'.log')).write_text(run.stdout+run.stderr)
    drat_checked = False
    drat_seconds = 0.0
    drat_sha256 = None
    drat_trim_output = None
    if drat_path and run.returncode == 20:
        require(drat_path.exists(), '%s: missing DRAT proof' % label)
        drat_sha256 = digest(drat_path.read_bytes())
        dstart = time.monotonic()
        drun = subprocess.run([str(args.drat_trim),str(path),str(drat_path)],capture_output=True,text=True,timeout=args.timeout)
        drat_seconds = time.monotonic()-dstart
        drat_trim_output = next((line for line in (drun.stdout+'\n'+drun.stderr).splitlines()
                                 if line.strip() == 's VERIFIED'), None)
        require(drun.returncode == 0 and drat_trim_output is not None,
                '%s: drat-trim failed (rc=%s): %s' % (label,drun.returncode,(drun.stdout+drun.stderr)[-200:]))
        drat_checked = True
    if drat_path and drat_path.exists() and not getattr(args,'keep_drat',False):
        drat_path.unlink()
    with gzip.open(str(path)+'.gz','wb') as f: f.write(raw)
    if not getattr(args,'keep_drat',False): path.unlink()
    result = dict(label=label,status={20:'UNSAT',10:'SAT'}.get(run.returncode,'ERROR'),
                  exit_code=run.returncode,seconds=elapsed,variables=cnf.n,clauses=len(cnf.clauses),
                  cnf_sha256=digest(raw),cnf_audit=True,drat_checked=drat_checked,
                  drat_trim_output=drat_trim_output,bdd_lemmas_injected=len(cnf.bdd_audits),
                  bdd_reductions=cnf.bdd_audits,artifact=str(folder/(label+'.cnf.gz')))
    if drat_checked:
        result.update(drat_seconds=drat_seconds,drat_sha256=drat_sha256)
    if run.returncode == 10:
        assignment = {}
        for line in run.stdout.splitlines():
            if line.startswith('v '):
                for x in map(int,line.split()[1:]):
                    if x: assignment[abs(x)] = x>0
        require(all(any(assignment.get(abs(x)) == (x>0) for x in clause) for clause in cnf.clauses), 'SAT model invalid')
        result['model_cnf_verified'] = True
        result['model'] = assignment
    require(run.returncode in (10,20) if expected is None else run.returncode == expected,
            '%s: expected %s, got %s' % (label,expected,run.returncode))
    return result


class BDDMismatch(ValueError):
    pass


def discover(c, r):
    require(c.inputs == r.inputs, 'initial input mapping mismatch')
    require(len(c.outputs) == len(r.outputs), 'output count mismatch')
    rng = random.Random(0xCEC2026)
    # Repeat each structured 32-bit word across the block: constants,
    # alternating bits, walking ones/zeros, and carry chains of every length.
    # The remaining 1,916 lanes are independent random blocks. Signatures only
    # propose identities; no number of simulation lanes establishes a lemma.
    patterns = [0, 0xffffffff, 0x55555555, 0xaaaaaaaa]
    for bit in range(32):
        patterns.extend((1<<bit, 0xffffffff^(1<<bit),
                         (1<<bit)-1, 0xffffffff^((1<<bit)-1)))
    random_lanes = SIMULATION_LANES - len(patterns)
    structured = [sum(((word>>bit)&1)<<lane for lane,word in enumerate(patterns))
                  for bit in range(32)]
    ins = [(rng.getrandbits(random_lanes)<<len(patterns)) | structured[i%32]
           for i in range(len(c.inputs))]
    mask = MASK
    cv, rv = evaluate(c,ins,mask), evaluate(r,ins,mask)
    require([value(cv,x,mask) for x in c.outputs] == [value(rv,x,mask) for x in r.outputs], 'discovery output mismatch')
    matches = {}
    candidate = {}
    for i in range(1,len(cv)):
        candidate.setdefault(cv[i],[]).append(i)
        candidate.setdefault(cv[i]^mask,[]).append(-i)
    checkpoints = []
    c.match_stage = {}
    c.pair_stage = {}
    def stage(label):
        if label.startswith('W['):
            return 2*int(label.split(']')[0][2:]) + (0 if '-sigma' in label else 1)
        if label.startswith('round-'):
            parts=label.split('-')
            sub = 2 if len(parts)==2 else (1 if parts[2].startswith('T1') else 0)
            return 200+3*int(parts[1])+sub
        return 400+int(label.rsplit('-',1)[1])
    pairs = {(i,j) for i,j in matches.items()}
    for label,bits in r.checkpoints:
        if '-T1' in label:
            matched_cnt = sum(1 for bit in bits if candidate.get(value(rv,bit,mask)))
            if matched_cnt < 28:
                continue
        wires = []
        for bit in bits:
            options = candidate.get(value(rv,bit,mask),[])
            wire = None
            for proposal in options:
                pair=(abs(proposal),bit if proposal>0 else -bit)
                c.pair_stage.setdefault(pair,stage(label))
                wire=proposal
                break
            if wire is not None:
                # This exact reference bit, not just its simulated canonical alias,
                # receives its own proof obligation.
                pair=(abs(wire), bit if wire>0 else -bit)
                pairs.add(pair)
                c.pair_stage.setdefault(pair,stage(label))
                if abs(wire)>len(c.inputs)+1:
                    matches.setdefault(abs(wire), bit if wire>0 else -bit)
                    c.match_stage.setdefault(abs(wire),stage(label))
                wires.append(dict(wire=c.names[abs(wire)] if abs(wire)>1 else None,constant_value=int(wire<0) if abs(wire)==1 else None,complement=wire<0,
                                  reference_literal=bit, candidate_id=abs(wire)))
            else: wires.append(None)
        checkpoints.append(dict(label=label,wires=wires,missing=sum(x is None for x in wires)))
    pairs.update(zip(c.outputs,r.outputs))
    # Inputs/constants are base facts; every other proposed identity is proved.
    pairs = sorted(pairs,key=lambda p:(abs(p[1]),p[0],p[1]))
    return matches,pairs,checkpoints


def obligation(c,r,matches,pair,cnf,mutate=False,pure_sat=False):
    ci,ri = pair
    limit = abs(ri)
    target_stage=c.pair_stage.get(pair,1000)
    allowed={k:v for k,v in matches.items() if k<ci and abs(v)<limit and c.match_stage[k]<target_stage}
    # Hash-consing/constant propagation can reuse an earlier checkpoint
    # inside only one implementation (e.g. Ch's AND inside a later Maj).
    # Such a one-sided cut loses a relation needed by the other cone.
    # Expand unmatched boundaries until both cones reach the same frontier.
    def frontier(circuit, root, cuts):
        seen, reached = set(), set()
        stack = [abs(root)]
        while stack:
            node = stack.pop()
            if node in seen: continue
            seen.add(node)
            if node < len(circuit.inputs)+2: continue
            if node in cuts:
                reached.add(abs(cuts[node]))
            else:
                stack.extend(abs(x) for x in circuit.nodes[node][1])
        return reached
    while True:
        refs = {abs(v) for v in allowed.values()}
        common = frontier(c,ci,allowed) & frontier(r,ri,{v:v for v in refs})
        trimmed = {k:v for k,v in allowed.items()
                   if abs(v) < len(r.inputs)+2 or abs(v) in common}
        if trimmed == allowed: break
        allowed = trimmed
    refs = {abs(v) for v in allowed.values()}
    shared = {}
    leaves = {}
    def fresh(key):
        if key not in shared: shared[key] = cnf.var()
        return shared[key]
    false = fresh(('constant',))
    cnf.clauses.append((-false,))
    def encode(circuit,root,side):
        memo = {1:false}
        stack = [(abs(root),False)]
        while stack:
            node,ready = stack.pop()
            if node in memo: continue
            if node < len(circuit.inputs)+2:
                memo[node] = fresh(('input',node))
                leaves[(side,node)] = memo[node]
                continue
            match = allowed.get(node) if side == 'c' else node
            eligible = (node<ci and match is not None and abs(match)<limit) if side=='c' else (node<limit and node in refs)
            if eligible:
                key = ('constant',) if abs(match)==1 else (('input',abs(match)) if abs(match)<len(r.inputs)+2 else ('cut',abs(match)))
                memo[node] = fresh(key) * (-1 if match<0 else 1)
                leaves[(side,node)] = memo[node]
                continue
            op,operands = circuit.nodes[node]
            if not ready:
                stack.append((node,True))
                stack.extend((abs(x),False) for x in operands if abs(x) not in memo)
            else:
                xs = [memo[abs(x)] * (-1 if x<0 else 1) for x in operands]
                if mutate and side=='c' and node==ci:
                    require(op in ('XOR','XNOR'), 'negative control requires affine gate')
                    op = 'XNOR' if op=='XOR' else 'XOR'
                memo[node] = cnf.gate(op,xs)
        return memo[abs(root)] * (-1 if root<0 else 1),memo
    a,cm = encode(c,ci,'c')
    b,rm = encode(r,ri,'r')
    if not pure_sat and not mutate and len(c.inputs) in (512,768):
        bdd_check(c,r,matches,allowed,ci,ri,leaves,cnf,a,b)
    cnf.diffs.append(cnf.gate('XOR',(a,b)))
    return a,b,leaves,cm,rm


def prove_pairs(c,r,matches,pairs,folder,args,pure_sat=None):
    """Discard optional failed proposals, then reprove every surviving pair.

    A failed abstract cone need not imply a primary-input counterexample.
    Removing its cut expands downstream cones. Restarting also invalidates any
    earlier batch that used the removed proposal; only the final pass is proof.
    """
    if pure_sat is None: pure_sat = bool(getattr(args,'pure_sat',False))
    outputs = set(zip(c.outputs,r.outputs))
    rejected = []
    attempt = 0
    while True:
        require(outputs <= set(pairs), 'missing primary output obligation')
        batches = []
        failed = []
        def run_batch(batch, label, mode, timeout=None):
            cnf = CNF()
            for pair in batch:
                try:
                    obligation(c,r,matches,pair,cnf,pure_sat=mode)
                except BDDMismatch as exc:
                    require(pair not in outputs, 'primary output verification failed: '+str(exc))
                    failed.append((pair,str(exc)))
            # Discard partial CNFs and restart after removing optional cuts.
            if failed: return
            proof = solve(cnf,folder,label,args,expected=None,timeout=timeout)
            if proof['status'] == 'SAT':
                for index,pair in enumerate(batch):
                    single = CNF()
                    obligation(c,r,matches,pair,single,pure_sat=mode)
                    witness = solve(single,folder,label+'-pair-%03d' % index,args,expected=None)
                    if witness['status'] == 'SAT':
                        reason = 'SAT counterexample: '+witness['artifact']
                        require(pair not in outputs, 'primary output verification failed: '+reason)
                        failed.append((pair,reason))
                require(failed, 'SAT batch without a failing obligation')
                return
            require(proof['status'] == 'UNSAT', 'batch did not return UNSAT')
            require(not getattr(args,'drat_trim',None) or proof.get('drat_checked'),
                    'batch lacks verified DRAT proof')
            lemmas = len(cnf.bdd_audits)
            require(not mode or lemmas == 0, 'pure SAT injected ROBDD lemmas')
            proof.update(obligations=[[c.names[x],y] for x,y in batch],
                         pure_sat_obligations=len(batch) if not lemmas else 0,
                         bdd_assisted_obligations=len(batch) if lemmas else 0,
                         bdd_lemmas_injected=lemmas)
            batches.append(proof)

        for offset in range(0,len(pairs),args.batch):
            batch = pairs[offset:offset+args.batch]
            label = 'pass-%03d-batch-%05d' % (attempt,offset//args.batch)
            if getattr(args,'hybrid_sat',False):
                try:
                    run_batch(batch,label+'-pure',True,args.pure_sat_timeout)
                except subprocess.TimeoutExpired:
                    size = 16 if len(batch)>16 else 1
                    for index in range(0,len(batch),size):
                        sub = batch[index:index+size]
                        sublabel = label+'-sub-%03d' % (index//size)
                        try:
                            run_batch(sub,sublabel+'-pure',True,min(1.5,args.pure_sat_timeout))
                        except subprocess.TimeoutExpired:
                            run_batch(sub,sublabel+'-bdd',False)
                        if failed: break
            else:
                run_batch(batch,label,pure_sat)
            if failed: break
            if offset % (args.batch*20) == 0:
                print(' ',offset,'/',len(pairs),'UNSAT',flush=True)
        if not failed:
            return batches,rejected
        for pair,reason in failed:
            ci,ri = pair
            rejected.append(dict(wire=c.names[ci],reference_literal=ri,reason=reason))
            print('  discarding optional cut pair',c.names[ci],ri,reason,flush=True)
            if matches.get(ci) == ri:
                del matches[ci]
        rejected_pairs = {pair for pair,_ in failed}
        pairs[:] = [pair for pair in pairs if pair not in rejected_pairs]
        # Force fresh exact-cone memo tables after changing the abstraction.
        c.bdd_context = None
        attempt += 1


def obligation_totals(result, records):
    for key in ('pure_sat_obligations','bdd_assisted_obligations'):
        result[key] = sum(record.get(key,0) for record in records)
    total = result['pure_sat_obligations'] + result['bdd_assisted_obligations']
    result['pure_sat_fraction'] = round(result['pure_sat_obligations']/total,6) if total else 0.0


def proof_method(pure_sat,hybrid_sat=False):
    if hybrid_sat:
        return 'Parsed saved circuits; semantic cut-point induction; hybrid pure Tseitin SAT + DRAT (zero ROBDD lemmas on pure-SAT subset) with exact ROBDD fallback on hard carry-save cones'
    if pure_sat:
        return 'Parsed saved circuits; semantic cut-point induction; pure Tseitin SAT + DRAT (zero ROBDD lemmas)'
    return 'Parsed saved circuits; semantic cut-point induction; ROBDD-assisted Tseitin SAT + DRAT for SHA-256, pure Tseitin SAT + DRAT for permutations'


def check_file(path,args,pure_sat=None):
    if pure_sat is None: pure_sat = bool(getattr(args,'pure_sat',False))
    start = time.monotonic()
    c = parse(path)
    kind = 'sha256' if path.name.startswith('sha') else ('ascon' if path.name.startswith('ascon') else 'keccak')
    r = reference_sha(len(c.inputs)==768) if kind=='sha256' else reference_perm(kind)
    matches,pairs,checkpoints = discover(c,r)
    print(path.name, 'gates',len(c.nodes)-len(c.inputs)-2,'lemmas',len(pairs),
          'missing checkpoint bits',sum(p['missing'] for p in checkpoints),flush=True)
    folder = args.out / path.stem
    result = dict(file=str(path.relative_to(ROOT)),sha256=c.file_sha256,kind=kind,
                  pure_sat=pure_sat,method=proof_method(pure_sat,getattr(args,'hybrid_sat',False)),
                  hybrid_sat=bool(getattr(args,'hybrid_sat',False)),
                  pure_sat_obligations=0,bdd_assisted_obligations=0,pure_sat_fraction=0.0,
                  bdd_lemmas_injected=0,
                  input_bits=len(c.inputs),universal_domain='2^%d' % len(c.inputs),
                  status='RUNNING',initial_input_mapping=c.inputs,
                  output_mapping=[dict(wire=c.names[x],reference_literal=y) for x,y in zip(c.outputs,r.outputs)],
                  checkpoints=checkpoints,batches=[],lemmas=len(pairs),
                  cut_points=[dict(wire=c.names[x],reference_literal=y,stage=c.match_stage[x],source_line=c.lines[x],gate=c.nodes[x][0],operands=[c.names[a] for a in c.nodes[x][1]]) for x,y in matches.items()])
    write_json(folder/'certificate.json',result)
    result['batches'],result['rejected_cut_pairs'] = prove_pairs(c,r,matches,pairs,folder,args,pure_sat=pure_sat)
    result['bdd_lemmas_injected'] = sum(b['bdd_lemmas_injected'] for b in result['batches'])
    obligation_totals(result,result['batches'])
    result['lemmas'] = len(pairs)
    cut_names = {c.names[x] for x in matches}
    result['cut_points'] = [p for p in result['cut_points'] if p['wire'] in cut_names]
    proved = set(pairs)
    # Every reported physical checkpoint bit has an explicit proved pair.
    # Missing physical bits cannot be represented as wire lemmas.
    for checkpoint in checkpoints:
        for i,wire in enumerate(checkpoint['wires']):
            if wire is not None:
                pair = (wire['candidate_id'],wire['reference_literal'] * (-1 if wire['complement'] else 1))
                if pair not in proved: checkpoint['wires'][i] = None
        checkpoint['missing'] = sum(w is None for w in checkpoint['wires'])
        checkpoint['status'] = 'UNSAT' if not checkpoint['missing'] else 'FUSED_BOUNDARY_PROVED_THROUGH_FEED_FORWARD'
        if checkpoint['missing']:
            checkpoint['explanation']='No proved physical wire pair is available for these bits; downstream obligations include the uncut logic and all primary outputs are proved universally.'
    require(digest(circuit_bytes(path))==c.file_sha256,'saved file changed during proof')
    all_drat = bool(getattr(args,'drat_trim',None)) and all(b.get('drat_checked') for b in result['batches'])
    robdd_note = ' plus exact ROBDD Shannon reduction' if result['bdd_lemmas_injected'] else ''
    trust = (('Kissat UNSAT + drat-trim verified + independent CNF audit' + robdd_note) if all_drat
             else ('Kissat exit 20 plus independent CNF audit' + robdd_note + '; no DRAT checker'))
    result.update(status='UNIVERSALLY_EQUIVALENT',seconds=time.monotonic()-start,
                  drat_checked=all_drat,
                  checker_sha256=digest(Path(__file__).read_bytes()),
                  python_version=sys.version.split()[0],
                  continuity='All cones read parsed SSA operands; cuts require strictly earlier nodes in both DAGs; all output pairs proved',
                  proof_trust=trust)
    if all_drat:
        result['drat_trim_sha256'] = digest(args.drat_trim.read_bytes())
    write_json(folder/'certificate.json',result)
    return result,c,r,matches,pairs


def deep_control_pairs(c, pairs):
    return [(x,y) for x,y in pairs if x > len(c.inputs)+5000 and c.nodes[x][0] in ('XOR','XNOR')]


def deep_sat_control_only(path, args):
    c = parse(path)
    require(len(c.inputs) in (512,768), 'deep SAT control requires a SHA-256 circuit')
    r = reference_sha(len(c.inputs)==768)
    matches,pairs,_ = discover(c,r)
    deep_pairs = deep_control_pairs(c,pairs)
    require(deep_pairs, 'no deep XOR/XNOR cut pair found')
    pair = deep_pairs[len(deep_pairs)//2]
    cnf = CNF()
    a,b,leaves,_,_ = obligation(c,r,matches,pair,cnf,mutate=True,pure_sat=True)
    require(not cnf.bdd_audits, 'deep SAT control injected ROBDD lemmas')
    result = solve(cnf,args.out,'sha256_deep_sat',args,expected=10)
    model = result.pop('model')
    def bit(lit): return int(model[abs(lit)] == (lit>0))
    # Interpret source gates independently, taking only frontier values from
    # Kissat. Internal cut values need not correspond to reachable SHA states.
    def replay(circuit,root,side):
        vals = {1:0}
        vals.update({node:bit(lit) for (s,node),lit in leaves.items() if s==side})
        stack = [(abs(root),False)]
        while stack:
            node,ready = stack.pop()
            if node in vals: continue
            op,operands = circuit.nodes[node]
            if not ready:
                stack.append((node,True))
                stack.extend((abs(x),False) for x in operands if abs(x) not in vals)
                continue
            xs = [vals[abs(x)] ^ (x<0) for x in operands]
            if side=='c' and node==pair[0]: op='XNOR' if op=='XOR' else 'XOR'
            vals[node] = (xs[0]&xs[1]) if op=='AND' else (1-xs[0] if op=='NOT' else xs[0]^xs[1]^(op=='XNOR'))
        return vals[abs(root)] ^ (root<0)
    got,want = replay(c,pair[0],'c'),replay(r,pair[1],'r')
    require(got != want and got==bit(a) and want==bit(b), 'deep SAT cone model replay failed')
    primary = [((i*17 + 3) >> (i % 5)) & 1 for i in range(len(c.inputs))]
    original = c.nodes[pair[0]]
    c.nodes[pair[0]] = ('XNOR' if original[0]=='XOR' else 'XOR',original[1])
    try:
        mutated = evaluate(c,primary,1)
    finally:
        c.nodes[pair[0]] = original
    reference = evaluate(r,primary,1)
    expected = [value(reference,x,1) for x in r.outputs]
    actual = [value(mutated,x,1) for x in c.outputs]
    require(actual != expected, 'deep mutation did not propagate to primary outputs')
    require(digest(circuit_bytes(path))==c.file_sha256, 'saved file changed during control')
    result.update(sat_model_verified=True,bdd_lemmas_injected=0,pure_sat=True,
                  gate=c.names[pair[0]],source_line=c.lines[pair[0]],
                  original_op=original[0],mutation='XOR <-> XNOR',
                  cone_leaf_assignments=[dict(side=s,wire=(c if s=='c' else r).names[n],
                                              cnf_literal=lit,value=bit(lit))
                                         for (s,n),lit in leaves.items()],
                  primary_input_bits=''.join(map(str,primary)),
                  reference_output_bits=''.join(map(str,expected)),
                  mutated_output_bits=''.join(map(str,actual)),
                  full_circuit_counterexample_verified=True,
                  primary_input_source='independent concrete vector; not the abstract cone SAT model',
                  circuit_sha256=c.file_sha256,checker_sha256=digest(Path(__file__).read_bytes()),
                  kissat_version=subprocess.check_output([str(args.kissat),'--version'],text=True).strip(),
                  kissat_sha256=digest(args.kissat.read_bytes()))
    write_json(args.out/'sha256_deep_sat.json',result)
    return result


def verify_drat_bundle(folder, args):
    require(args.drat_trim is not None, '--verify-drat-bundle requires --drat-trim')
    require(folder.is_dir(), 'DRAT bundle directory does not exist')
    proofs = sorted(folder.rglob('*.drat'))
    require(proofs, 'DRAT bundle contains no proofs')
    verified = []
    with tempfile.TemporaryDirectory(prefix='cec-drat-') as tmp:
        for proof in proofs:
            source = proof.with_suffix('.cnf')
            if source.is_file():
                raw = source.read_bytes()
            else:
                source = proof.with_suffix('.cnf.gz')
                require(source.is_file(), 'missing CNF for '+str(proof))
                raw = gzip.decompress(source.read_bytes())
            # Use the same bytes for hashing and checking, including gzip input.
            cnf = Path(tmp)/'replay.cnf'
            cnf.write_bytes(raw)
            run = subprocess.run([str(args.drat_trim),str(cnf),str(proof)],
                                 capture_output=True,text=True,timeout=args.timeout)
            require(run.returncode==0 and 's VERIFIED' in
                    [line.strip() for line in (run.stdout+'\n'+run.stderr).splitlines()],
                    'DRAT verification failed for %s (rc=%s): %s' %
                    (proof,run.returncode,(run.stdout+run.stderr)[-200:]))
            verified.append(dict(proof=str(proof.relative_to(folder)),
                                 cnf=str(source.relative_to(folder)),
                                 cnf_sha256=digest(raw),drat_sha256=digest(proof.read_bytes())))
    return dict(status='VERIFIED',verified_proof_count=len(verified),proofs=verified,
                checker_sha256=digest(Path(__file__).read_bytes()),
                drat_trim_sha256=digest(args.drat_trim.read_bytes()))


def negative_control(c,r,matches,pairs,kind,args,pure_sat=None,circuit_sha256=None):
    if pure_sat is None: pure_sat = bool(getattr(args,'pure_sat',False))
    if circuit_sha256 is None: circuit_sha256 = c.file_sha256
    pair = next((x,y) for x,y in pairs if x>len(c.inputs)+1 and c.nodes[x][0] in ('XOR','XNOR'))
    cnf = CNF()
    a,b,leaves,cm,rm = obligation(c,r,matches,pair,cnf,mutate=True,pure_sat=pure_sat)
    result = solve(cnf,args.out/'negative-controls',kind,args,10)
    model = result.pop('model')
    def bit(lit): return int(model[abs(lit)] == (lit>0))
    # Independent cone interpreter, using model values ONLY at free cut inputs.
    def replay(circuit,root,side):
        vals = {1:0}
        for (s,node),lit in leaves.items():
            if s==side: vals[node]=bit(lit)
        stack = [(abs(root),False)]
        while stack:
            node,ready = stack.pop()
            if node in vals: continue
            op,xs = circuit.nodes[node]
            if not ready:
                stack.append((node,True))
                stack.extend((abs(x),False) for x in xs if abs(x) not in vals)
            else:
                v = [vals[abs(x)] ^ (x<0) for x in xs]
                if side=='c' and node==pair[0]: op='XNOR' if op=='XOR' else 'XOR'
                vals[node] = (v[0]&v[1]) if op=='AND' else (1-v[0] if op=='NOT' else v[0]^v[1]^(op=='XNOR'))
        return vals[abs(root)] ^ (root<0)
    got,want = replay(c,pair[0],'c'),replay(r,pair[1],'r')
    require(got!=want and got==bit(a) and want==bit(b), 'counterexample replay failed')
    # Replay the actual one-gate mutation through the ENTIRE saved circuit.
    require(all(n<len(c.inputs)+2 for side,n in leaves), 'negative control must use primary inputs')
    primary = [0]*len(c.inputs)
    for (side,n),lit in leaves.items(): primary[n-2]=bit(lit)
    original = c.nodes[pair[0]]
    c.nodes[pair[0]] = ('XNOR' if original[0]=='XOR' else 'XOR',original[1])
    mutated = evaluate(c,primary,1)
    c.nodes[pair[0]] = original
    reference_values = evaluate(r,primary,1)
    actual = [value(mutated,x,1) for x in c.outputs]
    expected = [value(reference_values,x,1) for x in r.outputs]
    require(actual != expected, 'negative control did not reach circuit outputs')
    result.update(circuit_sha256=circuit_sha256,checker_sha256=digest(Path(__file__).read_bytes()),
                  pure_sat=pure_sat,hybrid_sat=bool(getattr(args,'hybrid_sat',False)),
                  full_circuit_counterexample_verified=True,
                  primary_input_bits=primary,mutated_output_bits=actual,reference_output_bits=expected,
                  gate=c.names[pair[0]],source_line=c.lines[pair[0]],
                  original_op=c.nodes[pair[0]][0],mutation='XOR <-> XNOR',
                  counterexample_replayed=True,candidate_value=got,reference_value=want,
                  scope='local SAT counterexample with complete mutated saved-circuit output replay',
                  inputs=[dict(side=s,wire=(c if s=='c' else r).names[n],value=bit(l)) for (s,n),l in leaves.items()])
    write_json(args.out/'negative-controls'/(kind+'.json'),result)
    if kind == 'sha256':
        # Deep mid-round control using the selected proof mode and full output replay.
        deep_pairs = deep_control_pairs(c,pairs)
        if deep_pairs:
            dp = deep_pairs[len(deep_pairs)//2]
            c.bdd_context = None
            d_cnf = CNF()
            orig = c.nodes[dp[0]]
            c.nodes[dp[0]] = ('XNOR' if orig[0]=='XOR' else 'XOR', orig[1])
            try:
                if pure_sat:
                    # Expand all cuts: the model must describe actual primary
                    # inputs, not potentially unreachable abstract cut values.
                    _,_,d_leaves,_,_ = obligation(c,r,{},dp,d_cnf,pure_sat=True)
                    deep_res = solve(d_cnf,args.out/'negative-controls','sha256_deep_sat',args,expected=10)
                    model = deep_res.pop('model')
                    vec = [0]*len(c.inputs)
                    for (_,node),lit in d_leaves.items():
                        require(2 <= node < len(c.inputs)+2, 'deep SAT witness must use primary inputs')
                        vec[node-2] = int(model[abs(lit)] == (lit>0))
                else:
                    try:
                        obligation(c,r,matches,dp,d_cnf,pure_sat=False)
                    except BDDMismatch as exc:
                        deep_res = dict(label='sha256_deep_bdd',status='DETECTED_BDD_MISMATCH',
                                        bdd_mismatch=str(exc))
                    else:
                        raise ValueError('deep SHA-256 negative control did not trigger BDDMismatch')
                    vec = [((i*17 + 3) >> (i % 5)) & 1 for i in range(len(c.inputs))]
                mutated_values = evaluate(c,vec,1)
                m_out = [value(mutated_values,x,1) for x in c.outputs]
            finally:
                c.nodes[dp[0]] = orig
            reference_values = evaluate(r,vec,1)
            r_out = [value(reference_values,x,1) for x in r.outputs]
            require(m_out != r_out, 'deep SHA-256 mutation did not propagate to primary outputs')
            deep_res.update(gate=c.names[dp[0]],source_line=c.lines[dp[0]],
                            original_op=orig[0],mutation='XOR <-> XNOR',pure_sat=pure_sat,
                            hybrid_sat=bool(getattr(args,'hybrid_sat',False)),
                            primary_input_bits=''.join(str(b) for b in vec),
                            reference_output_bits=''.join(str(b) for b in r_out),
                            mutated_output_bits=''.join(str(b) for b in m_out),
                            circuit_sha256=circuit_sha256,
                            checker_sha256=digest(Path(__file__).read_bytes()),
                            full_circuit_counterexample_verified=True,
                            scope=('deep mid-round one-gate mutation caught by ' +
                                   ('pure Tseitin SAT' if pure_sat else 'exact ROBDD + symmetric-frontier path') +
                                   ' and confirmed on full mutated circuit outputs'))
            write_json(args.out/'negative-controls'/(deep_res['label']+'.json'),deep_res)
            result['deep_sat_control' if pure_sat else 'deep_bdd_control'] = deep_res
            write_json(args.out/'negative-controls'/(kind+'.json'),result)
    return result


def default_files():
    return sorted((ROOT/'circuits/track8_sha256').glob('*.slp.gz')) + sorted((ROOT/'circuits/track9_permutations').glob('*.slp.gz'))


class BDD:
    """Reduced ordered BDDs; exact Shannon expansion, never simulation."""
    def __init__(self):
        self.nodes = [None,None]
        self.unique = {}
        self.cache = {}

    def node(self,var,low,high):
        if low == high: return low
        key = (var,low,high)
        if key not in self.unique:
            self.unique[key] = len(self.nodes)
            self.nodes.append(key)
        return self.unique[key]

    def apply(self,op,a,b):
        if a>b: a,b=b,a
        key = (op,a,b)
        if key in self.cache: return self.cache[key]
        if op=='AND':
            if a==0: return 0
            if a==1 or a==b: return b
        else:
            if a==0: return b
            if a==b: return 0
        if b<=1: return (a&b) if op=='AND' else (a^b)
        va = self.nodes[a][0] if a>1 else 10**9
        vb = self.nodes[b][0] if b>1 else 10**9
        var = min(va,vb)
        al,ah = self.nodes[a][1:] if va==var else (a,a)
        bl,bh = self.nodes[b][1:] if vb==var else (b,b)
        low = self.apply(op,al,bl); high = self.apply(op,ah,bh)
        out = self.node(var,low,high)
        self.cache[key] = out
        return out


def bdd_check(c,r,matches,allowed,ci,ri,leaves,cnf,a,b):
    if not hasattr(r,'bit_positions'):
        r.bit_positions = {}
        for _,bits in r.checkpoints:
            for j,x in enumerate(bits): r.bit_positions[abs(x)] = j%32
    # Reuse exact intermediate functions only when the ENTIRE abstraction
    # frontier is identical. A new frontier invalidates both source memo tables.
    signature=tuple(sorted(allowed.items()))
    context=getattr(c,'bdd_context',None)
    if context is None or context[0]!=signature:
        context=(signature,BDD(),{1:0},{1:0},{0:digest(b'false'),1:digest(b'true')})
        c.bdd_context=context
    _,bdd,cv,rv,hashes=context
    refs={abs(x) for x in allowed.values()}
    source_gates=0
    def invert(x):return bdd.apply('XOR',x,1)
    def atom(ref):
        pos=(ref-2)%32 if ref<len(r.inputs)+2 else r.bit_positions.get(ref,0)
        return bdd.node(pos*len(r.nodes)+ref,0,1)
    def evaluate_cone(circuit,root,side,vals):
        nonlocal source_gates
        stack=[(abs(root),False)]
        while stack:
            node,ready=stack.pop()
            if node in vals:continue
            if node<len(circuit.inputs)+2:
                vals[node]=atom(node)
                continue
            cut=allowed.get(node) if side=='c' else (node if node in refs else None)
            if cut is not None:
                v=atom(abs(cut));vals[node]=invert(v) if cut<0 else v
                continue
            op,operands=circuit.nodes[node]
            if not ready:
                stack.append((node,True))
                stack.extend((abs(x),False) for x in operands if abs(x) not in vals)
            else:
                xs=[invert(vals[abs(x)]) if x<0 else vals[abs(x)] for x in operands]
                if op=='NOT':v=invert(xs[0])
                else:
                    v=bdd.apply('AND' if op=='AND' else 'XOR',*xs)
                    if op=='XNOR':v=invert(v)
                vals[node]=v;source_gates+=1
        return invert(vals[abs(root)]) if root<0 else vals[abs(root)]
    left=evaluate_cone(c,ci,'c',cv);right=evaluate_cone(r,ri,'r',rv)
    if left != right:
        raise BDDMismatch('exact BDD mismatch at '+c.names[ci])
    def fingerprint(node):
        if node not in hashes:
            var,lo,hi=bdd.nodes[node]
            hashes[node]=digest((str(var)+':'+fingerprint(lo)+':'+fingerprint(hi)).encode())
        return hashes[node]
    # The redundant lemma follows from exact equality of the canonical Boolean
    # functions, not from the simulation used to propose the physical cut.
    cnf.clauses.extend([(-a,b),(a,-b)])
    cnf.bdd_audits.append(dict(candidate=c.names[ci],reference=ri,
        newly_evaluated_source_gates=source_gates,bdd_nodes=len(bdd.nodes),root=left,
        root_function_sha256=fingerprint(left),
        method='exact ROBDD Shannon reduction; redundant output-equality lemma'))


def run_job(path,args,negative):
    try:
        result,c,r,matches,pairs = check_file(path,args)
        neg = negative_control(c,r,matches,pairs,result['kind'],args,circuit_sha256=result['sha256']) if negative else None
        if neg: neg['kind']=result['kind']
        return result,neg
    except Exception as exc:
        import traceback
        traceback.print_exc()
        folder=args.out/path.stem
        cert=folder/'certificate.json'
        result=json.loads(cert.read_text()) if cert.exists() else dict(file=str(path.relative_to(ROOT)))
        result.update(status='INCOMPLETE',error=repr(exc),
                      pure_sat=bool(args.pure_sat),hybrid_sat=bool(args.hybrid_sat),method=proof_method(args.pure_sat,args.hybrid_sat))
        write_json(cert,result)
        return result,None


def self_test(args):
    # Exhaust every two-input operator including aliases/complemented literals.
    for op in ('AND','XOR','XNOR','NOT'):
        for signs in itertools.product((-1,1),repeat=2):
            f=CNF();a=f.var();b=f.var()
            z=f.gate(op,[signs[0]*a] if op=='NOT' else [signs[0]*a,signs[1]*b])
            f.diffs=[z];f.clauses.append((z,));f.audit()
    rng=random.Random(42)
    bdd=BDD(); roots=[bdd.node(i,0,1) for i in range(5)]
    tables=[sum(((x>>i)&1)<<x for x in range(32)) for i in range(5)]
    roots.extend([0,1]);tables.extend([0,(1<<32)-1])
    for _ in range(500):
        a,b=rng.randrange(len(roots)),rng.randrange(len(roots));op=rng.choice(('AND','XOR'))
        roots.append(bdd.apply(op,roots[a],roots[b]))
        tables.append((tables[a]&tables[b]) if op=='AND' else tables[a]^tables[b])
    for root,table in zip(roots,tables):
        for assignment in range(32):
            n=root
            while n>1:
                var,lo,hi=bdd.nodes[n];n=hi if assignment>>var&1 else lo
            require(n==(table>>assignment&1),'BDD exhaustive test')
    # Anchor independent bit-level SHA reference to hashlib for a padded block.
    block=b'abc'+b'\x80'+bytes(52)+(24).to_bytes(8,'big')
    words=[int.from_bytes(block[i:i+4],'big') for i in range(0,64,4)]
    ref=reference_sha(False)
    labels = {label for label,_ in ref.checkpoints}
    require(all('W[%d]' % t in labels for t in range(62)) and 'W[62]' not in labels and 'W[63]' not in labels,
            'fixed-IV schedule checkpoints missing')
    require({label for label in labels if label.startswith('round-')} ==
            {'round-%02d%s' % (t,suffix) for t in range(64)
             for suffix in ('','-Sigma1','-Sigma0','-Ch','-Maj','-T1m1','-T1')} |
            {'round-63-T1iv4m1','round-63-T1iv4'},
            'fixed-IV round checkpoint boundary')
    require(len(ref.outputs)==256, 'fixed-IV primary outputs missing')
    vals=evaluate(ref,[(w>>i)&1 for w in words for i in range(32)],1)
    output=[value(vals,x,1) for x in ref.outputs]
    order=[96,64,160,161]+[i for i in range(256) if i not in (96,64,160,161)]
    canonical=[0]*256
    for i,x in zip(order,output):canonical[i]=x
    raw=b''.join(sum(canonical[32*j+i]<<i for i in range(32)).to_bytes(4,'big') for j in range(8))
    require(raw==hashlib.sha256(b'abc').digest(),'SHA reference hashlib anchor')
    ref=reference_perm('keccak');vals=evaluate(ref,[0]*1600,1)
    lane=sum(value(vals,ref.outputs[i],1)<<i for i in range(64))
    require(lane==0xf1258f7940e1dde7,'Keccak permutation zero anchor')
    # Malformed source bytes must fail; corrupt a declaration/operand, not a metric.
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'bad.slp'
        path.write_text('begin circuit bad\nInputs: x\nOutputs: y\nInternal: t\nbegin SLP\nXOR y x missing\nend SLP\nend circuit\n')
        try:parse(path)
        except ValueError:pass
        else:raise ValueError('parser accepted undefined operand')
        # Exercise the production rejection/restart and negative-control paths
        # with an exhaustive tiny-CNF solver, without requiring external Kissat.
        from unittest.mock import patch
        from types import SimpleNamespace
        test_args = SimpleNamespace(batch=2,out=Path(tmp),pure_sat=False,hybrid_sat=False,pure_sat_timeout=3.0,keep_drat=False)
        solved_labels = []
        def exhaustive_solve(cnf,folder,label,args,expected=20,timeout=None):
            solved_labels.append(label)
            cnf.clauses.append(tuple(cnf.diffs))
            cnf.audit()
            require(cnf.n <= 12, 'self-test CNF unexpectedly large')
            model = None
            for bits in itertools.product((False,True),repeat=cnf.n):
                assignment = dict(enumerate(bits,1))
                if all(any(assignment[abs(x)] == (x>0) for x in clause) for clause in cnf.clauses):
                    model = assignment
                    break
            code = 10 if model is not None else 20
            require(expected is None or code == expected,'self-test solver unexpected result')
            result = dict(status='SAT' if code == 10 else 'UNSAT',artifact=label)
            if model is not None: result['model'] = model
            return result
        with patch.dict(globals(),solve=exhaustive_solve):
            for width,hybrid in itertools.product((2,512),(False,True)):
                test_args.hybrid_sat = hybrid
                solved_labels.clear()
                c = Circuit(['x%d' % i for i in range(width)])
                r = Circuit(c.inputs)
                ci = c.xor(2,3)
                ri = r.land(2,3)
                good = r.xor(2,3)
                # A physical output may also have an optional, wrong match.
                c.names[ci] = 'y33'
                c.outputs,r.outputs = [ci],[good]
                c.match_stage = {ci:0}
                c.pair_stage = {(ci,ri):0,(ci,-ri):0,(ci,good):1}
                # First prove a clean batch, then reject two optional aliases
                # together. The earlier clean batch must also be proved again.
                survivors = [(1,1),(2,2),(ci,good)]
                matches,pairs = {ci:ri},survivors[:2]+[(ci,ri),(ci,-ri),(ci,good)]
                batches,rejected = prove_pairs(c,r,matches,pairs,Path(tmp),test_args)
                require(pairs == survivors and not matches and len(rejected)==2,
                        'false intermediate cuts were not removed together')
                require(len(batches)==2 and all(p['status']=='UNSAT' and
                        p['artifact'].startswith('pass-001-') for p in batches),
                        'rejected proof pass leaked into certificate')
                require(any(label.startswith('pass-000-batch-00000') for label in solved_labels) and
                        any(label.startswith('pass-001-batch-00000') for label in solved_labels),
                        'earlier accepted batch was not proved from scratch')
                c.outputs,r.outputs = [ci],[ri]
                try: prove_pairs(c,r,{},[(ci,-ri),(ci,ri)],Path(tmp),test_args)
                except ValueError as exc:
                    require('primary output verification failed' in str(exc),'unexpected output failure')
                else: raise ValueError('unproved primary output accepted')
            # Force both timeout stages without invoking an external solver.
            test_args.hybrid_sat = True
            test_args.batch = 128
            c = Circuit(['x%d' % i for i in range(512)]); r = Circuit(c.inputs)
            c.outputs,r.outputs = [2],[2]
            c.match_stage,c.pair_stage = {},{}
            for count in (2,17):
                calls = []
                def timed_solve(cnf,folder,label,args,expected=20,timeout=None):
                    calls.append((label,timeout,len(cnf.bdd_audits)))
                    if label.endswith('-pure') and ('-sub-' not in label or '-sub-000-' in label):
                        require(not cnf.bdd_audits, 'pure timeout attempt injected lemmas')
                        raise subprocess.TimeoutExpired('mock solver',timeout)
                    cnf.clauses.append(tuple(cnf.diffs))
                    cnf.audit()
                    return dict(status='UNSAT',artifact=label,drat_checked=True)
                test_args.drat_trim = Path('mock-drat-trim')
                with patch.dict(globals(),solve=timed_solve):
                    batches,rejected = prove_pairs(c,r,{},[(2,2)]*count,Path(tmp),test_args)
                assisted = 1 if count == 2 else 16
                require(not rejected and len(batches)==2, 'hybrid subdivision failed')
                totals = {}
                obligation_totals(totals,batches)
                require(totals['pure_sat_obligations']==count-assisted and
                        totals['bdd_assisted_obligations']==assisted and
                        sum(b['bdd_lemmas_injected'] for b in batches)==assisted,
                        'hybrid obligation accounting failed')
                require(calls[0][1]==3.0 and calls[1][1]==1.5 and calls[2][1] is None,
                        'hybrid timeout budgets incorrect')
                require(all(b['drat_checked'] for b in batches), 'hybrid DRAT missing')
            test_args.drat_trim = None
            test_args.hybrid_sat = False
            # Reused reference subexpression: earlier AND is a checkpoint,
            # but the candidate's equivalent majority uses XOR/AND factoring.
            # Cutting that AND only on the reference side invents a free input.
            c = Circuit(['x%d' % i for i in range(512)]); r = Circuit(c.inputs)
            extra = c.land(2,3)
            ci = c.xor(4,c.land(c.xor(2,4),c.xor(3,4)))
            earlier = r.land(2,3)
            ri = r.xor(earlier,r.land(2,4),r.land(3,4))
            c.match_stage = {extra:0}
            c.pair_stage = {(ci,ri):1}
            cnf = CNF()
            obligation(c,r,{extra:earlier},(ci,ri),cnf)
            # This regression has more gates than the tiny solver's guard;
            # evaluate the encoded relation for each primary assignment.
            for pure_sat,bits in itertools.product((False,True),itertools.product((False,True),repeat=3)):
                assignment = {1:False}
                # Input allocation follows traversal, so obtain its mapping.
                probe = CNF()
                a,b,leaves,_,_ = obligation(c,r,{extra:earlier},(ci,ri),probe,pure_sat=pure_sat)
                for (side,node),lit in leaves.items():
                    require(node < 5, 'one-sided internal cut survived')
                    assignment[abs(lit)] = bits[node-2] ^ (lit<0)
                for op,operands,z,_ in probe.records:
                    xs = [assignment[abs(x)] ^ (x<0) for x in operands]
                    assignment[z] = (xs[0]&xs[1]) if op=='AND' else (not xs[0] if op=='NOT' else xs[0]^xs[1]^(op=='XNOR'))
                require((assignment[abs(a)] ^ (a<0)) == (assignment[abs(b)] ^ (b<0)),
                        'reused reference checkpoint broke majority equivalence')
                require(len(probe.bdd_audits)==(0 if pure_sat else 1), 'SHA obligation BDD mode mismatch')
                require(probe.records[-1][:2] == ('XOR',(a,b)) and
                        probe.diffs == [probe.records[-1][2]], 'exact miter missing')
                require(len(probe.clauses) == 1 + sum(1 << len(rec[1]) for rec in probe.records) +
                        (0 if pure_sat else 2), 'unexpected non-Tseitin clauses')
            # All three production negative-control invocations must still
            # return a counterexample replayed through the entire toy circuit.
            c = Circuit(['x0','x1']);r = Circuit(c.inputs)
            ci = c.xor(2,3);ri = r.xor(2,3)
            c.outputs,r.outputs = [ci],[ri]
            c.match_stage,c.pair_stage,c.lines = {},{},{ci:1}
            for kind in ('sha256','ascon','keccak'):
                negative = negative_control(c,r,{},[(ci,ri)],kind,test_args,circuit_sha256=digest(b'toy circuit'))
                require(negative['status']=='SAT' and negative['full_circuit_counterexample_verified'],
                        'one-gate corruption did not return a counterexample')
            # Exercise the standalone control without a solver binary or ROBDD.
            c = Circuit(['x%d' % i for i in range(512)]); r = Circuit(c.inputs)
            ci = c.xor(2,3); ri = r.xor(2,3)
            c.outputs,r.outputs = [ci],[ri]
            c.match_stage,c.pair_stage,c.lines = {},{},{ci:17}
            c.file_sha256 = digest(b'toy circuit')
            test_args.kissat = path
            with patch.dict(globals(),parse=lambda p:c,reference_sha=lambda variable:r,
                            discover=lambda c,r:({},[(ci,ri)],[]),
                            deep_control_pairs=lambda c,pairs:pairs,
                            circuit_bytes=lambda p:b'toy circuit',
                            BDD=lambda:require(False,'standalone control invoked ROBDD')):
                with patch.object(subprocess,'check_output',return_value='mock-kissat\n'):
                    control = deep_sat_control_only(path,test_args)
            require(control['sat_model_verified'] and control['bdd_lemmas_injected']==0 and
                    control['reference_output_bits'] != control['mutated_output_bits'] and
                    control['cone_leaf_assignments'], 'standalone deep SAT control failed')
        bundle = Path(tmp)/'bundle'
        bundle.mkdir()
        raw = b'p cnf 1 2\n1 0\n-1 0\n'
        for name in ('plain','compressed'):
            (bundle/(name+'.drat')).write_bytes(b'0\n')
        (bundle/'plain.cnf').write_bytes(raw)
        (bundle/'compressed.cnf.gz').write_bytes(gzip.compress(raw))
        test_args.drat_trim,test_args.timeout = path,1
        def mock_trim(cmd,**kwargs):
            require(cmd[0]==str(path) and Path(cmd[1]).read_bytes()==raw,
                    'DRAT replay invoked wrong tool or CNF')
            return SimpleNamespace(returncode=0,stdout='s VERIFIED\n',stderr='')
        with patch.object(subprocess,'run',side_effect=mock_trim):
            replay = verify_drat_bundle(bundle,test_args)
        require(replay['verified_proof_count']==2 and
                all(p['cnf_sha256']==digest(raw) for p in replay['proofs']), 'DRAT bundle replay failed')
        for code,output in ((1,'s VERIFIED\n'),(0,'s NOT VERIFIED\n')):
            with patch.object(subprocess,'run',return_value=SimpleNamespace(returncode=code,stdout=output,stderr='')):
                try: verify_drat_bundle(bundle,test_args)
                except ValueError: pass
                else: raise ValueError('DRAT replay accepted failed verification')
    print('PASS: CNF truth tables, exact BDD exhaustive tests, SHA/Keccak anchors, malformed-source rejection, cut rejection/output protection (SAT and hybrid), hybrid timeout fallback/accounting, three one-gate negative controls')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('files',nargs='*',type=Path)
    p.add_argument('--kissat',type=Path,default=ROOT/'tools/kissat/build/kissat')
    p.add_argument('--drat-trim',type=Path,default=None)
    p.add_argument('--out',type=Path,default=ROOT/'reports/formal-equiv-replay')
    p.add_argument('--timeout',type=float,default=120)
    p.add_argument('--batch',type=int,default=128)
    p.add_argument('--jobs',type=int,default=1)
    modes = p.add_mutually_exclusive_group()
    modes.add_argument('--pure-sat',action='store_true')
    modes.add_argument('--hybrid-sat',action='store_true')
    p.add_argument('--pure-sat-timeout',type=float,default=3.0)
    p.add_argument('--keep-drat',action='store_true')
    actions = p.add_mutually_exclusive_group()
    actions.add_argument('--self-test',action='store_true')
    actions.add_argument('--deep-sat-control-only',action='store_true')
    actions.add_argument('--verify-drat-bundle',type=Path,metavar='DIR')
    args = p.parse_args()
    args.kissat = args.kissat.resolve()
    if args.drat_trim is not None: args.drat_trim = args.drat_trim.resolve()
    require(args.batch>0, 'batch must be positive')
    require(args.pure_sat_timeout>0, 'pure SAT timeout must be positive')
    if args.self_test:
        self_test(args)
        return
    if args.verify_drat_bundle is not None:
        require(not args.files, '--verify-drat-bundle does not accept circuit files')
        print(json.dumps(verify_drat_bundle(args.verify_drat_bundle.resolve(),args),indent=2))
        return
    if args.deep_sat_control_only:
        require(len(args.files)==1 and args.files[0].name.endswith('.slp.gz'),
                '--deep-sat-control-only requires one SHA-256 .slp.gz file')
        result = deep_sat_control_only(args.files[0].resolve(),args)
        print(json.dumps(result,indent=2))
        return
    require(not args.pure_sat or args.drat_trim is not None, '--pure-sat requires --drat-trim')
    version = subprocess.check_output([str(args.kissat),'--version'],text=True).strip()
    files = [x.resolve() for x in args.files] if args.files else default_files()
    report = dict(schema=1,status='RUNNING',method=proof_method(args.pure_sat,args.hybrid_sat),
                  pure_sat=bool(args.pure_sat),hybrid_sat=bool(args.hybrid_sat),bdd_lemmas_injected=0,
                  pure_sat_obligations=0,bdd_assisted_obligations=0,pure_sat_fraction=0.0,
                  drat_checked=bool(args.drat_trim),checker_sha256=digest(Path(__file__).read_bytes()),
                  python_version=sys.version.split()[0],
                  kissat_version=version,kissat_sha256=digest(args.kissat.read_bytes()),
                  selected_files=[str(x.relative_to(ROOT)) for x in files],circuits=[],negative_controls=[])
    if args.drat_trim is not None:
        report['drat_trim_sha256'] = digest(args.drat_trim.read_bytes())
    start = time.monotonic()
    seen = set()
    jobs = []
    for path in files:
        kind = 'sha256' if path.name.startswith('sha') else ('ascon' if path.name.startswith('ascon') else 'keccak')
        jobs.append((path,args,kind not in seen))
        seen.add(kind)
    try:
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(run_job,*job) for job in jobs]
            for future in concurrent.futures.as_completed(futures):
                result,negative = future.result()
                report['circuits'].append(result)
                report['bdd_lemmas_injected'] = sum(c.get('bdd_lemmas_injected',0) for c in report['circuits'])
                obligation_totals(report,report['circuits'])
                if negative: report['negative_controls'].append(negative)
                report['circuits'].sort(key=lambda x:report['selected_files'].index(x['file']))
                write_json(args.out/'cec_certificates.json',report)
        report['status'] = ('UNIVERSALLY_EQUIVALENT' if all(x['status']=='UNIVERSALLY_EQUIVALENT' for x in report['circuits']) else 'INCOMPLETE')
    except Exception as exc:
        report.update(status='INCOMPLETE',error=repr(exc))
        raise
    finally:
        report['seconds'] = time.monotonic()-start
        write_json(args.out/'cec_certificates.json',report)
    print(report['status'],len(report['circuits']),'circuits',round(report['seconds'],2),'seconds',flush=True)
    if report['status']!='UNIVERSALLY_EQUIVALENT': sys.exit(1)


if __name__ == '__main__':
    main()
