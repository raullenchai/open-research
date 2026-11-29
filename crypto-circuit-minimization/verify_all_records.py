#!/usr/bin/env python3
"""Offline, standard-library-only audit of pinned headline artifacts.
Run from any directory: python3 -B verify_all_records.py
No optimizer imports, cached results, network, or executable circuit metadata.
Metrics are structural over all instructions, including dead gates. XNOR is
one gate, NOT one gate, wires free; input depth zero. Hashes identify bytes,
not mathematical optimality. Large compression/permutation tests are sampled.
"""
from __future__ import annotations
import argparse, gzip, collections, dataclasses, hashlib, itertools, json, pathlib, random, re, sys, time
ROOT = pathlib.Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Run without -O: verification assertions are required')
OPS = {'AND': 2, 'XOR': 2, 'XNOR': 2, 'NOT': 1, 'EQUAL': 1}

NAME = r'[A-Za-z_][A-Za-z_0-9]*'

@dataclasses.dataclass
class Gate:
    op: str
    out: str
    args: tuple[str, ...]

@dataclasses.dataclass
class Circuit:
    name: str
    inputs: list[str]
    outputs: list[str]
    internal: list[str]
    gates: list[Gate]

    def metrics(self):
        gd = dict.fromkeys(self.inputs + ['0', '1'], 0)
        ad = gd.copy()
        counts = collections.Counter(g.op for g in self.gates)
        for g in self.gates:
            gd[g.out] = (g.op != 'EQUAL') + max(gd[a] for a in g.args)
            ad[g.out] = (g.op == 'AND') + max(ad[a] for a in g.args)
        return {'AND': counts['AND'], 'AND-depth': max(ad.values(), default=0),
                'XOR': counts['XOR'], 'XNOR': counts['XNOR'], 'NOT': counts['NOT'],
                'Gates': sum(counts[op] for op in ('AND','XOR','XNOR','NOT')), 'Gate-depth': max(gd.values(), default=0)}

    def evaluate(self, inputs, mask=1):
        if len(inputs) != len(self.inputs):
            raise ValueError('input width mismatch')
        v = dict(zip(self.inputs, inputs))
        v.update({'0': 0, '1': mask})
        for g in self.gates:
            a = v[g.args[0]]
            b = v[g.args[-1]]
            v[g.out] = {'AND': lambda: a & b, 'XOR': lambda: a ^ b,
                        'XNOR': lambda: a ^ b ^ mask, 'NOT': lambda: a ^ mask, 'EQUAL': lambda: a}[g.op]()
        return v

    def affine(self):
        """Bit 0 = constant; bits 1..n = inputs; later bits = AND atoms."""
        forms = {w: 1 << (i+1) for i, w in enumerate(self.inputs)}
        forms.update({'0': 0, '1': 1})
        atoms = list(self.inputs)
        levels = dict.fromkeys(self.inputs + ['0', '1'], 0)
        ands = []
        for g in self.gates:
            levels[g.out] = max(levels[a] for a in g.args) + (g.op == 'AND')
            if g.op == 'AND':
                ands.append((g, tuple(forms[a] for a in g.args), levels[g.out]))
                atoms.append(g.out)
                forms[g.out] = 1 << len(atoms)
            else:
                forms[g.out] = forms[g.args[0]] ^ (forms[g.args[1]] if len(g.args)==2 else 0) ^ (g.op in ('XNOR','NOT'))
        return forms, atoms, levels, ands

def expand(text):
    result = []
    for token in text.split():
        if ':' not in token:
            if not re.fullmatch(NAME, token): raise ValueError(f'invalid wire {token!r}')
            result.append(token)
        else:
            m = re.fullmatch(r'([A-Za-z_][A-Za-z_0-9]*?)(\d+):([A-Za-z_][A-Za-z_0-9]*?)(\d+)', token)
            if not m or m[1] != m[3] or int(m[2]) > int(m[4]):
                raise ValueError(f'invalid range {token!r}')
            if int(m[4])-int(m[2]) > 1_000_000: raise ValueError('range too large')
            result += [m[1]+str(i) for i in range(int(m[2]), int(m[4])+1)]
    return result

def parse(path):
    return parse_text(read_circuit_bytes(path).decode('utf-8'))

def parse_text(text):
    state, decl, gates, name, seen = 'start', {}, [], '', set()
    for lineno, raw in enumerate(text.splitlines(), 1):
        # Only comments are discarded; every other token must match the grammar.
        if raw.startswith('%NCFF') and not raw.startswith('%NCFF-0.1-2026 '):
            raise ValueError('unsupported NCFF version')
        line = re.split(r'[%#]', raw, maxsplit=1)[0].strip()
        if not line: continue
        try:
            if state == 'start' and re.fullmatch(r'begin circuit [\w.+=-]+', line):
                name, state = line.split()[-1], 'decl'
            elif state == 'decl' and ':' in line:
                key, value = line.split(':', 1)
                if key not in ('Inputs','Outputs','Internal','GateSyntax') or key in decl:
                    raise ValueError('unknown or repeated declaration')
                if key == 'GateSyntax':
                    if value.strip() not in ('GateName Output Inputs','GateName Outputs Inputs'):
                        raise ValueError('unsupported GateSyntax')
                    decl[key] = value
                else: decl[key] = expand(value)
            elif state == 'decl' and line == 'begin SLP':
                if set(decl) != {'Inputs','Outputs','Internal','GateSyntax'}:
                    raise ValueError('missing declarations')
                names = decl['Inputs']+decl['Outputs']+decl['Internal']
                if len(names) != len(set(names)): raise ValueError('duplicate wire declaration')
                destinations = set(decl['Outputs']) | set(decl['Internal'])
                seen = set(decl['Inputs']) | {'0', '1'}
                state = 'slp'
            elif state == 'slp' and line == 'end SLP': state = 'end'
            elif state == 'slp':
                parts = line.split()
                if parts[0] not in OPS or len(parts) != OPS[parts[0]]+2: raise ValueError('unknown gate or wrong arity')
                op, out, *args = parts
                if out not in destinations: raise ValueError('undeclared gate destination')
                if out in seen: raise ValueError('wire assigned twice')
                if any(a not in seen for a in args): raise ValueError('undefined/forward wire (not topological)')
                gates.append(Gate(op, out, tuple(args)))
                seen.add(out)
            elif state == 'end' and line == 'end circuit': state = 'done'
            else: raise ValueError('unexpected syntax or extra circuit')
        except ValueError as e: raise ValueError(f'line {lineno}: {e}: {line}') from e
    if state != 'done': raise ValueError('truncated circuit')
    if seen - {'0', '1'} != set(decl['Inputs']+decl['Outputs']+decl['Internal']): raise ValueError('declared wire never defined')
    return Circuit(name, decl['Inputs'], decl['Outputs'], decl['Internal'], gates)

FIPS = bytes.fromhex('''
637c777bf26b6fc53001672bfed7ab76 ca82c97dfa5947f0add4a2af9ca472c0
b7fd9326363ff7cc34a5e5f171d83115 04c723c31896059a071280e2eb27b275
09832c1a1b6e5aa0523bd6b329e32f84 53d100ed20fcb15b6acbbe394a4c58cf
d0efaafb434d338545f9027f503c9fa8 51a3408f929d38f5bcb6da2110fff3d2
cd0c13ec5f974417c4a77e3d645d1973 60814fdc222a908846eeb814de5e0bdb
e0323a0a4906245cc2d3ac629195e479 e7c8376d8dd54ea96c56f4ea657aae08
ba78252e1ca6b4c6e8dd741f4bbd8b8a 703eb5664803f60e613557b986c11d9e
e1f8981169d98e949b1e87e9ce5528df 8ca1890dbfe6426841992d0fb054bb16''')

SM4_SBOX = [
    0xd6, 0x90, 0xe9, 0xfe, 0xcc, 0xe1, 0x3d, 0xb7, 0x16, 0xb6, 0x14, 0xc2, 0x28, 0xfb, 0x2c, 0x05,
    0x2b, 0x67, 0x9a, 0x76, 0x2a, 0xbe, 0x04, 0xc3, 0xaa, 0x44, 0x13, 0x26, 0x49, 0x86, 0x06, 0x99,
    0x9c, 0x42, 0x50, 0xf4, 0x91, 0xef, 0x98, 0x7a, 0x33, 0x54, 0x0b, 0x43, 0xed, 0xcf, 0xac, 0x62,
    0xe4, 0xb3, 0x1c, 0xa9, 0xc9, 0x08, 0xe8, 0x95, 0x80, 0xdf, 0x94, 0xfa, 0x75, 0x8f, 0x3f, 0xa6,
    0x47, 0x07, 0xa7, 0xfc, 0xf3, 0x73, 0x17, 0xba, 0x83, 0x59, 0x3c, 0x19, 0xe6, 0x85, 0x4f, 0xa8,
    0x68, 0x6b, 0x81, 0xb2, 0x71, 0x64, 0xda, 0x8b, 0xf8, 0xeb, 0x0f, 0x4b, 0x70, 0x56, 0x9d, 0x35,
    0x1e, 0x24, 0x0e, 0x5e, 0x63, 0x58, 0xd1, 0xa2, 0x25, 0x22, 0x7c, 0x3b, 0x01, 0x21, 0x78, 0x87,
    0xd4, 0x00, 0x46, 0x57, 0x9f, 0xd3, 0x27, 0x52, 0x4c, 0x36, 0x02, 0xe7, 0xa0, 0xc4, 0xc8, 0x9e,
    0xea, 0xbf, 0x8a, 0xd2, 0x40, 0xc7, 0x38, 0xb5, 0xa3, 0xf7, 0xf2, 0xce, 0xf9, 0x61, 0x15, 0xa1,
    0xe0, 0xae, 0x5d, 0xa4, 0x9b, 0x34, 0x1a, 0x55, 0xad, 0x93, 0x32, 0x30, 0xf5, 0x8c, 0xb1, 0xe3,
    0x1d, 0xf6, 0xe2, 0x2e, 0x82, 0x66, 0xca, 0x60, 0xc0, 0x29, 0x23, 0xab, 0x0d, 0x53, 0x4e, 0x6f,
    0xd5, 0xdb, 0x37, 0x45, 0xde, 0xfd, 0x8e, 0x2f, 0x03, 0xff, 0x6a, 0x72, 0x6d, 0x6c, 0x5b, 0x51,
    0x8d, 0x1b, 0xaf, 0x92, 0xbb, 0xdd, 0xbc, 0x7f, 0x11, 0xd9, 0x5c, 0x41, 0x1f, 0x10, 0x5a, 0xd8,
    0x0a, 0xc1, 0x31, 0x88, 0xa5, 0xcd, 0x7b, 0xbd, 0x2d, 0x74, 0xd0, 0x12, 0xb8, 0xe5, 0xb4, 0xb0,
    0x89, 0x69, 0x97, 0x4a, 0x0c, 0x96, 0x77, 0x7e, 0x65, 0xb9, 0xf1, 0x09, 0xc5, 0x6e, 0xc6, 0x84,
    0x18, 0xf0, 0x7d, 0xec, 0x3a, 0xdc, 0x4d, 0x20, 0x79, 0xee, 0x5f, 0x3e, 0xd7, 0xcb, 0x39, 0x48,
]

CAMELLIA_SBOX1 = bytes([
112,130,44,236,179,39,192,229,228,133,87,53,234,12,174,65,
35,239,107,147,69,25,165,33,237,14,79,78,29,101,146,189,
134,184,175,143,124,235,31,206,62,48,220,95,94,197,11,26,
166,225,57,202,213,71,93,61,217,1,90,214,81,86,108,77,
139,13,154,102,251,204,176,45,116,18,43,32,240,177,132,153,
223,76,203,194,52,126,118,5,109,183,169,49,209,23,4,215,
20,88,58,97,222,27,17,28,50,15,156,22,83,24,242,34,
254,68,207,178,195,181,122,145,36,8,232,168,96,252,105,80,
170,208,160,125,161,137,98,151,84,91,30,149,224,255,100,210,
16,196,0,72,163,247,117,219,138,3,230,218,9,63,221,148,
135,92,131,2,205,74,144,51,115,103,246,243,157,127,191,226,
82,155,216,38,200,55,198,59,129,150,111,75,19,190,99,46,
233,121,167,140,159,110,188,142,41,245,249,182,47,253,180,89,
120,152,6,106,231,70,113,186,212,37,171,66,136,162,141,250,
114,7,185,85,248,238,172,10,54,73,42,104,60,56,241,164,
64,40,211,123,187,201,67,193,21,227,173,244,119,199,128,158])

ARIA_S2 = bytes.fromhex('''
e2 4e 54 fc 94 c2 4a cc 62 0d 6a 46 3c 4d 8b d1
5e fa 64 cb b4 97 be 2b bc 77 2e 03 d3 19 59 c1
1d 06 41 6b 55 f0 99 69 ea 9c 18 ae 63 df e7 bb
00 73 66 fb 96 4c 85 e4 3a 09 45 aa 0f ee 10 eb
2d 7f f4 29 ac cf ad 91 8d 78 c8 95 f9 2f ce cd
08 7a 88 38 5c 83 2a 28 47 db b8 c7 93 a4 12 53
ff 87 0e 31 36 21 58 48 01 8e 37 74 32 ca e9 b1
b7 ab 0c d7 c4 56 42 26 07 98 60 d9 b6 b9 11 40
ec 20 8c bd a0 c9 84 04 49 23 f1 4f 50 1f 13 dc
d8 c0 9e 57 e3 c3 7b 65 3b 02 8f 3e e8 25 92 e5
15 dd fd 17 a9 bf d4 9a 7e c5 39 67 fe 76 9d 43
a7 e1 d0 f5 68 f2 1b 34 70 05 a3 8a d5 79 86 a8
30 c6 51 4b 1e a6 27 f6 35 d2 6e 24 16 82 5f da
e6 75 a2 ef 2c b2 1c 9f 5d 6f 80 0a 72 44 9b 6c
90 0b 5b 33 7d 5a 52 f3 61 a1 f7 b0 d6 3f 7c 6d
ed 14 e0 a5 3d 22 b3 f8 89 de 71 1a af ba b5 81
''')

INV = bytes(FIPS.index(i) for i in range(256))
ARIA_S4 = bytes(ARIA_S2.index(i) for i in range(256))

IV = tuple(int(x, 16) for x in '6a09e667 bb67ae85 3c6ef372 a54ff53a 510e527f 9b05688c 1f83d9ab 5be0cd19'.split())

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

MASK32 = (1 << 32) - 1

def rotate(x, r):
    return (x >> r | x << (32-r)) & MASK32

def compression(block, initial):
    schedule = [int.from_bytes(block[i:i+4], 'big') for i in range(0, 64, 4)]
    for i in range(16, 64):
        u, v = schedule[i-15], schedule[i-2]
        small0 = rotate(u, 7) ^ rotate(u, 18) ^ (u >> 3)
        small1 = rotate(v, 17) ^ rotate(v, 19) ^ (v >> 10)
        schedule.append((schedule[i-16] + small0 + schedule[i-7] + small1) & MASK32)
    state = list(initial)
    for i in range(64):
        a, b, c, d, e, f, g, h = state
        choose = (e & f) | ((e ^ MASK32) & g)
        majority = (a & b) | (a & c) | (b & c)
        t1 = (h + (rotate(e, 6) ^ rotate(e, 11) ^ rotate(e, 25)) + choose + K[i] + schedule[i]) & MASK32
        t2 = ((rotate(a, 2) ^ rotate(a, 13) ^ rotate(a, 22)) + majority) & MASK32
        state = [(t1+t2) & MASK32, a, b, c, (d+t1) & MASK32, e, f, g]
    return [(x+y) & MASK32 for x, y in zip(state, initial)]

def padded(message):
    return message + b'\x80' + bytes((55-len(message)) % 64) + (8*len(message)).to_bytes(8, 'big')

MASK = (1 << 64) - 1

ROT = ((19, 28), (61, 39), (1, 6), (10, 17), (7, 41))

SBOX = tuple(int(x, 16) for x in '4 b 1f 14 1a 15 9 2 1b 5 8 12 1d 3 6 1c 1e 13 7 e 0 d 11 18 10 c 1 19 16 a f 17'.split())

RC = (0x0000000000000001,0x0000000000008082,0x800000000000808A,0x8000000080008000,
      0x000000000000808B,0x0000000080000001,0x8000000080008081,0x8000000000008009,
      0x000000000000008A,0x0000000000000088,0x0000000080008009,0x000000008000000A,
      0x000000008000808B,0x800000000000008B,0x8000000000008089,0x8000000000008003,
      0x8000000000008002,0x8000000000000080,0x000000000000800A,0x800000008000000A,
      0x8000000080008081,0x8000000000008080,0x0000000080000001,0x8000000080008008)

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

def require(ok, message):
    if not ok:
        raise ValueError(message)


def packed(rows, width):
    return [sum(((x >> j) & 1) << i for i, x in enumerate(rows)) for j in range(width)]


def evaluate_outputs(c, inputs, count):
    require(len(inputs) == len(c.inputs), 'input width mismatch')
    v = c.evaluate(inputs, (1 << count) - 1)
    return [v[w] for w in c.outputs]


def signature(c):
    require(not any(g.op == 'AND' for g in c.gates), 'nonlinear matrix')
    forms = c.affine()[0]
    return (len(c.inputs), tuple(forms[w] for w in c.outputs))


def inspect(path, baseline=False):
    data = read_circuit_bytes(ROOT / path)
    c = parse_text(data.decode('utf-8'))
    m = c.metrics()
    const_uses = sum(a in ('0', '1') for g in c.gates for a in g.args)
    if not baseline:
        require(const_uses == 0, 'literal constant operands')
    return c, dict(path=str(path), sha256=hashlib.sha256(data).hexdigest(),
                   metrics=m, const_uses=const_uses)


def sbox_test(c, kind):
    tables = {'aes-sbox': FIPS, 'aes-invsbox': INV, 'sm4': SM4_SBOX,
              'camellia': CAMELLIA_SBOX1, 'aria2': ARIA_S2, 'aria4': ARIA_S4}
    selector = kind == 'aes-sbox-sel'
    n = 9 if selector else 8
    require((len(c.inputs), len(c.outputs)) == (n, 8), 'S-box interface')
    count = 1 << n
    # First selector input, then byte MSB first; selector 0=forward, 1=inverse.
    ins = list(reversed(packed(range(count), n)))
    values = [(INV if x & 256 else FIPS)[x & 255] if selector else tables[kind][x]
              for x in range(count)]
    require(evaluate_outputs(c, ins, count) == list(reversed(packed(values, 8))),
            'exhaustive standard S-box mismatch')
    return dict(method='exhaustive truth table; MSB first', vectors=count,
                universal=True)


FIELDS = {'gf64-630-mult': (6, 0x49), 'gf128-730-mult': (7, 0x89),
          'gf128-740-mult': (7, 0x91), 'gf256-84310-mult': (8, 0x11b)}


def gf_test(c, kind):
    n, poly = FIELDS[kind]
    require((len(c.inputs), len(c.outputs)) == (2*n, n), 'GF interface')
    count = 1 << (2*n)
    mask = (1 << count) - 1
    ins = [(mask // ((1 << (1 << i)) + 1)) << (1 << i) for i in range(2*n)]
    a, expected = ins[:n], [0]*n
    for b in ins[n:]:
        expected = [y ^ (x & b) for x, y in zip(a, expected)]
        carry = a[-1]
        a = [0] + a[:-1]
        a = [x ^ (carry if (poly >> i) & 1 else 0) for i, x in enumerate(a)]
    require(evaluate_outputs(c, ins, count) == expected, 'exhaustive GF product mismatch')
    return dict(method='exhaustive shift-and-reduce GF product; LSB first',
                polynomial=hex(poly), vectors=count, universal=True)


def polynomial_product(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def poly_test(c, kind):
    n = int(kind[4:])
    ni = 2*n + (n == 20)
    require((len(c.inputs), len(c.outputs)) == (ni, 2*n-1), 'polynomial interface')
    require(c.metrics()['AND-depth'] == 1, 'degree proof requires AD == 1')
    # AD=1 bounds every output's algebraic degree by two. These evaluations
    # determine the constant, every linear coefficient and every quadratic
    # coefficient, including the extra n=20 input and all its cross terms.
    rows = [0] + [1 << i for i in range(ni)]
    rows += [(1 << i) | (1 << j) for i, j in itertools.combinations(range(ni), 2)]
    mask = (1 << n) - 1
    products = [polynomial_product(x & mask, (x >> n) & mask) for x in rows]
    require(evaluate_outputs(c, packed(rows, ni), len(rows)) == packed(products, 2*n-1),
            'degree-two basis/pair proof mismatch')
    return dict(method='AD=1 degree bound + zero, all singleton and unordered pair vectors',
                vectors=len(rows), universal=True, proven_assignments=1 << ni,
                extra_input_independence_proved=(n == 20))


def sha_test(c, kind):
    variable = kind == 'sha-variable'
    require((len(c.inputs), len(c.outputs)) == (768 if variable else 512, 256), 'SHA interface')
    rng = random.Random(0x5A2562026)
    messages = [b'', b'abc'] + [rng.randbytes(n) for n in (1, 7, 15, 23, 31, 40, 47, 55)]
    cases = []
    for message in messages:
        state = IV
        data = padded(message)
        for i in range(0, len(data), 64):
            block = data[i:i+64]
            if variable or i == 0:
                cases.append((block, state))
            state = compression(block, state)
        require(b''.join(x.to_bytes(4, 'big') for x in state) == hashlib.sha256(message).digest(),
                'independent SHA reference disagrees with hashlib')
    # Arbitrary blocks in both interfaces; arbitrary IVs in the variable one.
    cases += [(rng.randbytes(64), tuple(rng.getrandbits(32) for _ in range(8)) if variable else IV)
              for _ in range(8)]
    rows, expected = [], []
    for block, iv in cases:
        words = list(iv if variable else ()) + [int.from_bytes(block[i:i+4], 'big') for i in range(0,64,4)]
        rows.append(sum(x << (32*i) for i, x in enumerate(words)))
        expected.append(sum(x << (32*i) for i, x in enumerate(compression(block, iv))))
    want = packed(expected, 256)
    # Fixed NIST file declares these four output bits before the others.
    order = list(range(256)) if variable else [96,64,160,161] + [i for i in range(256) if i not in (96,64,160,161)]
    require(evaluate_outputs(c, packed(rows, len(c.inputs)), len(rows)) == [want[i] for i in order],
            'SHA compression vector mismatch')
    return dict(method='independent FIPS 180-4 compression, hashlib anchored messages and random blocks',
                vectors=len(rows), hashlib_messages=10, seed='0x5A2562026', universal=False,
                fixed_iv_scope='first blocks; later chaining verified by reference' if not variable else 'all chained blocks plus arbitrary IVs')


def permutation_test(c, kind):
    rng = random.Random(0x20261126)
    if kind == 'ascon':
        states = [[0]*5, [MASK]*5] + [[rng.getrandbits(64) for _ in range(5)] for _ in range(6)]
        reference = ascon_ref
    else:
        states = []
        for msg in (b'', b'abc'):
            digest, blocks = sha3_states(msg)
            require(digest == hashlib.sha3_256(msg).digest(), 'Keccak reference/hashlib mismatch')
            states.extend(blocks)
        reference = keccak_ref
    width = 320 if kind == 'ascon' else 1600
    require((len(c.inputs),len(c.outputs)) == (width,width), 'permutation interface')
    rows = [sum(x << (64*i) for i,x in enumerate(s)) for s in states]
    want = [sum(x << (64*i) for i,x in enumerate(reference(s))) for s in states]
    got = evaluate_outputs(c, packed(rows,width),len(rows))
    require(got == packed(want,width), 'independent permutation reference mismatch')
    if kind == 'keccak':
        for lane,msg in enumerate((b'',b'abc')):
            digest = sum(((got[j] >> lane) & 1) << j for j in range(256)).to_bytes(32,'little')
            require(digest == hashlib.sha3_256(msg).digest(), 'circuit SHA3 digest mismatch')
    return dict(method='independent table-based Ascon-p12' if kind == 'ascon' else 'FIPS 202 reference + circuit hashlib SHA3-256 digests',
                vectors=len(states), seed='0x20261126', universal=False)


def verify_function(c, kind):
    if kind.startswith('gf'): return gf_test(c, kind)
    if kind.startswith('poly'): return poly_test(c, kind)
    if kind.startswith('sha-'): return sha_test(c, kind)
    if kind in ('ascon','keccak'): return permutation_test(c, kind)
    return sbox_test(c, kind)


def circuit_files(directory):
    return sorted(p for p in directory.rglob('*') if p.is_file() and
                  (p.name.endswith(('.circ.txt', '.slp.gz')) or p.suffix in ('.slp','.ncff')))


def dominates(a, b, keys):
    return all(a[k] <= b[k] for k in keys) and any(a[k] < b[k] for k in keys)


def compare(metrics, baselines, category=False):
    rows = baselines
    if category:
        rows = [b for b in rows if all(b['metrics'][k] == metrics[k] for k in ('AND','AND-depth'))]
    require(bool(rows), 'no applicable baseline files')
    keys = ('AND','AND-depth','Gates','Gate-depth')
    return dict(files=[b['path'] for b in rows],
                minimum_gates=min(b['metrics']['Gates'] for b in rows),
                minimum_gate_depth=min(b['metrics']['Gate-depth'] for b in rows),
                dominated_baselines=[b['path'] for b in rows if dominates(metrics,b['metrics'],keys)],
                dominating_baselines=[b['path'] for b in rows if dominates(b['metrics'],metrics,keys)],
                strict_four_metric_improvements=[b['path'] for b in rows if all(metrics[k]<b['metrics'][k] for k in keys)])

def read_circuit_bytes(path):
    path = pathlib.Path(path)
    raw = path.read_bytes()
    return gzip.decompress(raw) if path.name.endswith('.gz') else raw

RECORDS = [{'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 29, 'Gates': 142, 'NOT': 0, 'XNOR': 30, 'XOR': 77},
  'kind': 'aes-invsbox',
  'path': 'circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g142-d29.circ.txt',
  'sha256': '07a8a5277e058ca88b5bb7068f623fee65a3e89dd05dda61ecccc3c5b4c067d0',
  'track': 2},
 {'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 26, 'Gates': 145, 'NOT': 0, 'XNOR': 28, 'XOR': 82},
  'kind': 'aes-invsbox',
  'path': 'circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g145-d26.circ.txt',
  'sha256': '5e5f369cf79412c8b902b6bc36dff92311260aa60c9b1fdd06a7a1e9ee0bf2fd',
  'track': 2},
 {'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 24, 'Gates': 146, 'NOT': 0, 'XNOR': 29, 'XOR': 82},
  'kind': 'aes-invsbox',
  'path': 'circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g146-d24.circ.txt',
  'sha256': 'e302e93aac51c728f48d047d08cbffec755272f19acea9443b5dedaa9baaf1e8',
  'track': 2},
 {'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 23, 'Gates': 148, 'NOT': 0, 'XNOR': 31, 'XOR': 82},
  'kind': 'aes-invsbox',
  'path': 'circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g148-d23.circ.txt',
  'sha256': 'fc744f9c4ff75c3e348bc0463badfa1c5303bd87f2fb2bd9aacc3513dd796675',
  'track': 2},
 {'expected': {'AND': 41, 'AND-depth': 6, 'Gate-depth': 28, 'Gates': 149, 'NOT': 0, 'XNOR': 9, 'XOR': 99},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a41-ad6-g149-d28.circ.txt',
  'sha256': '513373675646c019a82e15d3a270c6e3d20e4bc6a82d1697c5ebed094b9630aa',
  'track': 3},
 {'expected': {'AND': 41, 'AND-depth': 6, 'Gate-depth': 26, 'Gates': 150, 'NOT': 0, 'XNOR': 9, 'XOR': 100},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a41-ad6-g150-d26.circ.txt',
  'sha256': '5fb8e244ab9058beb2a73d3933aa284fe4f55c25358070e4d38c17271651611d',
  'track': 3},
 {'expected': {'AND': 41, 'AND-depth': 6, 'Gate-depth': 21, 'Gates': 163, 'NOT': 0, 'XNOR': 10, 'XOR': 112},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a41-ad6-g163-d21.circ.txt',
  'sha256': 'aa9665372810a63d2f7ec0f598bf5c88d8f8bb21aeb213b407453a5c9b0c5d8f',
  'track': 3},
 {'expected': {'AND': 40, 'AND-depth': 7, 'Gate-depth': 28, 'Gates': 151, 'NOT': 0, 'XNOR': 6, 'XOR': 105},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a40-ad7-g151-d28.circ.txt',
  'sha256': 'e0aa1928878cba928f52f9a8aa0a111636ae5b46a3fb13c610d29761dd123554',
  'track': 3},
 {'expected': {'AND': 40, 'AND-depth': 6, 'Gate-depth': 35, 'Gates': 162, 'NOT': 0, 'XNOR': 7, 'XOR': 115},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a40-ad6-g162-d35.circ.txt',
  'sha256': '792b39d3a406892e46b982f3cf3a1d9f6d4e8e7a59f3791866293807259b416a',
  'track': 3},
 {'expected': {'AND': 36, 'AND-depth': 6, 'Gate-depth': 28, 'Gates': 186, 'NOT': 0, 'XNOR': 43, 'XOR': 107},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a36-ad6-g186-d28.circ.txt',
  'sha256': '843f34ac05fc1e2674060dd0f91c4e9ed5ea8a2f0d263e7a58c4e6fe64065d80',
  'track': 3},
 {'expected': {'AND': 36, 'AND-depth': 6, 'Gate-depth': 26, 'Gates': 190, 'NOT': 0, 'XNOR': 31, 'XOR': 123},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a36-ad6-g190-d26.circ.txt',
  'sha256': '741933beb595372b8004551a2685d2c5e0a972ffd8b9710a997ba250be3a2304',
  'track': 3},
 {'expected': {'AND': 32, 'AND-depth': 7, 'Gate-depth': 25, 'Gates': 111, 'NOT': 0, 'XNOR': 16, 'XOR': 63},
  'kind': 'sm4',
  'path': 'circuits/track4_non_aes_sboxes/sm4-a32-ad7-g111-d25.circ.txt',
  'sha256': '834abdf55a17780e4a7e8f10d41ab86537eb02f6bddcf2cf007d67d2703d1354',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 5, 'Gate-depth': 26, 'Gates': 129, 'NOT': 0, 'XNOR': 25, 'XOR': 76},
  'kind': 'sm4',
  'path': 'circuits/track4_non_aes_sboxes/sm4-a28-ad5-g129-d26.circ.txt',
  'sha256': '0cf54beff1ed0ac785984584aaef88b515ba92fe36f727d782c97d974c46009d',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 4, 'Gate-depth': 33, 'Gates': 138, 'NOT': 0, 'XNOR': 34, 'XOR': 76},
  'kind': 'sm4',
  'path': 'circuits/track4_non_aes_sboxes/sm4-a28-ad4-g138-d33.circ.txt',
  'sha256': '0967a2943abe592213cc2b83dc8e49e01a5d829d87ae9862d003059578700da8',
  'track': 4},
 {'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 27, 'Gates': 145, 'NOT': 0, 'XNOR': 38, 'XOR': 72},
  'kind': 'sm4',
  'path': 'circuits/track4_non_aes_sboxes/sm4-a35-ad3-g145-d27.circ.txt',
  'sha256': '6527ab7af037777139ee06e306e30bd0d454a6d6b10091fb0117738af4e9b6e5',
  'track': 4},
 {'expected': {'AND': 32, 'AND-depth': 7, 'Gate-depth': 25, 'Gates': 107, 'NOT': 0, 'XNOR': 12, 'XOR': 63},
  'kind': 'camellia',
  'path': 'circuits/track4_non_aes_sboxes/camellia-a32-ad7-g107-d25.circ.txt',
  'sha256': 'a587dac0644066794e974a18344b685eba5c5dd8dc4e35db103df577e07324e3',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 5, 'Gate-depth': 25, 'Gates': 130, 'NOT': 0, 'XNOR': 30, 'XOR': 72},
  'kind': 'camellia',
  'path': 'circuits/track4_non_aes_sboxes/camellia-a28-ad5-g130-d25.circ.txt',
  'sha256': '07cff2835df6251baa57e16ed78258d80ba0d88c3c79b406a60638576cb7cd06',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 4, 'Gate-depth': 30, 'Gates': 136, 'NOT': 0, 'XNOR': 40, 'XOR': 68},
  'kind': 'camellia',
  'path': 'circuits/track4_non_aes_sboxes/camellia-a28-ad4-g136-d30.circ.txt',
  'sha256': '6d14997dd0d9bce006973eb08a1553ab935fc4a21fe1b8c448d26387cd615d18',
  'track': 4},
 {'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 26, 'Gates': 145, 'NOT': 0, 'XNOR': 36, 'XOR': 74},
  'kind': 'camellia',
  'path': 'circuits/track4_non_aes_sboxes/camellia-a35-ad3-g145-d26.circ.txt',
  'sha256': 'd8117771e85d1af4a59a76151ed217cfa20427035cdcc35c856c2d1b54f7fe6f',
  'track': 4},
 {'expected': {'AND': 32, 'AND-depth': 7, 'Gate-depth': 30, 'Gates': 108, 'NOT': 0, 'XNOR': 9, 'XOR': 67},
  'kind': 'aria2',
  'path': 'circuits/track4_non_aes_sboxes/aria2-a32-ad7-g108-d30.circ.txt',
  'sha256': '5656e53e39b0b39de65c96d60f19e98ce178bdbd3c1633ff97155ccc9112f2ea',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 5, 'Gate-depth': 27, 'Gates': 129, 'NOT': 0, 'XNOR': 31, 'XOR': 70},
  'kind': 'aria2',
  'path': 'circuits/track4_non_aes_sboxes/aria2-a28-ad5-g129-d27.circ.txt',
  'sha256': '3cbadb8b176d8bc134a5db930c8e0f86b51fc9172dc633268c80fd3279530af7',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 4, 'Gate-depth': 30, 'Gates': 138, 'NOT': 1, 'XNOR': 39, 'XOR': 70},
  'kind': 'aria2',
  'path': 'circuits/track4_non_aes_sboxes/aria2-a28-ad4-g138-d30.circ.txt',
  'sha256': '698568048750c8050ef77106e0d2f22d50944dbd1593fd10b9695c9f3b040c8c',
  'track': 4},
 {'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 25, 'Gates': 144, 'NOT': 0, 'XNOR': 33, 'XOR': 76},
  'kind': 'aria2',
  'path': 'circuits/track4_non_aes_sboxes/aria2-a35-ad3-g144-d25.circ.txt',
  'sha256': '52ca9483fa6e0c28ff3ebebbdd88856ab730ca0d1264b075683355737d7efb5d',
  'track': 4},
 {'expected': {'AND': 32, 'AND-depth': 7, 'Gate-depth': 28, 'Gates': 107, 'NOT': 0, 'XNOR': 10, 'XOR': 65},
  'kind': 'aria4',
  'path': 'circuits/track4_non_aes_sboxes/aria4-a32-ad7-g107-d28.circ.txt',
  'sha256': '4467d1289e7b1a5c9d1a4c074521864c19e8619f882f3c745fccff17b73c2bca',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 5, 'Gate-depth': 28, 'Gates': 130, 'NOT': 0, 'XNOR': 31, 'XOR': 71},
  'kind': 'aria4',
  'path': 'circuits/track4_non_aes_sboxes/aria4-a28-ad5-g130-d28.circ.txt',
  'sha256': 'cbe5d27999291b62be514436b4824b26210c5f4e2e5905650d6621734d17227b',
  'track': 4},
 {'expected': {'AND': 28, 'AND-depth': 4, 'Gate-depth': 28, 'Gates': 136, 'NOT': 0, 'XNOR': 28, 'XOR': 80},
  'kind': 'aria4',
  'path': 'circuits/track4_non_aes_sboxes/aria4-a28-ad4-g136-d28.circ.txt',
  'sha256': '8882760064bb63620e15727b8c0a134127e1ffe02c0ad4e163e900a2462999d6',
  'track': 4},
 {'expected': {'AND': 35, 'AND-depth': 3, 'Gate-depth': 32, 'Gates': 143, 'NOT': 0, 'XNOR': 32, 'XOR': 76},
  'kind': 'aria4',
  'path': 'circuits/track4_non_aes_sboxes/aria4-a35-ad3-g143-d32.circ.txt',
  'sha256': '316c1c397064cb81fe09c2b4151edb7aae35467a4bfd1020e134ef2160c5b396',
  'track': 4},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 9, 'Gates': 96, 'NOT': 0, 'XNOR': 0, 'XOR': 96},
  'kind': 'Anubis+ClefiaM0',
  'path': 'circuits/track5_mds_linear/Anubis+ClefiaM0-a0-ad0-g96-d9.circ.txt',
  'sha256': 'b358e611ce71b58549fc939063bb9fc8b39eddebe07aa6fd130460f9e0462295',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 8, 'Gates': 98, 'NOT': 0, 'XNOR': 0, 'XOR': 98},
  'kind': 'Anubis+ClefiaM0',
  'path': 'circuits/track5_mds_linear/Anubis+ClefiaM0-a0-ad0-g98-d8.circ.txt',
  'sha256': 'bd472a33a576302070f521ed9bae2efe7b607f681d2e8b499d93202fdbe99488',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 12, 'Gates': 409, 'NOT': 0, 'XNOR': 0, 'XOR': 409},
  'kind': 'Grostl',
  'path': 'circuits/track5_mds_linear/Grostl-a0-ad0-g409-d12.circ.txt',
  'sha256': 'b3120df9834e68d640588f3263a45fcfec8330b43d49867865932dff080ce817',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 11, 'Gates': 410, 'NOT': 0, 'XNOR': 0, 'XOR': 410},
  'kind': 'Grostl',
  'path': 'circuits/track5_mds_linear/Grostl-a0-ad0-g410-d11.circ.txt',
  'sha256': '9cd5ebe6ccfd1e0afc122e9c8edecdf5f55ab7fb18980cd2aa79042d952571df',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 12, 'Gates': 34, 'NOT': 0, 'XNOR': 0, 'XOR': 34},
  'kind': 'KLSW17-M-4x4-GF16',
  'path': 'circuits/track5_mds_linear/KLSW17-M-4x4-GF16-a0-ad0-g34-d12.circ.txt',
  'sha256': 'aa60f1b6cb087be4e58bc89adb09a87dfef6e8ff6dac857aa9e77a3dc49a422a',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 11, 'Gates': 71, 'NOT': 0, 'XNOR': 0, 'XOR': 71},
  'kind': 'KLSW17-M-4x4-GF256',
  'path': 'circuits/track5_mds_linear/KLSW17-M-4x4-GF256-a0-ad0-g71-d11.circ.txt',
  'sha256': 'b7baa0314b4530f84a962066f694f1c56473be31f44cd985423d09c506942934',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 7, 'Gates': 77, 'NOT': 0, 'XNOR': 0, 'XOR': 77},
  'kind': 'KLSW17-M-4x4-GF256-inv',
  'path': 'circuits/track5_mds_linear/KLSW17-M-4x4-GF256-inv-a0-ad0-g77-d7.circ.txt',
  'sha256': 'f6b50166d4d13b166a42fcc454dbffe1e600baa84986960a4b53179866b86887',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 11, 'Gates': 172, 'NOT': 0, 'XNOR': 0, 'XOR': 172},
  'kind': 'KLSW17-M-8x8-GF16-0x13',
  'path': 'circuits/track5_mds_linear/KLSW17-M-8x8-GF16-0x13-a0-ad0-g172-d11.circ.txt',
  'sha256': '5f31ef2e36b8d31252309aa3d495e48125e670441b25995961e021b6af49a276',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 11, 'Gates': 363, 'NOT': 0, 'XNOR': 0, 'XOR': 363},
  'kind': 'KLSW17-M-8x8-GF256',
  'path': 'circuits/track5_mds_linear/KLSW17-M-8x8-GF256-a0-ad0-g363-d11.circ.txt',
  'sha256': 'ce5a412c1e8292160fbd61c5680bbe54f05393ca096fa9909e55f443944cc7ae',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 16, 'Gates': 363, 'NOT': 0, 'XNOR': 0, 'XOR': 363},
  'kind': 'Khazad',
  'path': 'circuits/track5_mds_linear/Khazad-a0-ad0-g363-d16.circ.txt',
  'sha256': '03671e01d88735bfc11c45023216d6bab8b6f58af3cf812b2defe4751c19fcc5',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 5, 'Gates': 86, 'NOT': 0, 'XNOR': 0, 'XOR': 86},
  'kind': 'LW16-4x4-GF256-inv-had',
  'path': 'circuits/track5_mds_linear/LW16-4x4-GF256-inv-had-a0-ad0-g86-d5.circ.txt',
  'sha256': '709043e813573ed88beac53f3905f53c30088eb1643a59134c0a5c0f960d8356',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 17, 'Gates': 169, 'NOT': 0, 'XNOR': 0, 'XOR': 169},
  'kind': 'SKOP15-8x8-GF16',
  'path': 'circuits/track5_mds_linear/SKOP15-8x8-GF16-a0-ad0-g169-d17.circ.txt',
  'sha256': '5b6fbd3ee7ddfea3750c20a5fc00c5b360b8ac62e2c0167e6577c67e73f43cd5',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 8, 'Gates': 444, 'NOT': 0, 'XNOR': 0, 'XOR': 444},
  'kind': 'SKOP15-8x8-GF256',
  'path': 'circuits/track5_mds_linear/SKOP15-8x8-GF256-a0-ad0-g444-d8.circ.txt',
  'sha256': 'fadf363d33dba93dd57fde2e47a4560060c78603462eaa8c3d48bf27c3bcac9e',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 7, 'Gates': 111, 'NOT': 0, 'XNOR': 0, 'XOR': 111},
  'kind': 'Twofish',
  'path': 'circuits/track5_mds_linear/Twofish-a0-ad0-g111-d7.circ.txt',
  'sha256': '5d0c7e49e2feccc26d1927798fe89b1d1a8d42e19474f1452e80cb67d70aa4b2',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 9, 'Gates': 425, 'NOT': 0, 'XNOR': 0, 'XOR': 425},
  'kind': 'Whirlpool+Maelstrom',
  'path': 'circuits/track5_mds_linear/Whirlpool+Maelstrom-a0-ad0-g425-d9.circ.txt',
  'sha256': '29e846ac30b5d90da76f7856fe9047389fb5d18f305bd905dc0e29bcd952b382',
  'track': 5},
 {'expected': {'AND': 0, 'AND-depth': 0, 'Gate-depth': 14, 'Gates': 182, 'NOT': 0, 'XNOR': 0, 'XOR': 182},
  'kind': 'WhirlwindM0',
  'path': 'circuits/track5_mds_linear/WhirlwindM0-a0-ad0-g182-d14.circ.txt',
  'sha256': '0e6c7cc29f50de5c22c5b22028b3cb7e63e314d2f5eae9e77c833fac033e918e',
  'track': 5},
 {'expected': {'AND': 36, 'AND-depth': 1, 'Gate-depth': 7, 'Gates': 110, 'NOT': 0, 'XNOR': 0, 'XOR': 74},
  'kind': 'gf256-84310-mult',
  'path': 'circuits/track6_gf_multipliers/gf256-84310-mult-a36-ad1-g110-d7.ncff',
  'sha256': '9cfe4d956de98717c8d60c567113bda7c75b02bbd0660bb73f7fba660e9a2454',
  'track': 6},
 {'expected': {'AND': 36, 'AND-depth': 1, 'Gate-depth': 6, 'Gates': 112, 'NOT': 0, 'XNOR': 0, 'XOR': 76},
  'kind': 'gf256-84310-mult',
  'path': 'circuits/track6_gf_multipliers/gf256-84310-mult-a36-ad1-g112-d6.ncff',
  'sha256': '147896322bdc3a7cca9976e75cd1dbaf1d770c312dd3733d7c31e3f9eae24fbe',
  'track': 6},
 {'expected': {'AND': 27, 'AND-depth': 1, 'Gate-depth': 10, 'Gates': 118, 'NOT': 0, 'XNOR': 0, 'XOR': 91},
  'kind': 'gf256-84310-mult',
  'path': 'circuits/track6_gf_multipliers/gf256-84310-mult-a27-ad1-g118-d10.ncff',
  'sha256': 'fbad3d809267180578f148d26a9408045bf81247946ae4c731bf097710377c9c',
  'track': 6},
 {'expected': {'AND': 27, 'AND-depth': 1, 'Gate-depth': 7, 'Gates': 124, 'NOT': 0, 'XNOR': 0, 'XOR': 97},
  'kind': 'gf256-84310-mult',
  'path': 'circuits/track6_gf_multipliers/gf256-84310-mult-a27-ad1-g124-d7.ncff',
  'sha256': '03a700c31258774968aab7939c8110f7580b578dd55fb378bf0f56c4f9cae936',
  'track': 6},
 {'expected': {'AND': 31, 'AND-depth': 1, 'Gate-depth': 6, 'Gates': 130, 'NOT': 0, 'XNOR': 0, 'XOR': 99},
  'kind': 'gf256-84310-mult',
  'path': 'circuits/track6_gf_multipliers/gf256-84310-mult-a31-ad1-g130-d6.ncff',
  'sha256': '5b24ea0044b4a7c8c80fd007b3cec1bad4c10944dcb449f18b8144436a22bf92',
  'track': 6},
 {'expected': {'AND': 35, 'AND-depth': 1, 'Gate-depth': 7, 'Gates': 120, 'NOT': 0, 'XNOR': 0, 'XOR': 85},
  'kind': 'gf256-84310-mult',
  'path': 'circuits/track6_gf_multipliers/gf256-84310-mult-a35-ad1-g120-d7.ncff',
  'sha256': 'c3af006d54d644e2635c976c1312eedb7c93df5c8fb1aa69124919fc43f09405',
  'track': 6},
 {'expected': {'AND': 32, 'AND-depth': 1, 'Gate-depth': 6, 'Gates': 83, 'NOT': 0, 'XNOR': 0, 'XOR': 51},
  'kind': 'gf128-730-mult',
  'path': 'circuits/track6_gf_multipliers/gf128-730-mult-a32-ad1-g83-d6.ncff',
  'sha256': '169d3cb0dc6bdb419a371a5be406d4d7fe9cac6c6b13eac4e2c1734440db6af2',
  'track': 6},
 {'expected': {'AND': 22, 'AND-depth': 1, 'Gate-depth': 9, 'Gates': 109, 'NOT': 0, 'XNOR': 0, 'XOR': 87},
  'kind': 'gf128-730-mult',
  'path': 'circuits/track6_gf_multipliers/gf128-730-mult-a22-ad1-g109-d9.ncff',
  'sha256': '871fbe2527f692d877a6986b00c8681471e9bb1c723882437b1d95dfa0359a73',
  'track': 6},
 {'expected': {'AND': 22, 'AND-depth': 1, 'Gate-depth': 9, 'Gates': 111, 'NOT': 0, 'XNOR': 0, 'XOR': 89},
  'kind': 'gf128-740-mult',
  'path': 'circuits/track6_gf_multipliers/gf128-740-mult-a22-ad1-g111-d9.ncff',
  'sha256': '3708378ef46ef9b5b083a8d5c121fd4a003671a5678b371533276a8823ecb32c',
  'track': 6},
 {'expected': {'AND': 15, 'AND-depth': 1, 'Gate-depth': 8, 'Gates': 69, 'NOT': 0, 'XNOR': 0, 'XOR': 54},
  'kind': 'gf64-630-mult',
  'path': 'circuits/track6_gf_multipliers/gf64-630-mult-a15-ad1-g69-d8.ncff',
  'sha256': 'c39179b7c5598d649d81061840931e07fba1e60c0ebf76ae9c823bf6c5aa2564',
  'track': 6},
 {'expected': {'AND': 162, 'AND-depth': 1, 'Gate-depth': 8, 'Gates': 436, 'NOT': 0, 'XNOR': 0, 'XOR': 274},
  'kind': 'poly18',
  'path': 'circuits/track7_polymult/poly18-a162-ad1-g436-d8.ncff',
  'sha256': '94e7b4a90ef993f4b6e6f54b6fbcab47934a4bc8a95bbffa14ba2ac0a19eb742',
  'track': 7},
 {'expected': {'AND': 162, 'AND-depth': 1, 'Gate-depth': 11, 'Gates': 433, 'NOT': 0, 'XNOR': 0, 'XOR': 271},
  'kind': 'poly18',
  'path': 'circuits/track7_polymult/poly18-a162-ad1-g433-d11.ncff',
  'sha256': '6893f537947c25b64db243b025b6c56726c717ec8d41106cfae6493f4ef0a404',
  'track': 7},
 {'expected': {'AND': 102, 'AND-depth': 1, 'Gate-depth': 14, 'Gates': 527, 'NOT': 0, 'XNOR': 0, 'XOR': 425},
  'kind': 'poly18',
  'path': 'circuits/track7_polymult/poly18-a102-ad1-g527-d14.ncff',
  'sha256': '7b7ecb76c387d46c183fd2f7a3d23c63ac2e9fa945f57ed0a9d88e0de2b30cd3',
  'track': 7},
 {'expected': {'AND': 199, 'AND-depth': 1, 'Gate-depth': 10, 'Gates': 497, 'NOT': 0, 'XNOR': 0, 'XOR': 298},
  'kind': 'poly19',
  'path': 'circuits/track7_polymult/poly19-a199-ad1-g497-d10.ncff',
  'sha256': 'd36fa5c828fabd5713acb9659e544ff1966b551320669059793e1fdbae73e68c',
  'track': 7},
 {'expected': {'AND': 208, 'AND-depth': 1, 'Gate-depth': 10, 'Gates': 522, 'NOT': 0, 'XNOR': 0, 'XOR': 314},
  'kind': 'poly20',
  'path': 'circuits/track7_polymult/poly20-a208-ad1-g522-d10.ncff',
  'sha256': '4c5a09c2fd56e7095bae4e5a5064f44c11d5908cecb406fe15354bd1f8b54fcc',
  'track': 7},
 {'expected': {'AND': 117, 'AND-depth': 1, 'Gate-depth': 12, 'Gates': 590, 'NOT': 0, 'XNOR': 0, 'XOR': 473},
  'kind': 'poly20',
  'path': 'circuits/track7_polymult/poly20-a117-ad1-g590-d12.ncff',
  'sha256': '0cfec78460fee06602fecd8610629b60b01b37d0ee98625cf6da92acca2fe200',
  'track': 7},
 {'expected': {'AND': 144, 'AND-depth': 1, 'Gate-depth': 7, 'Gates': 351, 'NOT': 0, 'XNOR': 0, 'XOR': 207},
  'kind': 'poly16',
  'path': 'circuits/track7_polymult/poly16-a144-ad1-g351-d7.ncff',
  'sha256': 'b8feb66ebc0fc2bd363bbb5bcd5cd8a9de0c8857d87615a14aaa8efaedf0d6f2',
  'track': 7},
 {'expected': {'AND': 81, 'AND-depth': 1, 'Gate-depth': 10, 'Gates': 403, 'NOT': 0, 'XNOR': 0, 'XOR': 322},
  'kind': 'poly16',
  'path': 'circuits/track7_polymult/poly16-a81-ad1-g403-d10.ncff',
  'sha256': '8514e5aaf1c5e3d103eb52cc18a8bc09df43ca7e5c8c258b6d0a26a5255dd911',
  'track': 7},
 {'expected': {'AND': 21942,
               'AND-depth': 1604,
               'Gate-depth': 5070,
               'Gates': 111430,
               'NOT': 55,
               'XNOR': 24882,
               'XOR': 64551},
  'kind': 'sha-fixed',
  'path': 'circuits/track8_sha256/sha-fixed-a21942-ad1604-g111430-d5070.slp.gz',
  'sha256': 'f03204bff20775dd252efad2bd7bef63c7b51207ddb71d2ddfad32bcab8d81cb',
  'track': 8},
 {'expected': {'AND': 21961,
               'AND-depth': 1604,
               'Gate-depth': 5024,
               'Gates': 111357,
               'NOT': 63,
               'XNOR': 25798,
               'XOR': 63535},
  'kind': 'sha-fixed',
  'path': 'circuits/track8_sha256/sha-fixed-a21961-ad1604-g111357-d5024.slp.gz',
  'sha256': 'bf3005f3bc1e959cfd1b1060a6e00f245f77932ca8fde96999b45d87aeeaff64',
  'track': 8},
 {'expected': {'AND': 22366,
               'AND-depth': 1578,
               'Gate-depth': 4910,
               'Gates': 111939,
               'NOT': 66,
               'XNOR': 24843,
               'XOR': 64664},
  'kind': 'sha-fixed',
  'path': 'circuits/track8_sha256/sha-fixed-a22366-ad1578-g111939-d4910.slp.gz',
  'sha256': '02590e8c2b074f3db783a8016c257cbc4077be57694b6420d6f3ef56df63add9',
  'track': 8},
 {'expected': {'AND': 49175,
               'AND-depth': 529,
               'Gate-depth': 1370,
               'Gates': 152342,
               'NOT': 200,
               'XNOR': 22917,
               'XOR': 80050},
  'kind': 'sha-fixed',
  'path': 'circuits/track8_sha256/sha-fixed-a49175-ad529-g152342-d1370.slp.gz',
  'sha256': 'fb274ca6a744eb2ea2fafacf662d74cb5194ace696abcc9ee52e11e42b41957d',
  'track': 8},
 {'expected': {'AND': 22530,
               'AND-depth': 1595,
               'Gate-depth': 5051,
               'Gates': 114641,
               'NOT': 0,
               'XNOR': 24716,
               'XOR': 67395},
  'kind': 'sha-variable',
  'path': 'circuits/track8_sha256/sha-variable-a22530-ad1595-g114641-d5051.slp.gz',
  'sha256': '678329c69f9f5ebee9e76a1dc0bec8ca5eda2818b294ca51d0519b4a84415bf1',
  'track': 8},
 {'expected': {'AND': 50318,
               'AND-depth': 522,
               'Gate-depth': 1364,
               'Gates': 157698,
               'NOT': 0,
               'XNOR': 23516,
               'XOR': 83864},
  'kind': 'sha-variable',
  'path': 'circuits/track8_sha256/sha-variable-a50318-ad522-g157698-d1364.slp.gz',
  'sha256': 'fcaae7922d25c302bbbf5d06044ea118128f861cbe97b540539ec374ceab0239',
  'track': 8},
 {'expected': {'AND': 38400,
               'AND-depth': 24,
               'Gate-depth': 192,
               'Gates': 176640,
               'NOT': 0,
               'XNOR': 50390,
               'XOR': 87850},
  'kind': 'keccak',
  'path': 'circuits/track9_permutations/keccak-a38400-ad24-g176640-d192.slp.gz',
  'sha256': '43b7263d0795062925bbbf47b68ffb22b00c8da3b3b2b9a730638754453b420c',
  'track': 9},
 {'expected': {'AND': 38400,
               'AND-depth': 24,
               'Gate-depth': 144,
               'Gates': 261120,
               'NOT': 0,
               'XNOR': 86,
               'XOR': 222634},
  'kind': 'keccak',
  'path': 'circuits/track9_permutations/keccak-a38400-ad24-g261120-d144.slp.gz',
  'sha256': 'c4b69e9b979a38f8fe5a1f13c29df99fac97393ce15ac2cb43034198e453cc84',
  'track': 9},
 {'expected': {'AND': 3840,
               'AND-depth': 12,
               'Gate-depth': 72,
               'Gates': 20864,
               'NOT': 0,
               'XNOR': 6372,
               'XOR': 10652},
  'kind': 'ascon',
  'path': 'circuits/track9_permutations/ascon-a3840-ad12-g20864-d72.slp.gz',
  'sha256': '0352cbe578ea93850763f9f4434193297ba4c97bbc5564c904c5f07c9b6f6c0c',
  'track': 9},
 {'expected': {'AND': 21943,
               'AND-depth': 1604,
               'Gate-depth': 5045,
               'Gates': 111216,
               'NOT': 68,
               'XNOR': 23458,
               'XOR': 65747},
  'kind': 'sha-fixed',
  'path': 'circuits/track8_sha256/sha256-input512-ripple-adaptive-phase-fused-last-no-dickson-a21943-ad1604-g111216-gd5045-xx89205-23458.slp.gz',
  'sha256': 'fd38772522994e014f11ee7f6f8b3384abbaa6ccb10c60f8a94d532aac16b043',
  'track': 8},
 {'expected': {'AND': 21899,
               'AND-depth': 1604,
               'Gate-depth': 5099,
               'Gates': 111790,
               'NOT': 517,
               'XNOR': 23133,
               'XOR': 66241},
  'kind': 'sha-fixed',
  'path': 'circuits/track8_sha256/sha256-input512-ripple-adaptive-v3-fused-last-e-no-dickson-a21899-ad1604-g111790-gd5099-xx89374-23133.slp.gz',
  'sha256': '2cdda88398f9a3b3f71880ed1c44e2b3dd2972885387238e34fa3ef7f122694a',
  'track': 8},
 {'expected': {'AND': 22316,
               'AND-depth': 1607,
               'Gate-depth': 5136,
               'Gates': 114164,
               'NOT': 0,
               'XNOR': 23307,
               'XOR': 68541},
  'kind': 'sha-variable',
  'path': 'circuits/track8_sha256/sha256-iv256+input512-ripple-adaptive-phase-fused-last-no-dickson-a22316-ad1607-g114164-gd5136-xx91848-23307.slp.gz',
  'sha256': '878ba3f0176182704e29b05216ed4335726d7ed979f87b824b7e65efb90e460c',
  'track': 8},
 {'expected': {'AND': 40, 'AND-depth': 6, 'Gate-depth': 23, 'Gates': 174, 'NOT': 0, 'XNOR': 10, 'XOR': 124},
  'kind': 'aes-sbox-sel',
  'path': 'circuits/track3_aes_sbox_sel/aes-sbox-sel-a40-ad6-g174-d23.circ.txt',
  'sha256': 'bb7b130f5ebb26cfaed0cc4a244e9740ca684cae796c653dca45917d13c82b5a',
  'track': 3},
 {'expected': {'AND': 111, 'AND-depth': 1, 'Gate-depth': 13, 'Gates': 560, 'NOT': 0, 'XNOR': 0, 'XOR': 449},
  'kind': 'poly19',
  'path': 'circuits/track7_polymult/poly19-a111-ad1-g560-d13.ncff',
  'sha256': '0bdb578b61165c48361f3320147325727e055c7f606f50b22e87d1c2e2c75a4f',
  'track': 7},
 {'expected': {'AND': 21776,
               'AND-depth': 1604,
               'Gate-depth': 5104,
               'Gates': 111208,
               'NOT': 94,
               'XNOR': 22220,
               'XOR': 67118},
  'kind': 'sha-fixed',
  'path': 'circuits/track8_sha256/sha256-input512-ripple-v4-nextgen-a21776-ad1604-g111208-gd5104-xx89338-22220.slp.gz',
  'sha256': 'eeaeb9c68e5c8a66a632b7d81f1d5f6dfd14e5e1699ee84b1191460b45b2c42a',
  'track': 8},
 {'expected': {'AND': 22246,
               'AND-depth': 1607,
               'Gate-depth': 5165,
               'Gates': 114376,
               'NOT': 77,
               'XNOR': 21976,
               'XOR': 70077},
  'kind': 'sha-variable',
  'path': 'circuits/track8_sha256/sha256-iv256+input512-ripple-v4-nextgen-a22246-ad1607-g114376-gd5165-xx92053-21976.slp.gz',
  'sha256': '92179f5347cd017cc4772ff0d2e64a7046f68569767843d44121367b47472b22',
  'track': 8}]

LOCAL_BASELINES = [{'expected': {'AND': 3840,
               'AND-depth': 12,
               'Gate-depth': 84,
               'Gates': 24624,
               'NOT': 4656,
               'XNOR': 0,
               'XOR': 16128},
  'kind': 'ascon',
  'path': 'circuits/track9_permutations/ascon-p12-baseline.slp.gz',
  'sha256': '665ecd99274953873eb8901e55efa1f3d654e50289d9f0b1ab7f7e5f361752aa'},
 {'expected': {'AND': 38400,
               'AND-depth': 24,
               'Gate-depth': 193,
               'Gates': 192086,
               'NOT': 38486,
               'XNOR': 0,
               'XOR': 115200},
  'kind': 'keccak',
  'path': 'circuits/track9_permutations/keccak-f1600-baseline.slp.gz',
  'sha256': '4bd1076f9bc4872c1377ebbc082c5132c6621c715d02b89bab94c7d156f2c26e'}]

BASELINE_PATHS = ['data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g131-gd31-xx103-43.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g131-gd32-xx103-47.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g131-gd36-xx103-28.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g132-gd22-xx104-40.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g132-gd23-xx104-27.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g134-gd20-xx106-41.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g141-gd16-xx113-27.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g153-gd15-xx125-29.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g154-gd15-xx126-28.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g176-gd14-xx148-25.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad4-g177-gd14-xx149-24.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad5-g124-gd27-xx96-26.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad5-g128-gd20-xx100-27.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a28-ad5-g150-gd15-xx122-23.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a29-ad5-g137-gd32-xx108-22.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a29-ad5-g139-gd35-xx110-20.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a29-ad5-g182-gd16-xx153-29.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a29-ad5-g184-gd16-xx155-26.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a30-ad4-g147-gd36-xx117-13.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a30-ad4-g205-gd15-xx175-54.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g117-gd19-xx85-6.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g121-gd16-xx89-9.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g126-gd15-xx94-7.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g127-gd15-xx95-7.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g132-gd14-xx100-26.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g137-gd18-xx105-7.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g141-gd14-xx109-24.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad4-g149-gd13-xx117-41.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g104-gd30-xx72-5.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g105-gd26-xx73-5.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g107-gd22-xx75-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g108-gd20-xx76-3.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g109-gd20-xx77-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g110-gd22-xx78-3.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g110-gd23-xx78-3.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g118-gd16-xx86-28.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g119-gd15-xx87-33.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g121-gd15-xx89-27.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g122-gd16-xx90-15.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g127-gd15-xx95-20.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g128-gd15-xx96-21.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g131-gd15-xx99-17.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad5-g133-gd15-xx101-19.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a32-ad7-g103-gd32-xx71-10.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g105-gd25-xx72-6.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g106-gd22-xx73-5.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g107-gd20-xx74-5.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g108-gd20-xx75-5.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g110-gd20-xx77-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g115-gd15-xx82-7.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g116-gd15-xx83-7.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g119-gd14-xx86-25.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g120-gd14-xx87-35.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g121-gd14-xx88-23.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g124-gd13-xx91-46.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g125-gd13-xx92-29.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g125-gd14-xx92-18.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g127-gd14-xx94-23.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a33-ad4-g128-gd14-xx95-20.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g110-gd22-xx76-3.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g121-gd13-xx87-23.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g124-gd15-xx90-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g125-gd15-xx91-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g127-gd13-xx93-25.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g128-gd15-xx94-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g139-gd13-xx105-22.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g140-gd13-xx106-27.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g142-gd13-xx108-28.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a34-ad4-g144-gd12-xx110-32.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g139-gd27-xx104-38.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g139-gd31-xx104-25.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g141-gd25-xx106-37.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g147-gd20-xx112-36.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g148-gd20-xx113-35.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g157-gd15-xx122-31.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g172-gd14-xx137-30.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad3-g183-gd13-xx148-29.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad4-g123-gd13-xx88-32.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad4-g133-gd13-xx98-21.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad4-g134-gd12-xx99-28.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad4-g135-gd13-xx100-21.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a35-ad4-g136-gd12-xx101-33.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g129-gd12-xx93-21.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g132-gd12-xx96-32.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g134-gd13-xx98-20.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g135-gd12-xx99-40.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g137-gd14-xx101-22.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g138-gd14-xx102-22.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g141-gd13-xx105-21.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a36-ad4-g142-gd13-xx106-19.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a37-ad4-g127-gd12-xx90-32.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a37-ad4-g128-gd12-xx91-29.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a38-ad4-g148-gd13-xx110-24.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a39-ad4-g126-gd12-xx87-23.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a39-ad4-g148-gd13-xx109-24.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a45-ad4-g141-gd12-xx96-25.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a45-ad4-g147-gd12-xx102-29.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a45-ad4-g151-gd12-xx106-26.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a46-ad3-g250-gd15-xx204-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a47-ad3-g186-gd22-xx139-7.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a47-ad3-g225-gd15-xx178-4.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a48-ad4-g141-gd11-xx93-20.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a48-ad4-g142-gd11-xx94-29.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a48-ad4-g144-gd11-xx96-34.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a49-ad4-g148-gd11-xx99-23.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a49-ad4-g149-gd11-xx100-23.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a49-ad4-g164-gd11-xx115-32.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a51-ad4-g157-gd11-xx106-28.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a53-ad4-g157-gd11-xx104-31.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a59-ad4-g159-gd10-xxn100-30-3.circ.txt',
 'data/slp/aes/aes-sbox/aes-sbox-a60-ad4-g163-gd10-xxn103-29-4.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g135-gd20-xx107-35.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g140-gd19-xx112-30.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g140-gd30-xx112-28.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g141-gd31-xx113-28.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g142-gd28-xx114-28.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g147-gd19-xx119-26.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g149-gd19-xx121-26.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g150-gd16-xx122-27.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g156-gd15-xx128-28.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g167-gd15-xx139-31.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g171-gd15-xx143-32.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g174-gd15-xx146-33.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad4-g202-gd15-xx174-28.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad5-g126-gd27-xx98-26.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad5-g129-gd22-xx101-30.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad5-g131-gd20-xx103-29.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad5-g132-gd19-xx104-23.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad5-g147-gd16-xx119-25.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a28-ad5-g152-gd15-xx124-18.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a29-ad5-g145-gd32-xx116-29.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a29-ad5-g176-gd16-xx147-31.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a29-ad5-g186-gd16-xx157-43.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a30-ad4-g150-gd30-xx120-33.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a30-ad4-g203-gd15-xx173-52.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a31-ad5-g134-gd15-xx103-16.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g117-gd21-xx85-10.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g119-gd20-xx87-10.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g123-gd15-xx91-21.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g124-gd15-xx92-37.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g125-gd14-xx93-21.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g128-gd16-xx96-11.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g131-gd14-xx99-36.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad4-g135-gd15-xx103-11.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g106-gd25-xx74-9.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g107-gd23-xx75-6.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g110-gd20-xx78-7.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g112-gd20-xx80-7.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g112-gd26-xx80-9.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g112-gd27-xx80-9.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g119-gd15-xx87-27.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g121-gd15-xx89-21.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g125-gd15-xx93-21.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad5-g128-gd16-xx96-23.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a32-ad7-g105-gd27-xx73-14.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g107-gd21-xx74-10.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g108-gd20-xx75-9.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g109-gd23-xx76-11.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g114-gd18-xx81-11.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g115-gd15-xx82-37.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g117-gd14-xx84-24.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g117-gd15-xx84-35.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g118-gd14-xx85-29.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g118-gd15-xx85-9.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g120-gd15-xx87-8.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g122-gd15-xx89-8.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g123-gd13-xx90-34.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g123-gd14-xx90-16.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a33-ad4-g125-gd13-xx92-44.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g114-gd26-xx80-11.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g114-gd27-xx80-11.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g119-gd13-xx85-17.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g134-gd13-xx100-23.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g134-gd15-xx100-18.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g136-gd13-xx102-23.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g139-gd14-xx105-23.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g142-gd14-xx108-24.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a34-ad4-g194-gd14-xx160-20.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g149-gd26-xx114-32.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g151-gd22-xx116-30.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g152-gd26-xx117-31.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g154-gd20-xx119-30.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g155-gd20-xx120-29.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g157-gd15-xx122-27.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g158-gd28-xx123-34.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g164-gd20-xx129-28.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g165-gd15-xx130-27.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g166-gd16-xx131-30.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g172-gd15-xx137-30.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g178-gd15-xx143-30.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g179-gd15-xx144-25.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g185-gd15-xx150-26.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g190-gd14-xx155-27.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad3-g195-gd15-xx160-28.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad4-g131-gd13-xx96-14.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad4-g133-gd13-xx98-18.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a35-ad4-g140-gd12-xx105-40.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a36-ad4-g133-gd12-xx97-31.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a36-ad4-g135-gd12-xx99-34.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a36-ad4-g138-gd13-xx102-20.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a36-ad4-g138-gd14-xx102-24.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a36-ad4-g140-gd14-xx104-24.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a36-ad4-g147-gd14-xx111-24.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a37-ad4-g133-gd12-xx96-27.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a37-ad4-g157-gd13-xx120-19.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a37-ad4-g172-gd13-xx135-24.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a39-ad4-g125-gd12-xx86-21.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a39-ad4-g127-gd12-xx88-25.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a45-ad4-g141-gd12-xx96-25.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a46-ad4-g136-gd11-xxn90-27-2.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a46-ad4-g143-gd11-xxn97-22-4.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a47-ad3-g201-gd25-xx154-3.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a48-ad4-g139-gd11-xx91-22.circ.txt',
 'data/slp/aes/aes-invsbox/aes-invsbox-a55-ad4-g148-gd10-xxn93-26-2.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a36-ad6-g187-gd27-xx151-42.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a36-ad6-g191-gd26-xx155-31.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a40-ad6-g184-gd23-xx144-10.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a40-ad6-g191-gd20-xx151-11.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a40-ad7-g153-gd28-xx113-6.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a40-ad7-g166-gd25-xx126-23.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a41-ad6-g151-gd24-xx110-10.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a41-ad6-g165-gd21-xx124-10.circ.txt',
 'data/slp/aes/aes-sbox-sel/aes-sbox-sel-a41-ad6-g173-gd20-xx132-10.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-128x128/Aria--XOR=387-rs=48-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/Fides+Midori+Mantis--XOR=24-rs=1.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/Joltik--XOR=44--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/PrideL0--XOR=24-rs=-1.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/PrinceM0--XOR=24-rs=-1.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/Qarma128--XOR=48-rs=-1.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/Qarma64--XOR=24-rs=-1.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/Skinny--XOR=12-EQUAL=4-rs=-1.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-16x16/SmallScaleAES--XOR=43--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-32x32/Anubis+ClefiaM0--XOR=98--XLZBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-32x32/ClefiaM1--XOR=103--XLZBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-32x32/FoxMu4--XOR=130-rs=471.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-32x32/Square+AES+Mugi--XOR=92--maximov.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-32x32/Twofish--XOR=111--XLZBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-32x32/WhirlwindM0--XOR=183--XLZBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-32x32/WhirlwindM1--XOR=187-rs=20-symp=1-2.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-64x64/FoxMu8--XOR=540-rs=1-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-64x64/Grostl--XOR=410-rs=2-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-64x64/Khazad--XOR=366--XLZBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/ciphers-64x64/Whirlpool+Maelstrom--XOR=425-rs=4-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/BKL16-4x4-GF16--XOR=41-rs=2657.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/JPST17-4x4-GF16--XOR=40-rs=217-nd=4-2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/JPST17-4x4-GF16-inv--XOR=41--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/KLSW17-M-4x4-GF16--XOR=36-rs=1.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/LS16-4x4-GF16--XOR=44-rs=178.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/LW16-4x4-GF16--XOR=44-rs=109.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/LW16-4x4-GF16-inv--XOR=44--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/SKOP15-4x4-GF16--XOR=44--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/SKOP15-4x4-GF16-inv--XOR=44--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/SS16-4x4-GF16--XOR=41-rs=111.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF16/SS16-4x4-GF16-inv--XOR=38-rs=120.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/BKL16-4x4-GF256--XOR=107-rs=18-d=1.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/JPST17-4x4-GF256--XOR=82--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/JPST17-4x4-GF256-inv--XOR=83--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/KLSW17-M-4x4-GF256--XOR=72-rs=1.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/KLSW17-M-4x4-GF256-inv--XOR=78-rs=14.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/LS16-4x4-GF256--XOR=109-rs=3933.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/LW16-4x4-GF256--XOR=100-rs=572.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/LW16-4x4-GF256-inv-circ--XOR=89-rs=923.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/LW16-4x4-GF256-inv-had--XOR=87-rs=96-d=1.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/SKOP15-4x4-GF256--XOR=90--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/SKOP15-4x4-GF256-inv--XOR=91--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/SS16-4x4-GF256--XOR=104-rs=80.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-4x4-GF256/SS16-4x4-GF256-inv--XOR=93--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF16/KLSW17-M-8x8-GF16-0x13--XOR=175-rs=10.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF16/KLSW17-M-8x8-GF16-0x13-inv--XOR=176-rs=1-symp=2-3.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF16/SKOP15-8x8-GF16--XOR=170--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF16/SKOP15-8x8-GF16-inv--XOR=180-rs=1-d=1.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF16/SS17-8x8-GF16--XOR=178-rs=1103-symp=1.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/BKL16-8x8-GF256--XOR=465-rs=13-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/JPST17-8x8-GF256-inv--XOR=528-rs=3-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/KLSW17-M-8x8-GF256--XOR=364-rs=25-symp=2-2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/KLSW17-M-8x8-GF256-inv--XOR=368-rs=21-symp=2-2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/LS16-8x8-GF256--XOR=427-rs=7-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/SKOP15-8x8-GF256--XOR=445-rs=1-symp=2.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/SKOP15-8x8-GF256-inv--XOR=348--XZLBZ20.circ.txt',
 'data/slp/2021-linearmaps/circuits/mds-8x8-GF256/SS17-8x8-GF256--XOR=418-rs=7-symp=2.circ.txt',
 'data/slp/gf/gf128-730-mult.slp',
 'data/slp/gf/gf128-740-mult.slp',
 'data/slp/gf/gf256-84310-mult.slp',
 'data/slp/gf/gf64-630-mult.slp',
 'data/slp/polymult/Bin-poly-mult-15.slp',
 'data/slp/polymult/Bin-poly-mult-16.slp',
 'data/slp/polymult/Bin-poly-mult-18.slp',
 'data/slp/polymult/Bin-poly-mult-19.slp',
 'data/slp/polymult/Bin-poly-mult-20.slp',
 'data/slp/polymult/bin-poly-mult-11.slp',
 'data/slp/polymult/bin-poly-mult-12.slp',
 'data/slp/sha/sha256-input512.slp',
 'data/slp/sha/sha256-iv256+input512.slp']

def self_checks():
    """Negative controls ensure errors cannot be accepted as successful proofs."""
    checks=[]
    def rejects(label, fn):
        try:
            fn()
        except ValueError:
            checks.append(label)
        else:
            raise ValueError('negative control accepted: '+label)
    valid='''begin circuit test
Inputs: x0 x1
Outputs: y
Internal:
GateSyntax: GateName Output Inputs
begin SLP
XOR y x0 x1
end SLP
end circuit
'''
    for label,text in [('unknown operator',valid.replace('XOR y','OR y')),
                       ('forward reference',valid.replace('XOR y x0','XOR y z')),
                       ('duplicate declaration',valid.replace('Inputs: x0 x1','Inputs: x0 x0')),
                       ('truncation',valid.replace('end circuit','')),
                       ('trailing payload',valid+'evil\n')]:
        rejects(label,lambda text=text:parse_text(text))
    c=parse_text(valid)
    require(c.metrics()['Gates']==1 and signature(c)==(2,(6,)), 'positive matrix control')
    # Change an actual field product's low output without changing its degree.
    c=parse(ROOT/next(r['path'] for r in RECORDS if r['track']==6))
    wrong=dataclasses.replace(c,outputs=['bad']+c.outputs[1:],gates=c.gates+[Gate('NOT','bad',(c.outputs[0],))])
    rejects('incorrect exhaustive GF output',lambda:gf_test(wrong,'gf256-84310-mult'))
    c=parse(ROOT/next(r['path'] for r in RECORDS if r['kind']=='poly20'))
    wrong=dataclasses.replace(c,outputs=['bad']+c.outputs[1:],gates=c.gates+[
        Gate('AND','extra',(c.inputs[0],c.inputs[-1])),Gate('XOR','bad',(c.outputs[0],'extra'))])
    rejects('n20 extra-input quadratic leakage',lambda:poly_test(wrong,'poly20'))
    wrong=dataclasses.replace(c,outputs=['bad']+c.outputs[1:],gates=c.gates+[
        Gate('AND','extra',(c.inputs[0],c.inputs[1])),Gate('AND','bad',('extra',c.inputs[2]))])
    rejects('degree greater than two',lambda:poly_test(wrong,'poly20'))
    require(not dominates({'Gates':10,'Gate-depth':12},{'Gates':11,'Gate-depth':10},('Gates','Gate-depth')),
            'tradeoff incorrectly labeled dominance')
    return dict(status='PASS',negative_controls=checks,positive_controls=['matrix extraction','Pareto tradeoff'])


TARGET_MATRICES_SHA256 = 'f7066d322dea2661a94ebec89cc97e88e6fe5c540ec109a1df479067c045b34b'

def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nist-dir', type=pathlib.Path, help='Optional local usnistgov/Circuits checkout')
    args = parser.parse_args()
    start = time.monotonic()
    report = dict(schema_version=2, status='FAIL', mode='with-nist' if args.nist_dir else 'standalone',
                  suite_sha256=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
                  methodology='Actual circuit bytes, independent mathematical references, no optimizer imports or cached proofs. SHA-256 hashes refer to decompressed circuit bytes.',
                  limitations=['Tracks 1–7 are universal; tracks 8–9 use deterministic test vectors, not universal equivalence.',
                               'Archive improvements do not establish global optimality.',
                               'Standalone archive metrics are documentary; optional checkout mode recomputes them.',
                               'Local permutation translations are not NIST archive circuits.'],
                  records=[], baselines=[], failures=[])
    groups = collections.defaultdict(list)
    matrix_baselines = collections.defaultdict(list)

    def failure(stage, path, exc):
        # Never serialize a supplied local checkout path or exception payload.
        report['failures'].append(dict(stage=stage, path=path, error=type(exc).__name__))
        print(f'FAIL {stage}: {path} ({type(exc).__name__})', file=sys.stderr)

    targets = {}
    resub = []
    try:
        report['self_checks'] = self_checks()
        resub = json.loads((ROOT/'reports/mockturtle_xag_resub_benchmark.json').read_text())
        require(len(resub) == 4, 'resub export inventory')
        exports = {r['packaged_export'] for r in resub}
        require(len(exports) == 4, 'duplicate resub export')
        expected = {r['path'] for r in RECORDS + LOCAL_BASELINES} | exports
        actual = {p.relative_to(ROOT).as_posix() for p in circuit_files(ROOT/'circuits')}
        require(expected == actual, 'packaged inventory mismatch')
        target_path = ROOT/'circuits/track5_mds_linear/target_matrices.json'
        target_bytes = target_path.read_bytes()
        require(hashlib.sha256(target_bytes).hexdigest() == TARGET_MATRICES_SHA256, 'reference matrix file changed')
        report['target_matrices_sha256'] = TARGET_MATRICES_SHA256
        targets = json.loads(target_bytes)['maps']
        corpus = json.loads((ROOT/'reports/audited_corpus.json').read_text())['circuits']
        for spec in RECORDS:
            require(not any(x['kind']==spec['kind'] and dominates(x['metrics'], spec['expected'], ('AND','AND-depth','Gates','Gate-depth')) for x in corpus), 'dominated headline')
        require({r['kind'] for r in RECORDS if r['track']==5} <= set(targets), 'matrix coverage')
        for target in targets.values():
            n, m = target['inputs'], target['outputs']
            require(len(target['rows']) == m and all(0 <= int(r,16) < 1 << n for r in target['rows']), 'matrix dimensions')
    except Exception as exc:
        failure('inventory and self-checks', 'circuits', exc)

    report['resub_exports'] = []
    for spec in resub:
        try:
            c, row = inspect(spec['packaged_export'])
            require(row['sha256'] == spec['export_slp_sha256'], 'export bytes changed')
            physical = spec['exported']
            require(all(row['metrics'][k.upper()] == physical[k]
                        for k in ('and', 'xor', 'xnor', 'not')), 'export counts changed')
            require(row['metrics']['Gates'] == physical['total_gates'], 'export gates changed')
            kind = 'sha-variable' if 'var768' in spec['name'] else 'sha-fixed'
            row.update(status='PASS', kind=kind, proof=verify_function(c, kind))
            report['resub_exports'].append(row)
        except Exception as exc:
            failure('resub export', spec['packaged_export'], exc)

    for spec in LOCAL_BASELINES:
        try:
            c,row = inspect(spec['path'])
            require(row['metrics'] == spec['expected'] and row['sha256'] == spec['sha256'], 'baseline changed')
            row.update(kind=spec['kind'], status='PASS', provenance='local standard translation', proof=verify_function(c,spec['kind']))
            groups[spec['kind']].append(row)
            report['baselines'].append(row)
        except Exception as exc:
            failure('local baseline', spec['path'], exc)

    if args.nist_dir is not None:
        base = args.nist_dir.resolve()
        specs = {}
        for rel in BASELINE_PATHS:
            if '/aes/' in rel:
                kind = rel.split('/aes/')[1].split('/')[0]
            elif '/2021-linearmaps/' in rel: kind='linear'
            elif '/gf/' in rel: kind=pathlib.Path(rel).stem
            elif '/polymult/' in rel: kind='poly'+re.search(r'bin-poly-mult-(\d+)',rel.lower())[1]
            else: kind='sha-variable' if 'iv256' in rel else 'sha-fixed'
            specs[rel]=kind
        # Include added files in the same categories as well as the pinned inventory.
        for folder,kind in [('aes/aes-sbox','aes-sbox'),('aes/aes-invsbox','aes-invsbox'),
                            ('aes/aes-sbox-sel','aes-sbox-sel'),('2021-linearmaps/circuits','linear'),
                            ('gf',None),('polymult',None),('sha',None)]:
            for p in circuit_files(base/'data/slp'/folder):
                rel=p.relative_to(base).as_posix()
                k=kind
                if folder=='gf': k=p.stem
                if folder=='polymult': k='poly'+re.search(r'bin-poly-mult-(\d+)',p.name.lower())[1]
                if folder=='sha': k='sha-variable' if 'iv256' in p.name else 'sha-fixed'
                specs[rel]=k
        for rel,kind in sorted(specs.items()):
            label='nist-circuits/'+rel
            try:
                c,row=inspect(base/rel, baseline=True)
                row['path']=label
                if kind=='linear':
                    matrix_rel=rel.replace('/circuits/','/matrices/')
                    matrix_rel=str(pathlib.PurePosixPath(matrix_rel).with_name(pathlib.Path(rel).name.split('--')[0]+'.mat.txt'))
                    raw=(base/matrix_rel).read_bytes()
                    lines=[list(map(int,l.split())) for l in raw.decode().splitlines() if l.strip()]
                    require(lines[0]==[1] and len(lines[1])==2,'matrix format')
                    m,n=lines[1]; rows=lines[2:]
                    require(len(rows)==m and all(len(r)==n and set(r)<={0,1} for r in rows),'matrix dimensions')
                    sig=(n,tuple(sum(b<<(i+1) for i,b in enumerate(r)) for r in rows))
                    require(signature(c)==sig,'archive matrix mismatch')
                    map_name=pathlib.Path(rel).name.split('--')[0]
                    if map_name in targets:
                        target=targets[map_name]
                        require(sig==(target['inputs'],tuple(int(r,16)<<1 for r in target['rows'])),'packaged matrix disagrees with archive')
                        if rel==target['archive_path']:
                            require(row['metrics']==target['archive_metrics'],'archive metrics changed')
                            require(hashlib.sha256(raw).hexdigest()==target['matrix_sha256'],'archive matrix bytes changed')
                    matrix_baselines[sig].append(row)
                    row['proof']=dict(method='exact GF(2) matrix and affine offset',universal=True)
                    row['matrix_reference']=dict(path='nist-circuits/'+matrix_rel,sha256=hashlib.sha256(raw).hexdigest())
                else:
                    row['proof']=verify_function(c,kind)
                    groups[kind].append(row)
                row.update(kind=kind,status='PASS',provenance='optional NIST checkout',literal_policy='Upstream literals evaluated and disclosed')
                report['baselines'].append(row)
            except Exception as exc:
                failure('NIST baseline',label,exc)

    for spec in RECORDS:
        row=dict(track=spec['track'],kind=spec['kind'],path=spec['path'],status='FAIL')
        try:
            c,inspected=inspect(spec['path'])
            row.update(inspected)
            require(row['sha256']==spec['sha256'],'pinned circuit bytes changed')
            require(row['metrics']==spec['expected'],'headline metrics changed')
            kind=spec['kind']
            if spec['track']==5:
                target=targets[kind]
                sig=(target['inputs'],tuple(int(r,16)<<1 for r in target['rows']))
                require(signature(c)==sig,'exact GF(2) matrix or affine offset mismatch')
                row['proof']=dict(method='exact GF(2) map against packaged independent archive matrix; zero affine offset',universal=True,proven_assignments=1<<len(c.inputs))
                row['archive_comparison']=dict(metrics=target['archive_metrics'],recomputed=bool(args.nist_dir),scope='specified archive circuit')
                if args.nist_dir: row['comparison']=compare(row['metrics'],matrix_baselines[sig])
            else:
                row['proof']=verify_function(c,kind)
                if groups[kind]: row['comparison']=compare(row['metrics'],groups[kind],spec['track'] in (1,2,3))
            if spec['track']==9 or (kind=='sha-variable' and spec['expected']['NOT']==0):
                require(row['metrics']['NOT']==0,'zero-NOT claim')
            row['status']='PASS'
        except Exception as exc:
            row['error']=type(exc).__name__
            failure('record',spec['path'],exc)
        report['records'].append(row)
    for track in range(1,10):
        rows=[r for r in report['records'] if r['track']==track]
        print(f"Track {track}: {sum(r['status']=='PASS' for r in rows)}/{len(rows)} PASS",flush=True)
    report['elapsed_seconds']=round(time.monotonic()-start,3)
    report['status']='FAIL' if report['failures'] else 'PASS'
    dest=ROOT/'reports/master_verification.json'
    dest.parent.mkdir(parents=True,exist_ok=True)
    temp=dest.with_suffix('.json.tmp')
    temp.write_text(json.dumps(report,sort_keys=True,separators=(',', ':'))+'\n')
    temp.replace(dest)
    print(f"{report['status']}: {len(report['records'])} records; {len(report['baselines'])} baselines; {len(report['failures'])} failures; {report['elapsed_seconds']} s")
    print('Report: reports/master_verification.json')
    return int(bool(report['failures']))


if __name__ == '__main__':
    sys.exit(run())
