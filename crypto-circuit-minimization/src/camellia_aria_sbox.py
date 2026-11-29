#!/usr/bin/env python3
"""Standalone Camellia S1 / ARIA S2 verifier and AES topology transport (Python 3.9+).

verify --target camellia|aria2 FILE... : exhaustive, MSB-first, fail closed.
check : independently check algebra and all 2,040 affine pairs per target.
benchmark : export top 16 heuristic embeddings and run eight 60-second screens.
transport --target TARGET --source FILE --output FILE --c 1 --k 0

Matrices use LSB-first row masks; circuits use MSB-first inputs/outputs.
Only the Python standard library is required; benchmark uses existing circuit-opt.
Parser and topology synthesis adapted from verifier.py / sm4_2040_sweep.py;
kept here so verification has no repository imports or executable metadata.
"""
from __future__ import annotations
import argparse
import collections
import dataclasses
import hashlib
import json
import math
import pathlib
import re
import subprocess
import sys
import time
from collections import Counter
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'reports/track-a/camellia-aria'
SOURCES = ROOT / 'nist-circuits/data/slp/aes/aes-sbox'

def popcount(x):
    return bin(x).count('1')

OPS = {'AND': 2, 'XOR': 2, 'XNOR': 2, 'NOT': 1}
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
            gd[g.out] = 1 + max(gd[a] for a in g.args)
            ad[g.out] = (g.op == 'AND') + max(ad[a] for a in g.args)
        return {'AND': counts['AND'], 'AND-depth': max(ad.values(), default=0),
                'XOR': counts['XOR'], 'XNOR': counts['XNOR'], 'NOT': counts['NOT'],
                'Gates': len(self.gates), 'Gate-depth': max(gd.values(), default=0)}

    def evaluate(self, inputs, mask=1):
        if len(inputs) != len(self.inputs):
            raise ValueError('input width mismatch')
        v = dict(zip(self.inputs, inputs))
        v.update({'0': 0, '1': mask})
        for g in self.gates:
            a = v[g.args[0]]
            b = v[g.args[-1]]
            v[g.out] = {'AND': lambda: a & b, 'XOR': lambda: a ^ b,
                        'XNOR': lambda: a ^ b ^ mask, 'NOT': lambda: a ^ mask}[g.op]()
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
    return parse_text(pathlib.Path(path).read_text())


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
                seen = set(decl['Inputs']) | {'0', '1'}
                state = 'slp'
            elif state == 'slp' and line == 'end SLP': state = 'end'
            elif state == 'slp':
                parts = line.split()
                if parts[0] not in OPS or len(parts) != OPS[parts[0]]+2: raise ValueError('unknown gate or wrong arity')
                op, out, *args = parts
                if out not in decl['Outputs'] and out not in decl['Internal']: raise ValueError('undeclared gate destination')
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


def mul(a, b):
    z = 0
    for _ in range(8):
        if b & 1: z ^= a
        a = ((a << 1) ^ (0x11b if a & 128 else 0)) & 255
        b >>= 1
    return z


def power(a, n):
    z = 1
    while n:
        if n & 1: z = mul(z, a)
        a = mul(a, a)
        n >>= 1
    return z


def sbox(x):
    a = power(x,254)
    return a ^ ((a<<1 | a>>7)&255) ^ ((a<<2 | a>>6)&255) ^ ((a<<3 | a>>5)&255) ^ ((a<<4 | a>>4)&255) ^ 0x63

SBOX = [sbox(i) for i in range(256)]
# Independent published table (FIPS 197, Table 4) cross-checks field arithmetic.
FIPS = bytes.fromhex('''
637c777bf26b6fc53001672bfed7ab76 ca82c97dfa5947f0add4a2af9ca472c0
b7fd9326363ff7cc34a5e5f171d83115 04c723c31896059a071280e2eb27b275
09832c1a1b6e5aa0523bd6b329e32f84 53d100ed20fcb15b6acbbe394a4c58cf
d0efaafb434d338545f9027f503c9fa8 51a3408f929d38f5bcb6da2110fff3d2
cd0c13ec5f974417c4a77e3d645d1973 60814fdc222a908846eeb814de5e0bdb
e0323a0a4906245cc2d3ac629195e479 e7c8376d8dd54ea96c56f4ea657aae08
ba78252e1ca6b4c6e8dd741f4bbd8b8a 703eb5664803f60e613557b986c11d9e
e1f8981169d98e949b1e87e9ce5528df 8ca1890dbfe6426841992d0fb054bb16''')
if bytes(SBOX) != FIPS: raise RuntimeError('reference implementation/table mismatch')
INV = [SBOX.index(i) for i in range(256)]


def gf_mul(a: int, b: int, mod: int) -> int:
    res = 0
    for _ in range(8):
        if b & 1:
            res ^= a
        hi = a & 0x80
        a = (a << 1) & 0xFF
        if hi:
            a ^= mod & 0xFF
        b >>= 1
    return res

def gf_pow(a: int, e: int, mod: int) -> int:
    res = 1
    while e:
        if e & 1:
            res = gf_mul(res, a, mod)
        a = gf_mul(a, a, mod)
        e >>= 1
    return res

def rotl8(x: int, k: int) -> int:
    return ((x << k) | (x >> (8 - k))) & 0xFF

def aes_affine(x: int) -> int:
    return x ^ rotl8(x, 1) ^ rotl8(x, 2) ^ rotl8(x, 3) ^ rotl8(x, 4) ^ 0x63

def mat_mul_vec(rows: list[int], x: int) -> int:
    out = 0
    for i, r in enumerate(rows):
        if popcount(r & x) & 1:
            out |= 1 << i
    return out


def mat_inv(rows: list[int]) -> list[int]:
    aug = [(rows[i] << 8) | (1 << i) for i in range(8)]
    for col in range(8):
        piv = next(r for r in range(col, 8) if (aug[r] >> (8 + col)) & 1)
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(8):
            if r != col and ((aug[r] >> (8 + col)) & 1):
                aug[r] ^= aug[col]
    return [aug[i] & 0xFF for i in range(8)]


def linear_rows_of_affine(fn) -> tuple[list[int], int]:
    c = fn(0)
    cols = [fn(1 << k) ^ c for k in range(8)]
    rows = [sum(((cols[k] >> i) & 1) << k for k in range(8)) for i in range(8)]
    return rows, c


def mat_mul(A: list[int], B: list[int]) -> list[int]:
    # (A*B)*x = A*(B*x)
    cols = [mat_mul_vec(A, mat_mul_vec(B, 1 << k)) for k in range(8)]
    return [sum(((cols[k] >> i) & 1) << k for k in range(8)) for i in range(8)]



def xor_select(rows, mask):
    result = 0
    while mask:
        bit = mask & -mask
        result ^= rows[bit.bit_length() - 1]
        mask ^= bit
    return result


def lut(rows):
    out = [0] * 256
    for i in range(1, 256):
        b = i & -i
        out[i] = out[i ^ b] ^ rows[b.bit_length() - 1]
    return out


def rev8(x):
    return int(f'{x:08b}'[::-1], 2)


def extract(circuit):
    forms, atoms, levels, ands = circuit.affine()
    # Include each unique pure input cone consumed by any AND, plus the
    # input projection of mixed later operands and direct output terms.
    stage1 = sorted({f >> 1 for _, args, level in ands if level == 1 for f in args})
    boundary = sorted({(f >> 1) & 255 for _, args, _ in ands for f in args
                       if (f >> 1) & 255} |
                      {(forms[w] >> 1) & 255 for w in circuit.outputs if (forms[w] >> 1) & 255})
    return dict(circuit=circuit, forms=forms, atoms=atoms, ands=ands, stage1=stage1,
                boundary=boundary, outputs=[forms[w] for w in circuit.outputs])


def substitute(f, e):
    return (f & ~511) ^ (f & 1) ^ e['input_lut'][(f >> 1) & 255]


def composed_outputs(model, e):
    # First substitute input columns, then left-multiply output rows by V.
    rows = [substitute(f, e) for f in model['outputs']]
    return [xor_select(rows, selector) ^ ((e['vb'] >> (7-i)) & 1)
            for i, selector in enumerate(e['selectors'])]


def rank(model, es):
    result = []
    for idx, e in enumerate(es):
        in_weight = sum(popcount(e['input_lut'][r] >> 1) for r in model['boundary'])
        out_weight = sum(popcount(f >> 1) for f in composed_outputs(model, e))
        result.append(dict(embedding=idx, c=e['c'], k=e['k'],
                           input_weight=in_weight, output_weight=out_weight,
                           weight=in_weight + out_weight))
    return sorted(result, key=lambda r: (r['weight'], r['c'], r['k']))


class Synth:
    """Deterministic Paar sharing per AND level, reusing earlier affine wires.

    Operands of a level are synthesized together; atoms are introduced only
    after their AND exists. Constants are folded into final XNOR/NOT gates.
    """
    def __init__(self):
        self.gates = []
        self.wires = {0: '0', 1: '1', **{1 << (i+1): f'x{i}' for i in range(8)}}

    def gate(self, op, args):
        name = f't{len(self.gates)}'
        self.gates.append(Gate(op, name, tuple(args)))
        return name

    def wire(self, f):
        if f not in self.wires:
            if (f ^ 1) in self.wires:
                self.wires[f] = self.gate('NOT', [self.wires[f ^ 1]])
            else:
                raise ValueError('unsynthesized form')
        return self.wires[f]

    def batch(self, targets):
        pending = sorted(set(targets) - self.wires.keys())
        reps = {}
        for f in pending:
            r = f & ~1
            parts = set()
            # Greedy subset reuse, preferring the largest available form.
            for form in sorted((v for v in self.wires if v > 1),
                               key=lambda v: (-popcount(v >> 1), v)):
                linear = form & ~1
                if linear & r == linear:
                    parts.add(form)
                    r ^= linear
            if r:
                raise ValueError('unavailable atom')
            reps[f] = parts
        while True:
            counts = Counter(pair for terms in reps.values() for pair in combinations(sorted(terms), 2))
            if not counts:
                break
            pair, freq = min(counts.items(), key=lambda p: (-p[1], p[0]))
            if freq < 2:
                break
            a, b = pair
            form = a ^ b
            if form not in self.wires:
                self.wires[form] = self.gate('XOR', [self.wire(a), self.wire(b)])
            for terms in reps.values():
                if a in terms and b in terms:
                    terms.remove(a)
                    terms.remove(b)
                    if form in terms:
                        terms.remove(form)
                    else:
                        terms.add(form)
        for f, terms in reps.items():
            if f in self.wires:
                continue
            terms = sorted(terms)
            if not terms:
                self.wires[f] = str(f & 1)
                continue
            acc = terms[0]
            for j, term in enumerate(terms[1:], 1):
                new = acc ^ term
                flip = (new ^ f) & 1 if j == len(terms)-1 else 0
                new ^= flip
                if new not in self.wires:
                    self.wires[new] = self.gate('XNOR' if flip else 'XOR',
                                                [self.wire(acc), self.wire(term)])
                acc = new
            if len(terms) == 1:
                self.wire(f)
            else:
                self.wires[f] = self.wire(acc)


def synthesize_levels(model, e):
    s = Synth()
    for level in sorted({level for _, _, level in model['ands']}):
        group = [(i, args) for i, (_, args, lev) in enumerate(model['ands']) if lev == level]
        operands = [substitute(f, e) for _, args in group for f in args]
        # Precompute all pure-input boundary forms alongside first-level cones.
        if level == 1:
            operands += [e['input_lut'][r] for r in model['boundary']]
        s.batch(operands)
        for i, args in group:
            s.wires[1 << (9+i)] = s.gate('AND', [s.wire(substitute(f, e)) for f in args])
    outputs = composed_outputs(model, e)
    s.batch(outputs)
    names = [s.wire(f) for f in outputs]
    # Rename unique output destinations instead of charging artificial copies.
    rename = {name: f'y{i}' for i, name in enumerate(names)
              if name.startswith('t') and names.count(name) == 1}
    gates = [Gate(g.op, rename.get(g.out, g.out), tuple(rename.get(a, a) for a in g.args)) for g in s.gates]
    for i, name in enumerate(names):
        if name not in rename:
            gates.append(Gate('XOR', f'y{i}', (name, '0')))
    # Trim unused linear work introduced by boundary lookahead.
    live = {f'y{i}' for i in range(8)}
    kept = []
    for g in reversed(gates):
        if g.out in live:
            kept.append(g)
            live.update(g.args)
    gates = list(reversed(kept))
    return Circuit('transport-2040', [f'x{i}' for i in range(8)], [f'y{i}' for i in range(8)],
                   [g.out for g in gates if not g.out.startswith('y')], gates)


def synthesize_preserved(model, e):
    """Preserve internal AES sharing; compose only boundary linear cones."""
    s = Synth()
    circuit = model['circuit']
    forms = model['forms']
    by_name = {g.out: g for g in circuit.gates}
    needed = set()
    boundary = set()

    def visit(name):
        if forms[name] < 512:
            boundary.add(substitute(forms[name], e))
            return
        if name in needed:
            return
        needed.add(name)
        for arg in by_name[name].args:
            visit(arg)

    for g, _, _ in model['ands']:
        visit(g.out)
    s.batch(sorted(boundary))
    for g in circuit.gates:
        if g.out not in needed:
            continue
        f = substitute(forms[g.out], e)
        if f not in s.wires:
            s.wires[f] = s.gate(g.op, [s.wire(substitute(forms[a], e)) for a in g.args])
    outputs = composed_outputs(model, e)
    s.batch(outputs)
    names = [s.wire(f) for f in outputs]
    rename = {name: f'y{i}' for i, name in enumerate(names)
              if name.startswith('t') and names.count(name) == 1}
    gates = [Gate(g.op, rename.get(g.out, g.out), tuple(rename.get(a, a) for a in g.args)) for g in s.gates]
    for i, name in enumerate(names):
        if name not in rename:
            gates.append(Gate('XOR', f'y{i}', (name, '0')))
    live = {f'y{i}' for i in range(8)}
    kept = []
    for g in reversed(gates):
        if g.out in live:
            kept.append(g)
            live.update(g.args)
    gates = list(reversed(kept))
    return Circuit('transport-2040', [f'x{i}' for i in range(8)], [f'y{i}' for i in range(8)],
                   [g.out for g in gates if not g.out.startswith('y')], gates)


def synthesize(model, e):
    return min((synthesize_levels(model, e), synthesize_preserved(model, e)),
               key=lambda c: (c.metrics()['Gates'], c.metrics()['Gate-depth']))


def write_circuit(c, path):
    path.write_text('\n'.join(['%NCFF-0.1-2026 (NIST Circuit File Format)',
        f'begin circuit {c.name}', 'Inputs: ' + ' '.join(c.inputs),
        'Outputs: ' + ' '.join(c.outputs), 'Internal: ' + ' '.join(c.internal),
        'GateSyntax: GateName Output Inputs', 'begin SLP',
        *[f'{g.op} {g.out} ' + ' '.join(g.args) for g in c.gates], 'end SLP', 'end circuit', '']))


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n')


# RFC 3713 section 2.4.1: decimal bytes, transcribed independently of algebra.
# https://www.rfc-editor.org/rfc/rfc3713.html#section-2.4.1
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

# RFC 5794 section 2.4.2 SB2 (not SB1, SB3 or SB4).
# https://www.rfc-editor.org/rfc/rfc5794.html#section-2.4.2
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
TABLES = {'camellia': CAMELLIA_SBOX1, 'aria2': ARIA_S2}
AES_SBOX = FIPS

# Camellia specification v2 section 4.5, pp. 11-12:
# https://info.isl.ntt.co.jp/crypt/eng/camellia/dl/01espec.pdf
# a1 is the MSB. g inverts the tower-coordinate byte, NOT a polynomial byte!
CAM_F_TERMS = [(6,2),(7,1),(8,5,3),(8,3),(7,4),(5,2),(8,1),(6,4)]
CAM_H_TERMS = [(5,6,2),(6,2),(7,4),(8,2),(7,3),(8,1),(5,1),(6,3)]


def msb_linear(terms, x):
    return sum((sum((x >> (8-j)) & 1 for j in row) % 2) << (7-i)
               for i, row in enumerate(terms))


# ARIA B rows are LSB-first, as are its input/output vectors. d = 0xe2.
# Formula also documented in ETRI Journal 30(5), 2008, equations (1)-(2):
# https://ksp.etri.re.kr/ksp/article/file/61110.pdf
ARIA_B = [0x7a, 0xbc, 0xeb, 0xb9, 0x34, 0x81, 0xba, 0xcb]
ARIA_D = 0xe2


def rows_from_columns(cols):
    return [sum(((cols[j] >> i) & 1) << j for j in range(8)) for i in range(8)]


def camellia_basis():
    # beta is polynomial X in GF(2)[X]/(X^8+X^6+X^5+X^3+1).
    # alpha = beta^238 = beta^6+beta^5+beta^3+beta^2 = 0x6c.
    # low nibble is 1,alpha,alpha^2,alpha^3; high nibble is beta times it.
    alpha = gf_pow(2, 238, 0x169)
    if alpha != 0x6c or gf_pow(alpha, 4, 0x169) ^ alpha ^ 1:
        raise ValueError('Camellia tower basis mismatch')
    cols = [gf_mul(gf_pow(alpha, j, 0x169), b, 0x169)
            for b in (1, 2) for j in range(4)]
    return rows_from_columns(cols)


def algebraic_tables():
    t = camellia_basis()
    ti = mat_inv(t)
    cam = []
    for x in range(256):
        z = msb_linear(CAM_F_TERMS, x ^ 0xc5)
        z = mat_mul_vec(t, z)
        z = gf_pow(z, 254, 0x169)
        z = mat_mul_vec(ti, z)
        cam.append(msb_linear(CAM_H_TERMS, z) ^ 0x6e)
    aria = [mat_mul_vec(ARIA_B, gf_pow(x, 247, 0x11b)) ^ ARIA_D
            for x in range(256)]
    return {'camellia': bytes(cam), 'aria2': bytes(aria)}


def check_algebra():
    for target, actual in algebraic_tables().items():
        expected = TABLES[target]
        if len(expected) != 256 or len(set(expected)) != 256:
            raise ValueError(target + ': malformed reference table')
        if actual != expected:
            x = next(i for i in range(256) if actual[i] != expected[i])
            raise ValueError(f'{target} algebra mismatch x={x:02x}: {actual[x]:02x} != {expected[x]:02x}')
    return {t: '256/256 algebra versus official RFC table PASS' for t in TABLES}


def target_layers(target):
    """Return P,p,Q,q such that target(x)=Q inv_11b(P x+p)+q.

    Camellia field conversion is derived from a root, never fitted to its table.
    ARIA's output layer explicitly absorbs Frobenius^3 (raising to 8).
    """
    if target == 'aria2':
        frob3, _ = linear_rows_of_affine(lambda x: gf_pow(x, 8, 0x11b))
        return [1 << i for i in range(8)], 0, mat_mul(ARIA_B, frob3), ARIA_D
    if target != 'camellia':
        raise ValueError('unknown target')
    roots = [r for r in range(1, 256)
             if gf_pow(r, 8, 0x11b) ^ gf_pow(r, 6, 0x11b)
             ^ gf_pow(r, 5, 0x11b) ^ gf_pow(r, 3, 0x11b) ^ 1 == 0]
    if len(roots) != 8:
        raise ValueError('expected eight Camellia field roots')
    phi = rows_from_columns([gf_pow(roots[0], j, 0x11b) for j in range(8)])
    t = camellia_basis()
    f, _ = linear_rows_of_affine(lambda x: msb_linear(CAM_F_TERMS, x))
    h, _ = linear_rows_of_affine(lambda x: msb_linear(CAM_H_TERMS, x))
    p = mat_mul(phi, mat_mul(t, f))
    q = mat_mul(h, mat_mul(mat_inv(t), mat_inv(phi)))
    return p, mat_mul_vec(p, 0xc5), q, 0x6e


def embeddings(target):
    """All 255*8 scalar/Frobenius transports, in actual exponent k order.

    Write target=Q inv(Px+p)+q and AES=A inv(x)+a.
    U(x)=c*(Px+p)^(2^k).
    inv(U(x))=c^-1*inv(Px+p)^(2^k), including zero.
    V(y)=Q*(c*A^-1(y+a))^(2^(8-k))+q.
    Thus V(AES(U(x)))=target(x). These 2,040 U are distinct because
    equality at z=1 fixes c, and equality on the field fixes k modulo 8.
    This enumerates the scalar/Galois family, not arbitrary affine searches.
    """
    p, pb, q, qb = target_layers(target)
    a, ab = linear_rows_of_affine(aes_affine)
    ai = mat_inv(a)
    result = []
    for k in range(8):
        f, _ = linear_rows_of_affine(lambda x: gf_pow(x, 1 << k, 0x11b))
        fi, _ = linear_rows_of_affine(lambda x: gf_pow(x, 1 << ((8-k) % 8), 0x11b))
        for c in range(1, 256):
            m, _ = linear_rows_of_affine(lambda x: gf_mul(c, x, 0x11b))
            mf = mat_mul(m, f)
            u, ub = mat_mul(mf, p), mat_mul_vec(mf, pb)
            v = mat_mul(q, mat_mul(fi, mat_mul(m, ai)))
            vb = mat_mul_vec(v, ab) ^ qb
            ur = [(rev8(u[7-i]) << 1) | ((ub >> (7-i)) & 1) for i in range(8)]
            result.append(dict(c=c, k=k, U=u, ub=ub, V=v, vb=vb,
                               input_lut=lut(ur), selectors=[rev8(v[7-i]) for i in range(8)]))
    if len({tuple(e['U']) + (e['ub'],) for e in result}) != 2040:
        raise ValueError('affine pairs are not distinct')
    return result


def check_embeddings(target, es):
    if len(es) != 2040:
        raise ValueError('expected exactly 2040 embeddings')
    for e in es:
        mat_inv(e['U'])
        mat_inv(e['V'])
        for x in range(256):
            actual = mat_mul_vec(e['V'], AES_SBOX[mat_mul_vec(e['U'], x) ^ e['ub']]) ^ e['vb']
            if actual != TABLES[target][x]:
                raise ValueError(f'{target} bad c={e["c"]} k={e["k"]} x={x}')
    return '2040 distinct invertible pairs x 256 inputs = 522240/522240 PASS'


def verify_circuit(c, table):
    if len(c.inputs) != 8 or len(c.outputs) != 8:
        raise ValueError('S-box interface must be exactly 8 inputs and 8 outputs')
    vals = c.evaluate([sum(((x >> (7-i)) & 1) << x for x in range(256))
                       for i in range(8)], (1 << 256)-1)
    for i, wire in enumerate(c.outputs):
        want = sum(((y >> (7-i)) & 1) << x for x, y in enumerate(table))
        diff = vals[wire] ^ want
        if diff:
            x = (diff & -diff).bit_length()-1
            raise ValueError(f'truth table mismatch at input 0x{x:02x}, output bit {7-i}')
    return c.metrics()


def verify_file(target, path):
    return dict(file=str(path), target=target, metrics=verify_circuit(parse(path), TABLES[target]),
                proof='256/256 PASS (official RFC table, MSB-first)')

# All six verified 2026 topologies are supported. The default benchmark selects
# the four requested families; --all-topologies additionally exports the other two.
TOPOLOGIES = {
    'a32-ad7-g103': 'aes-sbox-a32-ad7-g103-gd32-xx71-10.circ.txt',
    'a28-ad5-g124': 'aes-sbox-a28-ad5-g124-gd27-xx96-26.circ.txt',
    'a28-ad4-g131': 'aes-sbox-a28-ad4-g131-gd31-xx103-43.circ.txt',
    'a35-ad3-g139': 'aes-sbox-a35-ad3-g139-gd27-xx104-38.circ.txt',
    'a32-ad5-g104': 'aes-sbox-a32-ad5-g104-gd30-xx72-5.circ.txt',
    'a33-ad4-g105': 'aes-sbox-a33-ad4-g105-gd25-xx72-6.circ.txt',
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def summary_table(records):
    lines = [f'{"Target / topology":34s} {"AND":>4} {"AD":>3} {"Gates":>6} {"Gate-Depth":>10}  Verification']
    for r in records:
        m = r['metrics']
        label = r.get('label', r['file'])
        lines.append(f'{label:34s} {m["AND"]:4d} {m["AND-depth"]:3d} {m["Gates"]:6d} {m["Gate-depth"]:10d}  256/256 PASS')
    return '\n'.join(lines)


def screen(record, seconds, threads):
    src = Path(record['file'])
    dst = src.parent / 'optimized.circ.txt'
    command = [str(ROOT / 'rust-opt/target/release/circuit-opt'), 'circopt',
               str(src), str(dst), '--mode', 'full', '--seconds', str(seconds),
               '--threads', str(threads), '--and-depth', str(record['metrics']['AND-depth']),
               '--seed', '2040']
    start = time.monotonic()
    run = subprocess.run(command, capture_output=True, text=True, timeout=seconds+120)
    (src.parent / 'optimizer.log').write_text(run.stdout + '\n' + run.stderr)
    if run.returncode:
        raise RuntimeError(f'optimizer failed for {src}: {run.stderr}')
    verified = verify_file(record['target'], dst)
    m = verified['metrics']
    if (m['AND'], m['AND-depth']) != (record['metrics']['AND'], record['metrics']['AND-depth']):
        raise ValueError('optimizer changed nonlinear topology metrics')
    verified.update(label=record['label'], command=command,
                    elapsed_seconds=time.monotonic()-start, sha256=sha256(dst),
                    optimizer=json.loads(run.stdout), seed_gates=record['metrics']['Gates'])
    save_json(src.parent / 'optimization.json', verified)
    return verified


def benchmark(args):
    from concurrent.futures import ThreadPoolExecutor, as_completed
    OUT.mkdir(parents=True, exist_ok=True)
    report = dict(algebra=check_algebra(), pairs={}, sources=[], variants=[], optimized=[],
                  ranking='Hamming weight across all 2040; synthesize top 60 with both level-wise and preserved-core Paar; export best 16 by Gates, Gate-depth, weight, c, k. Heuristic, not a global gate minimum.',
                  matrix_convention='U,V: 8 LSB-first row masks; affine offsets ub,vb; U(x)=U*x XOR ub, V(y)=V*y XOR vb; k is Frobenius exponent.')
    # Verify all six sources and transport each once for both targets, even in
    # the four-family default benchmark. This explicitly covers 104-G and 105-G.
    models = {}
    for label, filename in TOPOLOGIES.items():
        src = SOURCES / filename
        c = parse(src)
        metrics = verify_circuit(c, AES_SBOX)
        expected = tuple(map(int, re.fullmatch(r'a(\d+)-ad(\d+)-g(\d+)', label).groups()))
        if (metrics['AND'], metrics['AND-depth'], metrics['Gates']) != expected:
            raise ValueError('AES source metrics mismatch: ' + str(src))
        models[label] = extract(c)
        report['sources'].append(dict(label=label, file=str(src), sha256=sha256(src), metrics=metrics, proof='256/256 AES PASS'))
    tops = []
    for target in TABLES:
        es = embeddings(target)
        report['pairs'][target] = check_embeddings(target, es)
        print(f'{target}: algebra 256/256 PASS; {report["pairs"][target]}', flush=True)
        directory = OUT / target
        directory.mkdir(exist_ok=True)
        save_json(directory / 'embeddings.json', [{k: e[k] for k in ('c','k','U','ub','V','vb')} for e in es])
        for index, (label, model) in enumerate(models.items()):
            baseline = model['circuit'].metrics()
            coverage = synthesize(model, es[0])
            cm = verify_circuit(coverage, TABLES[target])
            if (cm['AND'], cm['AND-depth']) != (baseline['AND'], baseline['AND-depth']):
                raise ValueError('transport changed nonlinear topology')
            if index >= 4 and not args.all_topologies:
                dst = directory / (label + '-coverage.circ.txt')
                write_circuit(coverage, dst)
                report.setdefault('extra_topology_coverage', []).append(verify_file(target, dst))
                continue
            dest = directory / label
            dest.mkdir(exist_ok=True)
            ranked = rank(model, es)
            save_json(dest / 'ranking-2040.json', ranked)
            refined = []
            for r in ranked[:60]:
                c = synthesize(model, es[r['embedding']])
                metrics = verify_circuit(c, TABLES[target])
                if (metrics['AND'], metrics['AND-depth']) != (baseline['AND'], baseline['AND-depth']):
                    raise ValueError('transport changed nonlinear topology')
                refined.append((r, c, metrics))
            refined.sort(key=lambda item: (item[2]['Gates'], item[2]['Gate-depth'], item[0]['weight'], item[0]['c'], item[0]['k']))
            save_json(dest / 'refined-60.json', [dict(r, metrics=m) for r, c, m in refined])
            seeds = []
            for rank_no, (r, c, metrics) in enumerate(refined[:16], 1):
                dst = dest / f'rank{rank_no:02d}-c{r["c"]:03d}-k{r["k"]}.circ.txt'
                write_circuit(c, dst)
                proof = verify_file(target, dst)
                proof.update(r, rank=rank_no, sha256=sha256(dst), label=target+'/'+label)
                seeds.append(proof)
            report['variants'].append(dict(target=target, topology=label, seeds=seeds))
            tops.append(seeds[0])
            print(f'{target}/{label}: 16 verified seeds; best G={seeds[0]["metrics"]["Gates"]}', flush=True)
    save_json(OUT / 'summary.json', report)
    if not args.skip_optimize:
        print(f'Running {len(tops)} full-mode screens, {args.seconds}s each, {args.jobs} concurrent jobs...', flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(screen, r, args.seconds, args.threads) for r in tops]
            for future in as_completed(futures):
                record = future.result()
                report['optimized'].append(record)
                save_json(OUT / 'summary.json', report)
                print(f'{record["label"]}: optimized {record["seed_gates"]} -> {record["metrics"]["Gates"]} gates; 256/256 PASS', flush=True)
    report['optimized'].sort(key=lambda r: r['label'])
    table = summary_table(report['optimized'] or tops)
    save_json(OUT / 'summary.json', report)
    (OUT / 'report.txt').write_text('Camellia S1 / ARIA S2 exact transport\n'
        + 'Both algebraic definitions: 256/256 PASS. Each target: 2040 x 256 affine checks PASS.\n'
        + report['ranking'] + '\n\n' + table + '\n')
    print('\n' + table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    vp = sub.add_parser('verify', help='standalone exhaustive RFC-table verification')
    vp.add_argument('--target', choices=TABLES, required=True)
    vp.add_argument('files', nargs='+')
    sub.add_parser('check', help='verify algebra and every affine pair')
    bp = sub.add_parser('benchmark', help='export seeds and run local full-mode screens')
    bp.add_argument('--seconds', type=float, default=60)
    bp.add_argument('--threads', type=int, default=2)
    bp.add_argument('--jobs', type=int, default=4)
    bp.add_argument('--skip-optimize', action='store_true')
    bp.add_argument('--all-topologies', action='store_true')
    tp = sub.add_parser('transport', help='transport any verified AES circuit')
    tp.add_argument('--target', choices=TABLES, required=True)
    tp.add_argument('--source', type=Path, required=True)
    tp.add_argument('--output', type=Path, required=True)
    tp.add_argument('--c', type=int, choices=range(1,256), default=1)
    tp.add_argument('--k', type=int, choices=range(8), default=0)
    args = parser.parse_args()
    if args.command == 'verify':
        records, failed = [], False
        for path in args.files:
            try:
                records.append(verify_file(args.target, path))
            except (ValueError, OSError) as exc:
                print(f'{path}: FAIL: {exc}', file=sys.stderr)
                failed = True
        if records:
            print(summary_table(records))
        return int(failed)
    if args.command == 'check':
        print(json.dumps(check_algebra(), indent=2))
        for target in TABLES:
            print(target + ': ' + check_embeddings(target, embeddings(target)), flush=True)
    elif args.command == 'benchmark':
        if not math.isfinite(args.seconds) or args.seconds <= 0 or args.threads < 1 or args.jobs < 1:
            parser.error('seconds must be positive and finite; jobs/threads must be positive')
        benchmark(args)
    else:
        check_algebra()
        c = parse(args.source)
        verify_circuit(c, AES_SBOX)
        e = next(e for e in embeddings(args.target) if e['c'] == args.c and e['k'] == args.k)
        result = synthesize(extract(c), e)
        verify_circuit(result, TABLES[args.target])
        # All generated artifacts stay under the explicitly allowed report tree.
        if OUT.resolve() not in args.output.resolve().parents:
            parser.error('--output must be inside reports/track-a/camellia-aria/')
        args.output.parent.mkdir(parents=True, exist_ok=True)
        write_circuit(result, args.output)
        print(summary_table([verify_file(args.target, args.output)]))
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as exc:
        print('FAIL: ' + str(exc), file=sys.stderr)
        sys.exit(1)
