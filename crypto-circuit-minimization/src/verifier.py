#!/usr/bin/env python3
"""Fail-closed NIST straight-line circuit parser and independent AES verifier.
No eval, executable metadata, random equivalence tests, or trusted metric headers.
"""
from __future__ import annotations
import argparse, collections, dataclasses, json, pathlib, re, sys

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


def mix(x, inverse=False):
    row = [14,11,13,9] if inverse else [2,3,1,1]
    b = [(x>>(8*i))&255 for i in range(4)]
    return sum((mul(row[(-i)%4],b[0]) ^ mul(row[(1-i)%4],b[1]) ^ mul(row[(2-i)%4],b[2]) ^ mul(row[(3-i)%4],b[3])) << (8*i) for i in range(4))


def infer_kind(name):
    name = name.lower()
    if 'invmixcol' in name: return 'invmixcols'
    if 'mixcol' in name: return 'mixcols'
    if 'invsbox' in name or 'sbox-rev' in name: return 'invsbox'
    if 'sbox' in name: return 'sbox'
    raise ValueError('cannot infer function; specify --kind or --reference')


def verify(c, kind=None):
    kind = kind or infer_kind(c.name)
    if kind in ('sbox','invsbox'):
        if len(c.inputs)!=8 or len(c.outputs)!=8: raise ValueError('S-box must be 8 -> 8')
        # NIST U0/x0 and S0/y0 are MSB for these S-box families.
        v = c.evaluate([sum(((x>>(7-i))&1)<<x for x in range(256)) for i in range(8)], (1<<256)-1)
        ref = SBOX if kind=='sbox' else INV
        for i,w in enumerate(c.outputs):
            want = sum(((y>>(7-i))&1)<<x for x,y in enumerate(ref))
            if v[w] != want: raise ValueError(f'{kind} mismatch at input {((v[w]^want)&-(v[w]^want)).bit_length()-1}, output {i}')
        return '256/256; input/output MSB-first'
    if kind not in ('mixcols','invmixcols'): raise ValueError('unsupported reference function')
    if len(c.inputs)!=32 or len(c.outputs)!=32: raise ValueError('MixColumns must be 32 -> 32')
    # Symbolic affine propagation proves all 2^32 cases, not merely samples.
    if any(g.op=='AND' for g in c.gates): raise ValueError('MixColumns proof requires a linear/affine circuit')
    forms,_,_,_ = c.affine()
    for i,w in enumerate(c.outputs):
        want = sum(((mix(1<<j,kind=='invmixcols')>>i)&1)<<(j+1) for j in range(32))
        if forms[w] != want: raise ValueError(f'exact matrix/constant mismatch at row {i}')
    return '32x32 matrix + zero offset exact; byte-major LSB-first; proves 2^32 inputs'


def check_claims(c):
    m=c.metrics()
    pat=r'-a(\d+)-ad(\d+)-g(\d+)-gd(\d+)-xx(\d+)-(\d+)$'
    hit=re.search(pat,c.name)
    if hit:
        actual=[m['AND'],m['AND-depth'],m['Gates'],m['Gate-depth'],m['XOR']+m['XNOR'],m['XNOR']]
        if actual!=list(map(int,hit.groups())): raise ValueError(f'name metric claim mismatch: {actual}')
    hit=re.search(r'-xor(\d+)-depth(\d+)$',c.name)
    if hit and [m['XOR'],m['Gate-depth']]!=list(map(int,hit.groups())): raise ValueError('name metric claim mismatch')
    return bool(hit or re.search(pat,c.name))


def equivalent(c, ref):
    if len(c.inputs)!=len(ref.inputs) or len(c.outputs)!=len(ref.outputs): raise ValueError('reference interface mismatch')
    n=len(c.inputs)
    if n<=12:
        count=1<<n
        ins=[sum(((x>>i)&1)<<x for x in range(count)) for i in range(n)]
        a,b=c.evaluate(ins,(1<<count)-1),ref.evaluate(ins,(1<<count)-1)
        if [a[w] for w in c.outputs]!=[b[w] for w in ref.outputs]: raise ValueError('exhaustive reference mismatch')
        return f'{count}/{count} reference equivalence'
    if any(g.op=='AND' for g in c.gates+ref.gates): raise ValueError('large nonlinear equivalence unsupported (fails closed)')
    a,b=c.affine()[0],ref.affine()[0]
    if [a[w] for w in c.outputs]!=[b[w] for w in ref.outputs]: raise ValueError('affine reference mismatch')
    return 'exact affine reference equivalence'


def parse_matrix(path):
    """Native matrix format, identical to Rust: n m, then m bitstrings [offset]."""
    lines=[s.strip() for s in pathlib.Path(path).read_text().splitlines() if s.strip() and not s.startswith('#')]
    if not lines: raise ValueError('missing matrix header')
    header=lines.pop(0).split()
    if len(header)!=2: raise ValueError('matrix header must be n m')
    n,m=map(int,header)
    if not 0<n<=100000 or not 0<=m<=100000 or len(lines)!=m: raise ValueError('invalid matrix dimensions')
    gates=[]; inputs=[f'x{i}' for i in range(n)]; outputs=[f'y{i}' for i in range(m)]; internal=[]
    for k,line in enumerate(lines):
        p=line.split()
        if len(p) not in (1,2) or len(p[0])!=n or set(p[0])-set('01') or (len(p)==2 and p[1] not in ('0','1')): raise ValueError('invalid matrix row')
        terms=[inputs[i] for i,v in enumerate(p[0]) if v=='1']; current='0'
        for wire in terms:
            out=f't{len(internal)}'; gates.append(Gate('XOR',out,(current,wire)));internal.append(out);current=out
        gates.append(Gate('XOR',outputs[k],(current,p[1] if len(p)==2 else '0')))
    return Circuit('linear-matrix',inputs,outputs,internal,gates)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('files',nargs='+'); p.add_argument('--kind',choices=['sbox','invsbox','mixcols','invmixcols'])
    group=p.add_mutually_exclusive_group(); group.add_argument('--reference'); group.add_argument('--matrix')
    p.add_argument('--json',action='store_true')
    args=p.parse_args(); results=[]; failed=False
    for path in args.files:
        try:
            c=parse(path); proof=equivalent(c,parse_matrix(args.matrix)) if args.matrix else equivalent(c,parse(args.reference)) if args.reference else verify(c,args.kind)
            claims=check_claims(c)
            r={'file':path,'status':'PASS','metrics':c.metrics(),'proof':proof,'name_metrics_checked':claims}
        except (ValueError,OSError) as e:
            r={'file':path,'status':'FAIL','error':str(e)}; failed=True
        results.append(r)
        if not args.json: print(json.dumps(r))
    if args.json: print(json.dumps(results,indent=2))
    return int(failed)
if __name__=='__main__': sys.exit(main())
