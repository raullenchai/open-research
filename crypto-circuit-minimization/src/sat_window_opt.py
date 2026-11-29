#!/usr/bin/env python3
"""Parallel exact NCFF window synthesis with Kissat 4.0.4 (Python 3.9+).

No dependencies beyond verifier.py and the standard library.  SAT/UNSAT refer
only to the selected window, gate budget, native basis and care constraints;
UNSAT is not a claim of global circuit optimality. Single-output ODC is exact;
multi-output windows deliberately use RDC only. All accepted circuits are
reparsed and exhaustively checked against an independent target table.

Examples:
  python3 -B sat_window_opt.py in.circ.txt reports/sat-window/out.circ.txt --target aes
  python3 -B sat_window_opt.py --self-test
  python3 -B sat_window_opt.py --smoke
"""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import argparse
import concurrent.futures as futures
import dataclasses
import itertools
import json
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile
import time
import unittest
import verifier as vf

ROOT = Path(__file__).resolve().parent
REPORTS = ROOT / 'reports/sat-window'
MASK = (1 << 256) - 1
INPUTS = [sum(((x >> (7-i)) & 1) << x for x in range(256)) for i in range(8)]
OPS = ('AND', 'XOR', 'XNOR')

# Official tables copied from the repository's independent target verifiers.
TABLES = {'aes': bytes(vf.SBOX)}
TABLES['sm4'] = bytes.fromhex('d690e9fecce13db716b614c228fb2c052b679a762abe04c3aa441326498606999c4250f491ef987a33540b43edcfac62e4b31ca9c908e89580df94fa758f3fa64707a7fcf37317ba83593c19e6854fa8686b81b27164da8bf8eb0f4b70569d351e240e5e6358d1a225227c3b01217887d40046579fd327524c3602e7a0c4c89eeabf8ad240c738b5a3f7f2cef96115a1e0ae5da49b341a55ad933230f58cb1e31df6e22e8266ca60c02923ab0d534e6fd5db3745defd8e2f03ff6a726d6c5b518d1baf92bbddbc7f11d95c411f105ad80ac13188a5cd7bbd2d74d012b8e5b4b08969974a0c96777e65b9f109c56ec68418f07dec3adc4d2079ee5f3ed7cb3948')
TABLES['camellia'] = bytes.fromhex('70822cecb327c0e5e4855735ea0cae4123ef6b934519a521ed0e4f4e1d6592bd86b8af8f7ceb1fce3e30dc5f5ec50b1aa6e139cad5475d3dd9015ad651566c4d8b0d9a66fbccb02d74122b20f0b18499df4ccbc2347e76056db7a931d11704d714583a61de1b111c320f9c165318f222fe44cfb2c3b57a912408e8a860fc6950aad0a07da1896297545b1e95e0ff64d210c40048a3f775db8a03e6da093fdd94875c8302cd4a90337367f6f39d7fbfe2529bd826c837c63b81966f4b13be632ee979a78c9f6ebc8e29f5f9b62ffdb4597898066ae74671bad425ab4288a28dfa7207b955f8eeac0a36492a683c38f1a44028d37bbbc943c115e3adf477c7809e')
TABLES['aria2'] = bytes.fromhex('e24e54fc94c24acc620d6a463c4d8bd15efa64cbb497be2bbc772e03d31959c11d06416b55f09969ea9c18ae63dfe7bb007366fb964c85e43a0945aa0fee10eb2d7ff429accfad918d78c895f92fcecd087a88385c832a2847dbb8c793a41253ff870e3136215848018e377432cae9b1b7ab0cd7c4564226079860d9b6b91140ec208cbda0c984044923f14f501f13dcd8c09e57e3c37b653b028f3ee82592e515ddfd17a9bfd49a7ec53967fe769d43a7e1d0f568f21b347005a38ad57986a830c6514b1ea627f635d26e2416825fdae675a2ef2cb21c9f5d6f800a72449b6c900b5b337d5a52f361a1f7b0d63f7c6ded14e0a53d22b3f889de711aafbab581')
TABLES['aria4'] = bytes.fromhex('3068991b87b921785039dbe17209623c3e7e5e8ef1a0cca32a1dfbb6d620c48d8165f589cb9d77c657435617d4401a4dc0636ce3b7c8646a53aa38980cf49bed7f2276afdd3a0b58678806c3350d018b8cc2e65f02247593661ee5e254d810ce7ae8082c129732abb4270a23dfefcad9b8fadc316bd1ad1949bd5196eee4a841daffcd558636be6152f8bb0e8248699ae0479e5c044b34157926a7de29ae92d784e9d2ba5df3c5b0bfa43b7144462bfceb6fd5f614fe7c705a7dfd2f188316a5911f059574a9c15b4a856d13074f4e45b20fc91ca6bcec73907bcf598fa1f92df2b10094379fd02e9c6e283f80f03dd3258ab5e742b3c7eaf74c113303a2ac60')


def evaluate(c, overrides=None):
    """All 256 assignments; overrides freeze boundary outputs, including peers."""
    v = dict(zip(c.inputs, INPUTS))
    v.update({'0': 0, '1': MASK})
    overrides = overrides or {}
    for g in c.gates:
        if g.out in overrides:
            v[g.out] = overrides[g.out]
        else:
            a, b = v[g.args[0]], v[g.args[-1]]
            v[g.out] = a & b if g.op == 'AND' else a ^ MASK if g.op == 'NOT' else a ^ b ^ (MASK if g.op == 'XNOR' else 0)
    return v


def verify(c, target):
    if len(c.inputs) != 8 or len(c.outputs) != 8:
        raise ValueError('expected an 8 -> 8 S-box')
    v = evaluate(c)
    for j, w in enumerate(c.outputs):
        want = sum(((y >> (7-j)) & 1) << x for x, y in enumerate(TABLES[target]))
        if v[w] != want:
            raise ValueError('target %s mismatch at output %s' % (target, w))
    return c.metrics()


def serialize(c):
    return '\n'.join(['%NCFF-0.1-2026 (NIST Circuit File Format)',
        'begin circuit sat-window-optimized', 'Inputs: ' + ' '.join(c.inputs),
        'Outputs: ' + ' '.join(c.outputs), 'Internal: ' + ' '.join(c.internal),
        'GateSyntax: GateName Output Inputs', 'begin SLP'] +
        [' '.join((g.op, g.out) + tuple(g.args)) for g in c.gates] +
        ['end SLP', 'end circuit', ''])


def atomic_write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', dir=str(path.parent), delete=False) as f:
        tmp = Path(f.name)
        f.write(data)
    try:
        os.replace(str(tmp), str(path))
    finally:
        tmp.unlink(missing_ok=True)


@dataclasses.dataclass
class Window:
    nodes: tuple
    inputs: tuple
    outputs: tuple
    patterns: tuple
    desired: tuple
    cares: tuple
    observability: tuple
    ands: int
    stages: tuple


class Extractor:
    def __init__(self, c):
        self.c = c
        self.values = evaluate(c)
        self.index = {g.out: i for i, g in enumerate(c.gates)}
        n = len(c.gates)
        self.parents = [set(self.index[a] for a in g.args if a in self.index) for g in c.gates]
        self.children = [set() for _ in c.gates]
        self.anc = [0] * n
        self.desc = [0] * n
        self.levels = dict.fromkeys(c.inputs + ['0', '1'], 0)
        for i, g in enumerate(c.gates):
            for p in self.parents[i]:
                self.children[p].add(i)
                self.anc[i] |= self.anc[p] | (1 << p)
            self.levels[g.out] = max(self.levels[a] for a in g.args) + (g.op == 'AND')
        for i in reversed(range(n)):
            for child in self.children[i]:
                self.desc[i] |= self.desc[child] | (1 << child)

    def closure(self, nodes):
        # All nodes on any path between members: a convex DAG subset.
        upstream = downstream = 0
        for i in nodes:
            upstream |= self.anc[i]
            downstream |= self.desc[i]
        bits = upstream & downstream
        return set(nodes) | {i for i in range(len(self.c.gates)) if (bits >> i) & 1}

    def window(self, nodes):
        nodes = set(nodes)
        if self.closure(nodes) != nodes:
            return None
        c = self.c
        ins = sorted({a for i in nodes for a in c.gates[i].args if self.index.get(a) not in nodes},
                     key=lambda w: (self.index.get(w, -1), w))
        outs = [c.gates[i].out for i in sorted(nodes)
                if self.children[i] - nodes or c.gates[i].out in c.outputs]
        if not 1 <= len(ins) <= 8 or not 1 <= len(outs) <= 4:
            return None
        obs = []
        frozen = {o: self.values[o] for o in outs}
        for o in outs:
            flipped = evaluate(c, dict(frozen, **{o: self.values[o] ^ MASK}))
            mask = 0
            for out in c.outputs:
                mask |= flipped[out] ^ self.values[out]
            obs.append(mask)
        rows = {}
        for x in range(256):
            p = sum(((self.values[w] >> x) & 1) << j for j, w in enumerate(ins))
            y = tuple((self.values[w] >> x) & 1 for w in outs)
            care = tuple(1 if len(outs) > 1 else (obs[j] >> x) & 1 for j in range(len(outs)))
            if p in rows:
                old_y, old_care = rows[p]
                if old_y != y:
                    raise AssertionError('convex window is not a function of its boundary')
                care = tuple(a | b for a, b in zip(care, old_care))
            rows[p] = y, care
        patterns = tuple(sorted(p for p, (_, care) in rows.items() if any(care)))
        return Window(tuple(sorted(nodes)), tuple(ins), tuple(outs), patterns,
                      tuple(rows[p][0] for p in patterns), tuple(rows[p][1] for p in patterns),
                      tuple(obs), sum(c.gates[i].op == 'AND' for i in nodes),
                      tuple(sorted({self.levels[c.gates[i].out] for i in nodes if c.gates[i].op == 'AND'})))

    def sample(self, rng, nonlinear=False, count=256):
        found = {}
        n = len(self.c.gates)
        for _ in range(count * 25):
            seed = rng.randrange(n)
            nodes = {seed}
            size = rng.choices(range(4, 10), weights=[5, 5, 4, 3, 2, 1])[0]
            while len(nodes) < size:
                fringe = set().union(*(self.parents[i] | self.children[i] for i in nodes)) - nodes
                choices = list(fringe)
                rng.shuffle(choices)
                if nonlinear:
                    choices.sort(key=lambda i: self.c.gates[i].op != 'AND')
                for i in choices:
                    expanded = self.closure(nodes | {i})
                    if len(expanded) <= size:
                        nodes = expanded
                        break
                else:
                    break
            key = tuple(sorted(nodes))
            if len(nodes) < 4 or key in found:
                continue
            if nonlinear and sum(self.c.gates[i].op == 'AND' for i in nodes) < 2:
                continue
            w = self.window(nodes)
            if w:
                found[key] = w
                if len(found) >= count:
                    break
        result = list(found.values())
        rng.shuffle(result)
        result.sort(key=lambda w: (nonlinear and len(w.stages) < 2,
                                  not 4 <= len(w.inputs) <= 7, len(w.nodes), len(w.patterns)))
        return result


class CNF:
    def __init__(self):
        self.n = 0
        self.clauses = []

    def var(self):
        self.n += 1
        return self.n

    def add(self, *lits):
        # bool represents a constant, signed int a SAT literal.
        if any(v is True for v in lits):
            return
        self.clauses.append(tuple(v for v in lits if v is not False))

    def at_most(self, xs, bound):
        """Sequential unary counter, O(n*bound), no combinatorial subsets."""
        if bound < 0:
            self.add()
        elif bound == 0:
            for x in xs:
                self.add(-x)
        elif bound < len(xs):
            prev = []
            for i, x in enumerate(xs):
                row = [self.var() for _ in range(min(i+1, bound))]
                self.add(-x, row[0])
                for j, v in enumerate(prev):
                    self.add(-v, row[j])
                    if j+1 < bound:
                        self.add(-x, -v, row[j+1])
                if len(prev) == bound:
                    self.add(-x, -prev[-1])
                prev = row

    def one(self, xs):
        self.add(*xs)
        self.at_most(xs, 1)

    def write(self, path):
        with open(path, 'w') as f:
            f.write('p cnf %d %d\n' % (self.n, len(self.clauses)))
            for clause in self.clauses:
                f.write(' '.join(map(str, clause)) + ' 0\n')


def neg(v):
    return not v if isinstance(v, bool) else -v


def encode(w, k, and_bound=None):
    cnf = CNF()
    n, p = len(w.inputs), len(w.patterns)
    types = [[cnf.var() for _ in OPS] for _ in range(k)]
    pairs = [{(a, b): cnf.var() for b in range(n+g) for a in range(b)} for g in range(k)]
    vals = [[cnf.var() for _ in range(p)] for _ in range(k)]
    outputs = [[cnf.var() for _ in range(n+k)] for _ in w.outputs]
    def value(wire, r):
        return bool((w.patterns[r] >> wire) & 1) if wire < n else vals[wire-n][r]
    for g in range(k):
        cnf.one(types[g])
        cnf.one(list(pairs[g].values()))
        for (a, b), selector in pairs[g].items():
            for r in range(p):
                av, bv, z = value(a, r), value(b, r), vals[g][r]
                for ti, op in enumerate(OPS):
                    for x, y in itertools.product((0, 1), repeat=2):
                        result = x & y if op == 'AND' else x ^ y ^ (op == 'XNOR')
                        cnf.add(-selector, -types[g][ti], neg(av) if x else av,
                                neg(bv) if y else bv, z if result else -z)
        # Adjacent independent gates can be swapped into max-input order.
        if g:
            for (_, b), s in pairs[g-1].items():
                for (_, d), t in pairs[g].items():
                    if d != n+g-1 and b > d:
                        cnf.add(-s, -t)
    for o, choices in enumerate(outputs):
        cnf.one(choices)
        for wire, selector in enumerate(choices):
            for r in range(p):
                if w.cares[r][o]:
                    v = value(wire, r)
                    cnf.add(-selector, v if w.desired[r][o] else neg(v))
    for g in range(k):
        uses = [s for h in range(g+1, k) for pair, s in pairs[h].items() if n+g in pair]
        cnf.add(*(uses + [choices[n+g] for choices in outputs]))
    if and_bound is not None:
        cnf.at_most([t[0] for t in types], and_bound)
    return cnf, types, pairs, outputs


def solve_window(w, k, bound, kissat, timeout, deadline):
    start = time.monotonic()
    cnf, types, pairs, outputs = encode(w, k, bound)
    remaining = min(timeout, deadline - time.monotonic())
    info = dict(status='timeout', seconds=0, variables=cnf.n, clauses=len(cnf.clauses))
    if remaining <= 0:
        info.update(status='deadline', seconds=time.monotonic()-start)
        return info
    with tempfile.TemporaryDirectory(prefix='sat-window-') as tmp:
        path = Path(tmp) / 'window.cnf'
        cnf.write(path)
        try:
            run = subprocess.run([kissat, '--time=%d' % max(1, math.ceil(remaining)), str(path)],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=remaining)
        except subprocess.TimeoutExpired:
            info['seconds'] = time.monotonic() - start
            return info
    info['seconds'] = time.monotonic() - start
    if run.returncode == 20:
        info['status'] = 'unsat'
    elif run.returncode == 10:
        positive = {int(v) for line in run.stdout.splitlines() if line.startswith('v ')
                    for v in line.split()[1:] if int(v) > 0}
        def selected(choices):
            matches = [key for key, variable in choices if variable in positive]
            if len(matches) != 1:
                raise ValueError('invalid/incomplete Kissat model')
            return matches[0]
        gates = [(selected(list(zip(OPS, types[g]))), selected(list(pairs[g].items()))) for g in range(k)]
        out = [selected(list(enumerate(choices))) for choices in outputs]
        # Zero trust: independently check the decoded window model on care rows.
        if bound is not None and sum(op == 'AND' for op, _ in gates) > bound:
            raise ValueError('model violates AND budget')
        for r, pattern in enumerate(w.patterns):
            values = [(pattern >> j) & 1 for j in range(len(w.inputs))]
            for op, (a, b) in gates:
                values.append(values[a] & values[b] if op == 'AND' else values[a] ^ values[b] ^ (op == 'XNOR'))
            if any(w.cares[r][j] and values[wire] != w.desired[r][j] for j, wire in enumerate(out)):
                raise ValueError('model violates care table')
        info.update(status='sat', gates=gates, outputs=out)
    elif run.returncode == 0:
        info['status'] = 'timeout'
    else:
        info.update(status='error', error='Kissat exit %d: %s' % (run.returncode, run.stderr[-1000:]))
    return info


def splice(c, w, result):
    occupied = set(c.inputs + c.outputs + c.internal)
    prefix = 'satw_'
    while any(name.startswith(prefix) for name in occupied):
        prefix += 'w_'
    wires = list(w.inputs) + [prefix+str(i) for i in range(len(result['gates']))]
    aliases = dict(zip(w.outputs, (wires[i] for i in result['outputs'])))
    gates = [vf.Gate(op, wires[len(w.inputs)+i], tuple(wires[a] for a in pair))
             for i, (op, pair) in enumerate(result['gates'])]
    gates += [vf.Gate(g.op, g.out, tuple(aliases.get(a, a) for a in g.args))
              for i, g in enumerate(c.gates) if i not in w.nodes]
    # Retain the primary output interface without charging unnecessary buffers:
    # rename unique internal sources; direct-input/shared-output aliases need XOR 0.
    output_sources = [aliases.get(o, o) for o in c.outputs]
    rename = {}
    for o, source in zip(c.outputs, output_sources):
        if source != o and source not in c.inputs + ['0', '1'] and source not in c.outputs and output_sources.count(source) == 1:
            rename[source] = o
    gates = [vf.Gate(g.op, rename.get(g.out, g.out), tuple(rename.get(a, a) for a in g.args)) for g in gates]
    for o, source in zip(c.outputs, output_sources):
        source = rename.get(source, source)
        if o != source:
            gates.append(vf.Gate('XOR', o, (source, '0')))
    # Topological sorting is mandatory: convex windows can span original indices.
    ordered, known = [], set(c.inputs + ['0', '1'])
    while gates:
        ready = [g for g in gates if all(a in known for a in g.args)]
        if not ready:
            raise ValueError('replacement introduced a cycle or undefined wire')
        for g in ready:
            if g.out in known:
                raise ValueError('duplicate driver')
            known.add(g.out)
            ordered.append(g)
        ready_names = {g.out for g in ready}
        gates = [g for g in gates if g.out not in ready_names]
    candidate = vf.Circuit('sat-window-optimized', list(c.inputs), list(c.outputs),
                           [g.out for g in ordered if g.out not in c.outputs], ordered)
    return vf.parse_text(serialize(candidate))


def optimize(args):
    kissat = str(Path(args.kissat).expanduser().resolve())
    version = subprocess.check_output([kissat, '--version'], text=True).strip()
    if version != '4.0.4':
        raise ValueError('requires Kissat 4.0.4; found ' + version)
    c = vf.parse(args.input)
    initial = verify(c, args.target)
    if any(g.op not in OPS for g in c.gates):
        raise ValueError('input must use only AND, XOR, XNOR')
    atomic_write(args.output, serialize(c))
    start = time.monotonic()
    deadline = start + args.seconds
    rng = random.Random(args.seed)
    stats = dict(input=str(args.input), output=str(args.output), target=args.target,
                 objective=args.objective, kissat=version, threads=args.threads,
                 requested_seconds=args.seconds, initial=initial, attempted=0, sat=0,
                 unsat=0, timeout=0, deadline=0, error=0, stale=0, rejected=0,
                 accepted=[], windows=[], seed=args.seed)
    epoch, pending, queue, seen = 0, {}, [], set()
    extractor = Extractor(c)
    with futures.ProcessPoolExecutor(max_workers=args.threads) as pool:
        while time.monotonic() < deadline or pending:
            while time.monotonic() < deadline and len(pending) < args.threads:
                if not queue:
                    queue = [w for w in extractor.sample(rng, args.objective == 'ands' or args.sampling == 'nonlinear') if w.nodes not in seen]
                    if not queue:
                        break
                w = queue.pop(0)
                seen.add(w.nodes)
                k = len(w.nodes) - 1 if args.objective == 'gates' else len(w.nodes) + args.and_extra_gates
                bound = w.ands-1 if args.objective == 'ands' else w.ands if args.preserve_ands else None
                future = pool.submit(solve_window, w, k, bound, kissat, args.window_timeout, deadline)
                pending[future] = (epoch, w, k)
                stats['attempted'] += 1
            if not pending:
                break
            done, _ = futures.wait(pending, timeout=0.1, return_when=futures.FIRST_COMPLETED)
            for future in done:
                generation, w, k = pending.pop(future)
                result = future.result()
                stats[result['status']] += 1
                record = dict(epoch=generation, nodes=w.nodes, inputs=len(w.inputs), outputs=len(w.outputs),
                              patterns=len(w.patterns), ands=w.ands, stages=w.stages, k=k,
                              **{key: value for key, value in result.items() if key not in ('gates', 'outputs')})
                stats['windows'].append(record)
                if generation != epoch:
                    stats['stale'] += 1
                    continue
                if result['status'] == 'error':
                    raise RuntimeError(result['error'])
                if result['status'] != 'sat':
                    continue
                candidate = splice(c, w, result)
                vf.equivalent(candidate, c)
                metrics = verify(candidate, args.target)
                before = c.metrics()
                key = 'Gates' if args.objective == 'gates' else 'AND'
                if (metrics[key] >= before[key] or
                    args.preserve_ands and metrics['AND'] > before['AND'] or
                    args.preserve_ad and metrics['AND-depth'] > before['AND-depth']):
                    stats['rejected'] += 1
                    continue
                atomic_write(args.output, serialize(candidate))
                c = candidate
                event = dict(seconds=time.monotonic()-start, before=before, after=metrics,
                             verification='256/256 target + reference equivalence; parser/DAG PASS')
                stats['accepted'].append(event)
                print(json.dumps(dict(accepted=event)), flush=True)
                epoch += 1
                extractor, queue, seen = Extractor(c), [], set()
    stats.update(final=verify(vf.parse(args.output), args.target), elapsed_seconds=time.monotonic()-start,
                 verification='256/256 PASS', epochs=epoch+1)
    summary = args.summary or str(args.output) + '.summary.json'
    atomic_write(summary, json.dumps(stats, indent=2) + '\n')
    print(json.dumps({k: v for k, v in stats.items() if k != 'windows'}), flush=True)
    return stats


def self_test(kissat):
    class Tests(unittest.TestCase):
        def synthetic(self):
            ins = ['x%d' % i for i in range(8)]
            gates = [vf.Gate(op, out, args) for op, out, args in [
                ('AND', 'a', ('x0', 'x1')), ('XOR', 'b', ('a', 'x2')),
                ('XNOR', 'c', ('b', 'x3')), ('XOR', 'd', ('c', 'x4')),
                ('XOR', 'e', ('d', 'x4')), ('XNOR', 'f', ('e', 'x3'))]]
            return vf.Circuit('synthetic', ins, ['f'], ['a', 'b', 'c', 'd', 'e'], gates)

        def test_redundant_six_gate_window(self):
            c = self.synthetic()
            w = Extractor(c).window(range(6))
            start = time.monotonic()
            result = solve_window(w, 5, 1, kissat, 0.95, start+0.95)
            elapsed = time.monotonic()-start
            self.assertEqual(result['status'], 'sat')
            candidate = splice(c, w, result)
            self.assertLessEqual(len(candidate.gates), 5)
            self.assertIn('256/256', vf.equivalent(candidate, c))
            self.assertLess(elapsed, 1.0)
            atomic_write(REPORTS / 'synthetic-original.circ.txt', serialize(c))
            atomic_write(REPORTS / 'synthetic-replacement.circ.txt', serialize(candidate))
            self_test.synthetic = dict(seconds=elapsed, original_gates=6,
                                       replacement_gates=len(candidate.gates), verification='256/256 PASS')

        def test_counter_exhaustive(self):
            # Exhaustively test every assignment and bound, including 0 and n.
            for n in range(1, 5):
                for bound in range(n+1):
                    for pattern in range(1 << n):
                        cnf = CNF()
                        xs = [cnf.var() for _ in range(n)]
                        cnf.at_most(xs, bound)
                        for i, x in enumerate(xs):
                            cnf.add(x if (pattern >> i) & 1 else -x)
                        with tempfile.TemporaryDirectory() as tmp:
                            path = Path(tmp) / 'counter.cnf'
                            cnf.write(path)
                            run = subprocess.run([kissat, '-q', str(path)], stdout=subprocess.DEVNULL, timeout=2)
                        self.assertEqual(run.returncode, 10 if bin(pattern).count('1') <= bound else 20)

        def test_native_truth_tables_and_unsat(self):
            for op in OPS:
                desired = tuple(((p & 1) & ((p >> 1) & 1),) if op == 'AND' else
                                (((p & 1) ^ ((p >> 1) & 1) ^ (op == 'XNOR')),) for p in range(4))
                w = Window((0,), ('x0', 'x1'), ('o',), tuple(range(4)), desired,
                           ((1,),)*4, (MASK,), int(op == 'AND'), ())
                result = solve_window(w, 1, None, kissat, 2, time.monotonic()+2)
                self.assertEqual(result['status'], 'sat')
                self.assertEqual(result['gates'][0][0], op)
                if op == 'AND':
                    result = solve_window(w, 1, 0, kissat, 2, time.monotonic()+2)
                    self.assertEqual(result['status'], 'unsat')

        def test_convexity_and_joint_odc(self):
            c = self.synthetic()
            extractor = Extractor(c)
            self.assertIsNone(extractor.window({0, 2}))
            self.assertEqual(extractor.closure({0, 2}), {0, 1, 2})
            # OR-like reconvergence: both outputs can be individually unobservable
            # yet their simultaneous change matters. Multi-output care stays exact.
            c = vf.Circuit('joint', c.inputs, ['z'], ['a', 'b', 'q'], [
                vf.Gate('XOR', 'a', ('x0', '0')), vf.Gate('XOR', 'b', ('a', '0')),
                vf.Gate('AND', 'q', ('a', 'b')), vf.Gate('XOR', 'z', ('q', '0'))])
            w = Extractor(c).window({0, 1})
            self.assertEqual(len(w.outputs), 2)
            self.assertTrue(all(all(row) for row in w.cares))
            self.assertNotEqual(w.observability[0], MASK)

        def test_single_output_odc(self):
            c = vf.Circuit('odc', ['x%d' % i for i in range(8)], ['z'], ['a'], [
                vf.Gate('XOR', 'a', ('x0', '0')), vf.Gate('AND', 'z', ('a', 'x1'))])
            w = Extractor(c).window({0})
            self.assertEqual(w.observability, (INPUTS[1],))
            # Dedup must OR care over every x sharing p, not pick an arbitrary x.
            self.assertEqual(w.cares, ((1,), (1,)))

        def test_output_alias_and_cycles(self):
            c = self.synthetic()
            w = Extractor(c).window(range(6))
            with self.assertRaises(ValueError):
                splice(c, w, dict(gates=[('XOR', (len(w.inputs), 0))], outputs=[len(w.inputs)]))

    REPORTS.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Tests))
    summary = dict(passed=result.wasSuccessful(), tests=result.testsRun,
                   seconds=time.monotonic()-start, synthetic=getattr(self_test, 'synthetic', None))
    atomic_write(REPORTS / 'unit_tests.json', json.dumps(summary, indent=2)+'\n')
    if not result.wasSuccessful():
        raise RuntimeError('unit tests failed')
    return summary


def smoke(args):
    unit = self_test(str(Path(args.kissat).expanduser().resolve()))
    cases = [
        ('sm4', 'gates', 60, 'reports/track-a/mzr2-sub110/a32-ad7-g103__pol4_c8_k7.circ.txt'),
        ('camellia', 'gates', 60, 'reports/track-a/mzr2-deep-polish/camellia-a32-ad7-deep.circ.txt'),
        ('aes', 'gates', 20, 'nist-circuits/data/slp/aes/aes-sbox/aes-sbox-a32-ad7-g103-gd32-xx71-10.circ.txt'),
        ('aes', 'ands', 20, 'nist-circuits/data/slp/aes/aes-sbox/aes-sbox-a28-ad5-g124-gd27-xx96-26.circ.txt')]
    summary = dict(unit_tests=unit, runs=[])
    for target, objective, seconds, source in cases:
        case = argparse.Namespace(**vars(args))
        case.target, case.objective, case.seconds, case.threads = target, objective, seconds, 8
        case.input = str(ROOT / source)
        case.output = str(REPORTS / ('%s-%s.circ.txt' % (target, objective)))
        case.summary = str(REPORTS / ('%s-%s.summary.json' % (target, objective)))
        stats = optimize(case)
        summary['runs'].append({k: v for k, v in stats.items() if k != 'windows'})
        atomic_write(REPORTS / 'smoke_summary.json', json.dumps(summary, indent=2)+'\n')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input', nargs='?')
    parser.add_argument('output', nargs='?')
    default_kissat = ROOT / 'tools/kissat/build/kissat'
    if not default_kissat.exists():
        default_kissat = Path.home() / 'tools/kissat/build/kissat'
    parser.add_argument('--kissat', default=str(default_kissat))
    parser.add_argument('--objective', choices=['gates', 'ands'], default='gates')
    parser.add_argument('--preserve-ands', action='store_true')
    parser.add_argument('--preserve-ad', action='store_true', help='reject candidates increasing full-circuit AND-depth')
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--threads', type=int, default=os.cpu_count() or 1)
    parser.add_argument('--window-timeout', type=float, default=3)
    parser.add_argument('--target', choices=sorted(TABLES), default='aes')
    parser.add_argument('--sampling', choices=['mixed', 'nonlinear'], default='mixed')
    parser.add_argument('--and-extra-gates', type=int, choices=[0, 1], default=0)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--summary')
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--smoke', action='store_true')
    args = parser.parse_args()
    if args.threads < 1 or args.seconds <= 0 or args.window_timeout <= 0:
        parser.error('threads, seconds and window-timeout must be positive')
    if args.smoke:
        smoke(args)
    elif args.self_test:
        self_test(str(Path(args.kissat).expanduser().resolve()))
    else:
        if not args.input or not args.output:
            parser.error('input and output paths required')
        if Path(args.input).resolve() == Path(args.output).resolve():
            parser.error('input and output must be different files')
        optimize(args)


if __name__ == '__main__':
    main()
