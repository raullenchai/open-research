#!/usr/bin/env python3
"""Exact affine XOR-window synthesis with Kissat 4.0.4, Python 3.9+.

UNSAT applies only to the selected pool and exact gate budget, never global
optimality. Primary-output aliases may require format-mandated buffers; those
are counted before acceptance. All accepted moves receive an independent full
symbolic proof. --verify-sbox additionally checks a published 256-entry table.

Examples:
  python3 -B sat_linear_opt.py input.slp output.ncff --threads 8 --seconds 60
  python3 -B sat_linear_opt.py sbox.ncff out.ncff --mode mixed --verify-sbox aes
  python3 -B sat_linear_opt.py input.ncff out.ncff --objective depth --systematic
  python3 -B sat_linear_opt.py --self-test

The systematic pass uses one/two/three nearby roots; random sampling grows
connected convex cuts in both directions. Output summaries include every solve.
Affine gate polarities are free variables independent of the compressed linear
coordinates; after topology synthesis they determine XOR versus XNOR exactly.
"""
from __future__ import annotations
import argparse
import concurrent.futures as futures
import dataclasses
import itertools
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import time
import unittest
sys.dont_write_bytecode = True
import verifier as vf
import sat_window_opt as sw

ROOT = Path(__file__).resolve().parent
LINEAR = {'XOR', 'XNOR', 'NOT'}


def forms(c, atoms):
    """Independent symbolic propagation with stable AND identities, constant bit 0."""
    v = {w: 1 << (i+1) for i, w in enumerate(c.inputs)}
    v.update({'0': 0, '1': 1})
    operands = {}
    for g in c.gates:
        if g.op == 'AND':
            operands[g.out] = tuple(v[a] for a in g.args)
            v[g.out] = 1 << atoms[g.out]
        else:
            v[g.out] = v[g.args[0]] ^ (v[g.args[1]] if len(g.args) == 2 else 0) ^ int(g.op in ('NOT', 'XNOR'))
    return v, operands


def prove(c, reference, target=None):
    if c.inputs != reference.inputs or c.outputs != reference.outputs:
        raise ValueError('interface changed')
    atoms = {g.out: len(c.inputs)+i+1 for i, g in enumerate(g for g in reference.gates if g.op == 'AND')}
    if {g.out for g in c.gates if g.op == 'AND'} != set(atoms):
        raise ValueError('AND identities changed')
    a, aa = forms(c, atoms)
    b, bb = forms(reference, atoms)
    if aa != bb or any(a[o] != b[o] for o in c.outputs):
        raise ValueError('exact affine/AND-operand proof failed')
    if len(c.inputs) <= 12 or not atoms:
        vf.equivalent(c, reference)
    if target:
        sw.verify(c, target)
    return 'exact GF(2) + constants + AND operands PASS' + ('; 256/256 '+target+' PASS' if target else '')


def compress(vectors, targets):
    pivots = {}
    def reduce(v):
        coord = 0
        while v:
            p = v.bit_length()-1
            if p not in pivots:
                break
            row, label = pivots[p]
            v ^= row
            coord ^= label
        return v, coord
    for vector in vectors:
        rest, coord = reduce(vector)
        if rest:
            pivots[rest.bit_length()-1] = rest, coord ^ (1 << len(pivots))
    result = []
    for vector in vectors + targets:
        rest, coord = reduce(vector)
        assert not rest, 'target outside input span'
        result.append(coord)
    return len(pivots), result[:len(vectors)], result[len(vectors):]


@dataclasses.dataclass
class Window:
    nodes: tuple
    inputs: tuple
    outputs: tuple
    coords: list
    targets: list
    constants: list
    target_constants: list
    depths: list
    limits: list
    rank: int
    affine: bool


class Extractor:
    closure = sw.Extractor.closure

    def __init__(self, c, args):
        self.c, self.args = c, args
        self.index = {g.out: i for i, g in enumerate(c.gates)}
        self.parents = [{self.index[a] for a in g.args if a in self.index} for g in c.gates]
        self.children = [set() for _ in c.gates]
        self.anc, self.desc = [0]*len(c.gates), [0]*len(c.gates)
        self.depth = dict.fromkeys(c.inputs+['0', '1'], 0)
        for i, g in enumerate(c.gates):
            self.depth[g.out] = 1+max(self.depth[a] for a in g.args)
            for p in self.parents[i]:
                self.children[p].add(i)
                self.anc[i] |= self.anc[p] | (1 << p)
        for i in reversed(range(len(c.gates))):
            for j in self.children[i]:
                self.desc[i] |= self.desc[j] | (1 << j)
        self.linear = {i for i, g in enumerate(c.gates) if g.op in LINEAR}
        self.values = c.affine()[0]
        self.affine = any(g.op in ('NOT', 'XNOR') or '1' in g.args for g in c.gates)
        self.bound = args.max_depth
        if args.preserve_depth or args.objective == 'depth':
            bound = c.metrics()['Gate-depth'] - int(args.objective == 'depth')
            self.bound = bound if self.bound is None else min(bound, self.bound)

    def window(self, nodes):
        nodes = set(nodes)
        if not nodes or not nodes <= self.linear or self.closure(nodes) != nodes:
            return None
        # Connected in the induced undirected dependency graph.
        reached = {min(nodes)}
        while True:
            more = reached | (set().union(*(self.parents[i] | self.children[i] for i in reached)) & nodes)
            if more == reached:
                break
            reached = more
        if reached != nodes:
            return None
        c = self.c
        ins = sorted({a for i in nodes for a in c.gates[i].args if self.index.get(a) not in nodes})
        outs = [c.gates[i].out for i in sorted(nodes) if self.children[i]-nodes or c.gates[i].out in c.outputs]
        if not outs:
            return None
        forbidden = sum(1 << i for i in nodes)
        for i in nodes:
            forbidden |= self.desc[i]
        if self.bound is not None and any(self.depth[g.out] > self.bound
                for i, g in enumerate(c.gates) if not (forbidden >> i) & 1):
            # An unchanged path already violates the global bound. No output
            # assignment for this window can repair it.
            return None
        pool = [w for w in c.inputs + [g.out for g in c.gates] if w not in ins and
                not (w in self.index and (forbidden >> self.index[w]) & 1)]
        if self.bound is not None:
            pool = [w for w in pool if self.depth[w] < self.bound]
        def score(w):
            v = self.values[w] >> 1
            return min((bin(v ^ (self.values[o] >> 1)).count('1'),
                        -bin(v & (self.values[o] >> 1)).count('1')) for o in outs)
        pool.sort(key=lambda w: (score(w), self.depth[w], w))
        ins += pool[:self.args.max_side]
        # Zero permits NOT, constants, and buffers with the same binary grammar.
        if '0' not in ins:
            ins.append('0')
        rank, coords, targets = compress([self.values[w] >> 1 for w in ins], [self.values[o] >> 1 for o in outs])
        limits = [None]*len(outs)
        if self.bound is not None:
            # Remaining graph only: paths through removed nodes are not tails.
            # Also constrain dangling gates to preserve verifier.metrics semantics.
            tail = dict.fromkeys(c.inputs+['0', '1']+[g.out for g in c.gates], 0)
            for i in reversed(range(len(c.gates))):
                if i not in nodes:
                    g = c.gates[i]
                    for a in g.args:
                        tail[a] = max(tail[a], tail[g.out]+1)
            limits = [self.bound-tail[o] for o in outs]
        return Window(tuple(sorted(nodes)), tuple(ins), tuple(outs), coords, targets,
                      [self.values[w] & 1 for w in ins], [self.values[o] & 1 for o in outs],
                      [self.depth[w] for w in ins], limits, rank, self.affine)

    def samples(self, rng):
        """Lazy systematic one/two/three-root cones, then random convex BFS cuts."""
        lo, hi = self.args.min_k, self.args.max_k
        if self.args.systematic:
            roots = sorted(self.linear)
            for size in (1, 2, 3):
                # Nearby roots keep the combinatorial pass bounded on large DAGs.
                for pos, root in enumerate(roots):
                    neighbors = roots[pos+1:pos+9]
                    for others in itertools.combinations(neighbors, size-1):
                        nodes = {root, *others}
                        frontier = list(nodes)
                        while frontier:
                            i = frontier.pop()
                            for p in sorted(self.parents[i] & self.linear):
                                expanded = self.closure(nodes | {p})
                                if p not in nodes and expanded <= self.linear and len(expanded) <= hi:
                                    frontier.append(p)
                                    nodes = expanded
                        if lo <= len(nodes) <= hi:
                            yield nodes
        roots = sorted(self.linear)
        if not roots:
            return
        for _ in range(max(1000, len(roots)*100)):
            nodes = {rng.choice(roots)}
            size = rng.randint(lo, hi)
            while len(nodes) < size:
                fringe = list((set().union(*(self.parents[i] | self.children[i] for i in nodes)) & self.linear)-nodes)
                rng.shuffle(fringe)
                for i in fringe:
                    expanded = self.closure(nodes | {i})
                    if expanded <= self.linear and len(expanded) <= size:
                        nodes = expanded
                        break
                else:
                    break
            if lo <= len(nodes) <= hi:
                yield nodes


def encode(w, r):
    cnf = sw.CNF()
    m, d = len(w.inputs), w.rank
    left, right, values, polarity, depths = [], [], [], [], []
    bounded = any(x is not None for x in w.limits)
    max_l = max([0]+[x for x in w.limits if x is not None])
    for t in range(r):
        ls, rs = [cnf.var() for _ in range(m+t)], [cnf.var() for _ in range(m+t)]
        left.append(ls); right.append(rs)
        cnf.one(ls); cnf.one(rs)
        # Linear-size ordering: selected right index must exceed selected left.
        prefix = [cnf.var() for _ in ls]
        for i in range(len(ls)):
            cnf.add(-ls[i], prefix[i])
            if i:
                cnf.add(-prefix[i-1], prefix[i])
                cnf.add(-rs[i], prefix[i-1])
            else:
                cnf.add(-rs[i])
        # Prefix must be exact (not just implied), otherwise ordering is unsound.
        for i in range(len(ls)):
            cnf.add(-prefix[i], ls[i], prefix[i-1] if i else False)
        row = [cnf.var() for _ in range(d)]
        values.append(row)
        polarity.append(cnf.var() if w.affine else False)
        for bit in range(d):
            a, b = cnf.var(), cnf.var()
            for selectors, mux in ((ls, a), (rs, b)):
                for i, sel in enumerate(selectors):
                    v = bool((w.coords[i] >> bit) & 1) if i < m else values[i-m][bit]
                    cnf.add(-sel, -mux, v)
                    cnf.add(-sel, mux, sw.neg(v))
            z = row[bit]
            cnf.add(a, b, -z); cnf.add(-a, -b, -z)
            cnf.add(a, -b, z); cnf.add(-a, b, z)
        dep = [False]+[cnf.var() for _ in range(max_l)]
        depths.append(dep)
        if bounded:
            for level in range(1, max_l+1):
                if level < max_l:
                    cnf.add(-dep[level], dep[level+1])
                for selectors in (ls, rs):
                    for i, sel in enumerate(selectors):
                        if i < m:
                            if w.depths[i] >= level:
                                cnf.add(-sel, -dep[level])
                        else:
                            cnf.add(-sel, -dep[level], depths[i-m][level-1])
    outputs = []
    for o, target in enumerate(w.targets):
        choices = {}
        limit = w.limits[o]
        for i in range(m+r):
            if i < m and (w.coords[i] != target or w.constants[i] != w.target_constants[o] or
                          limit is not None and w.depths[i] > limit):
                continue
            s = cnf.var(); choices[i] = s
            if i >= m:
                t = i-m
                for bit, v in enumerate(values[t]):
                    cnf.add(-s, v if (target >> bit) & 1 else -v)
                cnf.add(-s, polarity[t] if w.target_constants[o] else sw.neg(polarity[t]))
                if limit is not None:
                    cnf.add(-s, depths[t][limit] if limit >= 0 else False)
        cnf.one(list(choices.values()))
        outputs.append(choices)
    for t in range(r):
        cnf.add(*([selectors[m+t] for h in range(t+1, r) for selectors in (left[h], right[h])] +
                  [choices[m+t] for choices in outputs if m+t in choices]))
    return cnf, left, right, polarity, outputs


def solve_window(w, r, kissat, timeout, deadline):
    start = time.monotonic()
    cnf, left, right, pol, outputs = encode(w, r)
    info = dict(status='timeout', variables=cnf.n, clauses=len(cnf.clauses), rank=w.rank)
    with tempfile.TemporaryDirectory(prefix='sat-linear-') as tmp:
        path = Path(tmp)/'window.cnf'
        cnf.write(path)
        remaining = min(timeout, deadline-time.monotonic())
        if remaining <= 0:
            return dict(info, seconds=time.monotonic()-start)
        try:
            run = subprocess.run([kissat, str(path)], capture_output=True, text=True, timeout=remaining)
        except subprocess.TimeoutExpired:
            return dict(info, seconds=time.monotonic()-start)
    info['seconds'] = time.monotonic()-start
    if run.returncode == 20:
        return dict(info, status='unsat')
    if run.returncode != 10:
        raise RuntimeError('Kissat failed: '+run.stderr[-1000:])
    true = {int(x) for line in run.stdout.splitlines() if line.startswith('v ') for x in line.split()[1:] if int(x)>0}
    # Validate the entire model, not only selected signals.
    if any(not any((x in true) if x>0 else (-x not in true) for x in clause) for clause in cnf.clauses):
        raise ValueError('invalid SAT model')
    def selected(choices):
        hits = [i for i, s in choices if s in true]
        if len(hits) != 1:
            raise ValueError('incomplete selectors')
        return hits[0]
    coords, constants, depth = list(w.coords), list(w.constants), list(w.depths)
    gates = []
    for t in range(r):
        a, b = selected(enumerate(left[t])), selected(enumerate(right[t]))
        constant = int(pol[t] in true) if w.affine else 0
        flip = constants[a] ^ constants[b] ^ constant
        gates.append(('XNOR' if flip else 'XOR', (a, b)))
        coords.append(coords[a] ^ coords[b]); constants.append(constant)
        depth.append(1+max(depth[a], depth[b]))
    out = [selected(choices.items()) for choices in outputs]
    for o, i in enumerate(out):
        if (coords[i], constants[i]) != (w.targets[o], w.target_constants[o]):
            raise ValueError('decoded affine mismatch')
        if w.limits[o] is not None and depth[i] > w.limits[o]:
            raise ValueError('decoded depth mismatch')
    return dict(info, status='sat', gates=gates, outputs=out)


def splice(c, w, result):
    frozen = {g.out for g in c.gates if g.op == 'AND'}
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
        if source != o and source not in c.inputs + ['0', '1'] and source not in c.outputs and source not in frozen and output_sources.count(source) == 1:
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
    return vf.parse_text(sw.serialize(candidate))


def optimize(args, quiet=False):
    kissat = str(Path(args.kissat).resolve())
    version = subprocess.check_output([kissat, '--version'], text=True).strip()
    if version != '4.0.4':
        raise ValueError('requires Kissat 4.0.4, got '+version)
    original = vf.parse(args.input)
    if args.mode == 'linear' and any(g.op == 'AND' for g in original.gates):
        raise ValueError('linear mode forbids AND gates')
    proof = prove(original, original, args.verify_sbox)
    c = original
    sw.atomic_write(args.output, sw.serialize(c))
    start = time.monotonic(); deadline = start+args.seconds
    stats = dict(input=str(args.input), output=str(args.output), kissat=version, mode=args.mode,
                 objective=args.objective, threads=args.threads, initial=c.metrics(), attempted=0,
                 sat=0, unsat=0, timeout=0, error=0, stale=0, rejected=0, accepted=[], windows=[])
    rng = random.Random(args.seed)
    epoch, pending, seen = 0, {}, set()
    ex = Extractor(c, args); samples = ex.samples(rng)
    exhausted = False
    with futures.ProcessPoolExecutor(max_workers=args.threads) as pool:
        while time.monotonic() < deadline or pending:
            while not exhausted and time.monotonic() < deadline and len(pending) < args.threads:
                nodes = next(samples, None)
                if nodes is None:
                    exhausted = True
                    break
                key = tuple(sorted(nodes))
                if key in seen:
                    continue
                seen.add(key)
                w = ex.window(nodes)
                if w is None:
                    continue
                r = len(nodes)-int(args.objective == 'gates')
                f = pool.submit(solve_window, w, r, kissat, args.window_timeout, deadline)
                pending[f] = epoch, w
                stats['attempted'] += 1
            if not pending:
                break
            done, _ = futures.wait(pending, timeout=0.05, return_when=futures.FIRST_COMPLETED)
            for f in done:
                generation, w = pending.pop(f)
                result = f.result()
                stats[result['status']] += 1
                stats['windows'].append(dict(epoch=generation, nodes=w.nodes, inputs=len(w.inputs), outputs=len(w.outputs),
                    **{k: v for k, v in result.items() if k not in ('gates', 'outputs')}))
                if generation != epoch:
                    stats['stale'] += 1
                    continue
                if result['status'] != 'sat':
                    continue
                candidate = splice(c, w, result)
                proof = prove(candidate, original, args.verify_sbox)
                before, after = c.metrics(), candidate.metrics()
                valid = after['Gates'] < before['Gates'] if args.objective == 'gates' else (
                    after['Gate-depth'] < before['Gate-depth'] and after['Gates'] <= before['Gates'])
                if ex.bound is not None and after['Gate-depth'] > ex.bound:
                    valid = False
                if not valid:
                    stats['rejected'] += 1
                    continue
                sw.atomic_write(args.output, sw.serialize(candidate))
                stats['accepted'].append(dict(seconds=time.monotonic()-start, before=before, after=after, verification=proof))
                c = candidate; epoch += 1
                ex = Extractor(c, args); samples = ex.samples(rng); seen = set(); exhausted = False
    proof = prove(vf.parse(args.output), original, args.verify_sbox)
    stats.update(final=c.metrics(), elapsed_seconds=time.monotonic()-start, verification=proof, epochs=epoch+1)
    sw.atomic_write(args.summary or str(args.output)+'.summary.json', json.dumps(stats, indent=2)+'\n')
    if not quiet:
        print(json.dumps({k: v for k, v in stats.items() if k != 'windows'}), flush=True)
    return stats


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', nargs='?'); p.add_argument('output', nargs='?')
    p.add_argument('--mode', choices=['linear', 'mixed'], default='linear')
    p.add_argument('--objective', choices=['gates', 'depth'], default='gates')
    p.add_argument('--kissat', default=str(ROOT/'tools/kissat/build/kissat'))
    p.add_argument('--seconds', type=float, default=60)
    p.add_argument('--threads', type=int, default=min(8, os.cpu_count() or 1))
    p.add_argument('--window-timeout', type=float, default=2)
    p.add_argument('--min-k', type=int, default=6); p.add_argument('--max-k', type=int, default=11)
    p.add_argument('--max-side', type=int, default=8)
    p.add_argument('--preserve-depth', action='store_true'); p.add_argument('--max-depth', type=int)
    p.add_argument('--systematic', action='store_true'); p.add_argument('--seed', type=int, default=1)
    p.add_argument('--verify-sbox', choices=sorted(sw.TABLES))
    p.add_argument('--summary'); p.add_argument('--self-test', action='store_true')
    return p


def self_test(kissat):
    records = []
    class Tests(unittest.TestCase):
        def circuit(self, ins, gates, outputs):
            return vf.Circuit('test', ins, outputs, [g.out for g in gates if g.out not in outputs], gates)

        def run_window(self, c, r, objective='gates', seconds=2):
            args = parser().parse_args([]); args.max_side = 0; args.objective = objective
            w = Extractor(c, args).window(range(len(c.gates)))
            start = time.monotonic()
            result = solve_window(w, r, kissat, seconds, start+seconds)
            self.assertEqual(result['status'], 'sat')
            candidate = splice(c, w, result)
            prove(candidate, c)
            records.append(dict(test=self.id(), seconds=time.monotonic()-start, before=c.metrics(), after=candidate.metrics()))
            return candidate

        def test_redundant_eight(self):
            ins = ['x%d' % i for i in range(8)]
            gates = [vf.Gate('XOR', 'a', ('x0', 'x1')), vf.Gate('XOR', 'b', ('a', 'x1'))]
            prev = 'b'
            for i in range(2, 8):
                out = 'g%d' % i
                gates.append(vf.Gate('XOR', out, (prev, ins[i]))); prev = out
            c = self.circuit(ins, gates, [prev])
            candidate = self.run_window(c, 7, seconds=0.95)
            self.assertIn(len(candidate.gates), (6, 7))
            self.assertLess(records[-1]['seconds'], 1)

        def test_depth(self):
            ins = ['x%d' % i for i in range(8)]
            gates = []; prev = ins[0]
            for i in range(1, 8):
                out = 'g%d' % i
                gates.append(vf.Gate('XOR', out, (prev, ins[i]))); prev = out
            c = self.circuit(ins, gates, [prev])
            candidate = self.run_window(c, 7, 'depth')
            self.assertLess(candidate.metrics()['Gate-depth'], 7)
            self.assertEqual(len(candidate.gates), 7)

        def test_affine_and_alias(self):
            c = self.circuit(['x', 'y'], [vf.Gate('NOT', 'a', ('x',)), vf.Gate('XOR', 'b', ('a', 'y'))], ['b'])
            candidate = self.run_window(c, 1)
            self.assertEqual(candidate.gates[0].op, 'XNOR')
            c = self.circuit(['x'], [vf.Gate('NOT', 'a', ('x',)), vf.Gate('NOT', 'b', ('a',))], ['b'])
            self.run_window(c, 0)

        def test_compression(self):
            rng = random.Random(4)
            for _ in range(50):
                vs = [rng.getrandbits(200) for _ in range(12)]
                d, cs, ts = compress(vs, [vs[0]^vs[7], 0])
                self.assertEqual(ts, [cs[0]^cs[7], 0]); self.assertLessEqual(d, 12)
            with self.assertRaises(AssertionError):
                compress([1], [2])

        def test_mixed_safety(self):
            c = self.circuit(['x', 'y'], [vf.Gate('XOR', 'a', ('x', 'y')), vf.Gate('AND', 'b', ('a', 'y')),
                vf.Gate('XOR', 'z', ('b', 'a'))], ['z'])
            ex = Extractor(c, parser().parse_args([]))
            self.assertIsNone(ex.window({0, 2}))
            self.assertNotIn('b', ex.window({0}).inputs)
            bad = self.circuit(c.inputs, [c.gates[0], vf.Gate('AND', 'b', ('x', 'y')), c.gates[2]], c.outputs)
            with self.assertRaises(ValueError):
                prove(bad, c)

        def test_unsat_depth(self):
            c = self.circuit(['x', 'y'], [vf.Gate('XOR', 'z', ('x', 'y'))], ['z'])
            args = parser().parse_args([]); args.max_depth = 0
            w = Extractor(c, args).window({0})
            result = solve_window(w, 1, kissat, 2, time.monotonic()+2)
            self.assertEqual(result['status'], 'unsat')

        def test_side_reuse_and_frozen_output_alias(self):
            c = self.circuit(['x', 'y'], [vf.Gate('AND', 'a', ('x', 'y')),
                vf.Gate('XOR', 'b', ('a', 'x')), vf.Gate('XOR', 'z', ('b', 'x'))], ['z'])
            w = Extractor(c, parser().parse_args([])).window({1, 2})
            result = solve_window(w, 0, kissat, 2, time.monotonic()+2)
            self.assertEqual(result['status'], 'sat')
            candidate = splice(c, w, result)
            prove(candidate, c)
            self.assertEqual([g.out for g in candidate.gates if g.op == 'AND'], ['a'])
            # A sibling computation is available free, even after the window in
            # the original topological order. Splicing must re-sort the DAG.
            c = self.circuit(['x', 'y'], [vf.Gate('XOR', 'a', ('x', 'y')),
                vf.Gate('XOR', 'b', ('a', 'x')), vf.Gate('XOR', 'side', ('x', 'y')),
                vf.Gate('AND', 'z', ('a', 'b')), vf.Gate('AND', 'q', ('side', 'x'))], ['z', 'q'])
            w = Extractor(c, parser().parse_args([])).window({0, 1})
            self.assertIn('side', w.inputs)
            result = solve_window(w, 0, kissat, 2, time.monotonic()+2)
            self.assertEqual(result['status'], 'sat')
            prove(splice(c, w, result), c)

        def test_small_encoding_exhaustive(self):
            # Enumerate all ordered two-gate networks independently, including
            # arrival depths, then compare SAT for every 3-bit target/depth.
            inputs, arrivals = [1, 2, 4, 0], [0, 1, 0, 0]
            achievable = set()
            for a, b in itertools.combinations(range(4), 2):
                v = inputs+[inputs[a]^inputs[b]]
                dep = arrivals+[1+max(arrivals[a], arrivals[b])]
                for x, y in itertools.combinations(range(5), 2):
                    if 4 not in (x, y):
                        continue  # Gate 0 must be used; only gate 1 is output.
                    achievable.add((v[x]^v[y], 1+max(dep[x], dep[y])))
            for target in range(8):
                for limit in (0, 1, 2, 3):
                    w = Window((0, 1), ('a', 'b', 'c', '0'), ('z',), inputs,
                        [target], [0]*4, [0], arrivals, [limit], 3, False)
                    result = solve_window(w, 2, kissat, 2, time.monotonic()+2)
                    # With one output and every gate live, the final gate must
                    # drive the output, even when the target is a direct input.
                    expected = any(v == target and d <= limit for v, d in achievable)
                    self.assertEqual(result['status'], 'sat' if expected else 'unsat')

        def test_epoch_commit_and_reparse(self):
            gates = [vf.Gate('XOR', 'a', ('x', 'y')), vf.Gate('XOR', 'z', ('a', 'y'))]
            c = self.circuit(['x', 'y'], gates, ['z'])
            with tempfile.TemporaryDirectory() as tmp:
                source, output = Path(tmp)/'input.slp', Path(tmp)/'output.ncff'
                sw.atomic_write(source, sw.serialize(c))
                args = parser().parse_args([str(source), str(output), '--min-k', '2', '--max-k', '2',
                    '--seconds', '1', '--threads', '2', '--kissat', kissat])
                stats = optimize(args, quiet=True)
                self.assertEqual(len(stats['accepted']), 1)
                self.assertEqual(stats['final']['Gates'], 1)
                prove(vf.parse(output), c)

        def test_real_mixed_five_seconds(self):
            source = ROOT/'nist-circuits/data/slp/aes/aes-sbox/aes-sbox-a32-ad7-g103-gd32-xx71-10.circ.txt'
            with tempfile.TemporaryDirectory() as tmp:
                args = parser().parse_args([str(source), str(Path(tmp)/'out.ncff'), '--mode', 'mixed',
                    '--verify-sbox', 'aes', '--seconds', '5', '--threads', '4', '--kissat', kissat])
                stats = optimize(args, quiet=True)
                self.assertGreater(stats['attempted'], 0)
                self.assertIn('256/256 aes PASS', stats['verification'])
                records.append({k: v for k, v in stats.items() if k != 'windows'})
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Tests))
    summary = dict(passed=result.wasSuccessful(), tests=result.testsRun, results=records)
    sw.atomic_write(ROOT/'reports/sat-linear/self-test.json', json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary))
    if not result.wasSuccessful():
        raise RuntimeError('self-tests failed')


def main():
    p = parser(); args = p.parse_args()
    if args.threads < 1 or args.seconds <= 0 or args.window_timeout <= 0 or args.min_k < 1 or args.max_k < args.min_k or args.max_side < 0:
        p.error('invalid thread, time, window, or side-input bounds')
    if args.max_depth is not None and args.max_depth < 0:
        p.error('max-depth must be nonnegative')
    if args.self_test:
        self_test(str(Path(args.kissat).resolve()))
    else:
        if not args.input or not args.output:
            p.error('input and output required')
        if Path(args.input).resolve() == Path(args.output).resolve():
            p.error('input and output must differ')
        if args.summary and Path(args.summary).resolve() in (Path(args.input).resolve(), Path(args.output).resolve()):
            p.error('summary must differ from circuit paths')
        optimize(args)


if __name__ == '__main__':
    main()
