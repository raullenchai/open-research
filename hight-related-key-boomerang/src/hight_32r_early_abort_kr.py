#!/usr/bin/env python3
"""Hash-consed symbolic byte-expression DAG with exact XOR cancellation.

Used by `hight_path1_relay_boomerang.py` and `hight_32r_sub60_relay.py` to
compute exact master-key byte dependency cones across outer HIGHT rounds.
"""
from functools import lru_cache


class Expressions:
    """Hash-consed byte expressions over constants ('c'), plaintexts ('p'), and key bytes ('k')."""

    def __init__(self):
        self.nodes = []
        self.ids = {}

    def node(self, op, *args):
        item = (op, *args)
        if item not in self.ids:
            self.ids[item] = len(self.nodes)
            self.nodes.append(item)
        return self.ids[item]

    def const(self, n):
        return self.node("c", n & 255)

    def bxor(self, a, b):
        terms = set()
        value = 0
        for n in (a, b):
            children = self.nodes[n][1:] if self.nodes[n][0] == "xor" else (n,)
            for c in children:
                if self.nodes[c][0] == "c":
                    value ^= self.nodes[c][1]
                elif c in terms:
                    terms.remove(c)
                else:
                    terms.add(c)
        if value:
            terms.add(self.const(value))
        if not terms:
            return self.const(0)
        if len(terms) == 1:
            return next(iter(terms))
        return self.node("xor", *sorted(terms))

    @lru_cache(None)
    def support(self, n):
        op, *args = self.nodes[n]
        if op == "k":
            return frozenset(args)
        if op in ("c", "p"):
            return frozenset()
        return frozenset().union(*(self.support(a) for a in args))

    @lru_cache(None)
    def cone(self, n):
        op, *args = self.nodes[n]
        if op in ("c", "p", "k"):
            return frozenset()
        return frozenset([n]).union(*(self.cone(a) for a in args))


if __name__ == "__main__":
    e = Expressions()
    k0, k1, p0 = e.node("k", 0), e.node("k", 1), e.node("p", 0)
    expr = e.bxor(e.bxor(k0, p0), e.bxor(k1, p0))
    assert e.support(expr) == frozenset({0, 1}), "XOR cancellation self-test failed"
    print("[PASS] Symbolic byte-expression XOR cancellation & support extraction verified.")
