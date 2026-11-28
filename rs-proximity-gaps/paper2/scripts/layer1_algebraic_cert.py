#!/usr/bin/env python3
"""Independent finite-field base-panel check, not a universal-in-prime proof.

Exhaust all k <= a < b < n and every alpha in F_p for the stated primes.
Bad means agreement >= 2k = sqrt(nk) with some polynomial of degree < k.
Information-set interpolation is complete: every such polynomial agreeing
on >= 2k points is determined by k of those points. Nondegenerate nonzero bad challenges
are checked against the <= 8 base-panel bound; zero is counted separately.
No symbolic package, external artifact, Lean build, or random sampling.
"""
from itertools import combinations
from math import gcd, isqrt


def agreements(values, domain, k, p):
    if k == 1:
        return max(values.count(y) for y in set(values))
    assert k == 2
    candidates = set()
    for i, j in combinations(range(len(domain)), 2):
        slope = (values[j]-values[i])*pow(domain[j]-domain[i], -1, p) % p
        candidates.add(((values[i]-slope*domain[i]) % p, slope))
    return max(sum((c+s*x-y) % p == 0 for x, y in zip(domain, values))
               for c, s in candidates)


def main():
    panels = pencils = challenges = 0
    max_bad = 0
    degenerate = 0
    print('| p | n | k | pencils | max nonzero bad challenges |')
    print('|---:|---:|---:|---:|---:|')
    for p in (5, 13, 17, 29, 37, 41):
        assert all(p % d for d in range(2, isqrt(p)+1))
        for n, k in ((4, 1), (8, 2)):
            if (p-1) % n:
                continue
            omega = next(w for w in range(2, p) if pow(w, n, p) == 1
                         and pow(w, n//2, p) != 1)
            domain = [pow(omega, i, p) for i in range(n)]
            assert len(set(domain)) == n
            panels += 1
            panel_max = 0
            for a, b in combinations(range(k, n), 2):
                pencils += 1
                va = [pow(x, a, p) for x in domain]
                vb = [pow(x, b, p) for x in domain]
                scores = [agreements([(x+alpha*y) % p for x, y in zip(va, vb)],
                                     domain, k, p) for alpha in range(p)]
                challenges += p
                bad = {alpha for alpha in range(p) if scores[alpha] >= 2*k}
                factor = pow(omega, b-a, p)
                assert all(scores[alpha] == scores[alpha*factor % p] for alpha in range(p))
                assert {alpha*factor % p for alpha in bad} == bad
                nonzero = bad - {0}
                order = n // gcd(b-a, n)
                assert len(nonzero) % order == 0
                # A fixed half-domain supporting BOTH monomials certifies an
                # entire bad pencil, the paper's excluded boundary degeneracy.
                fixed_half = next((S for S in combinations(range(n), 2*k)
                    if agreements([va[i] for i in S], [domain[i] for i in S], k, p) == 2*k
                    and agreements([vb[i] for i in S], [domain[i] for i in S], k, p) == 2*k), None)
                if fixed_half is not None:
                    assert bad == set(range(p))
                    degenerate += 1
                    print(f'<!-- excluded boundary pencil: p={p}, n={n}, (a,b)=({a},{b}), fixed half={fixed_half} -->')
                    continue
                assert len(nonzero) <= 8, (p, n, a, b, nonzero)
                # Explicit squarefree eliminator E(X)=product_{alpha in B*}(X-alpha).
                poly = [1]
                for alpha in sorted(nonzero):
                    nxt = [0]*(len(poly)+1)
                    for i, c in enumerate(poly):
                        nxt[i] = (nxt[i]-alpha*c) % p
                        nxt[i+1] = (nxt[i+1]+c) % p
                    poly = nxt
                roots = {x for x in range(p) if sum(c*pow(x, i, p)
                         for i, c in enumerate(poly)) % p == 0}
                assert roots == nonzero and len(poly)-1 <= 8
                panel_max = max(panel_max, len(nonzero))
            max_bad = max(max_bad, panel_max)
            print(f'| {p} | {n} | {k} | {(n-k)*(n-k-1)//2} | {panel_max} |')
    assert panels == 8 and pencils == 48 and max_bad == 8
    print(f'PASS: {panels} panels, {pencils} pencils, {challenges} challenges; max |B*| = {max_bad}.')
    print(f'Explicit fixed-half boundary degeneracies checked separately: {degenerate}.')
    print('Exact finite-panel verification only; universal characteristic/scale claims require the paper proofs.')


if __name__ == '__main__':
    main()
