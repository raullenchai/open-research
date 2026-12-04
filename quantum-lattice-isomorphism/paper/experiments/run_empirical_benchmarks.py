#!/usr/bin/env python3
r"""Deterministic, exact Gram-LLL benchmark; run with Python 3 (sympy, mpmath).

Columns are basis vectors. All SPD, determinant, GS, LLL, duality and transport
certificates use exact rationals; mpmath (80 digits) formats logarithms/norms.
Wall times alone are nondeterministic. No external data or subprocesses are used.

IMPORTANT: the requested alpha=1 rule W2=W1 is implemented literally. Being
unimodular does NOT make W1 short for Q^-1. Thus signed savings can be negative.
Actual primal-frame reuse on an integral unimodular Q uses W2=Q W1; the script
also reports that distinct, valid reuse result, without replacing the requested
measurement. Neither unreversed dual loss nor compression is assumed positive.
"""
from fractions import Fraction as F
from functools import reduce
from math import gcd, lcm, prod
from pathlib import Path
import json
import random
import time

import mpmath as mp
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

mp.mp.dps = 80
DELTA = F(99, 100)
SEEDS = (1701, 1702, 1703)


def rational(x):
    return F(int(sp.numer(x)), int(sp.denom(x)))


def gs(g):
    """Exact LDL^T: its positive diagonal is forward squared GS lengths."""
    n = g.rows
    mu = [[F(0) for _ in range(n)] for _ in range(n)]
    d = []
    for i in range(n):
        for j in range(i):
            mu[i][j] = (rational(g[i, j]) - sum(
                mu[i][k]*mu[j][k]*d[k] for k in range(j))) / d[j]
        d.append(rational(g[i, i])-sum(mu[i][k]**2*d[k] for k in range(i)))
        assert d[-1] > 0, 'Gram is not SPD'
        mu[i][i] = F(1)
    return mu, d


def inv(g):
    return g.inv(method='DM')


def determinant(g):
    return int(g.det(method='domain-ge'))


def integral(g):
    assert all(x.q == 1 for x in g), 'nonintegral matrix'
    return g


def lll(g):
    """Exact Gram-matrix LLL, delta=99/100, with incremental rational GS."""
    n = g.rows
    mu, d = gs(g)
    # Row lists store columns of the unimodular change of basis.
    w = [[int(i == j) for j in range(n)] for i in range(n)]
    k = 1
    swaps = reductions = 0
    while k < n:
        for j in range(k-1, -1, -1):
            q = (mu[k][j] + F(1, 2)).__floor__()
            if q:
                w[k] = [x-q*y for x, y in zip(w[k], w[j])]
                for h in range(j):
                    mu[k][h] -= q*mu[j][h]
                mu[k][j] -= q
                reductions += 1
        if d[k] >= (DELTA-mu[k][k-1]**2)*d[k-1]:
            k += 1
            continue
        t = mu[k][k-1]
        b = d[k] + t*t*d[k-1]
        new_t = t*d[k-1]/b
        d[k] = d[k]*d[k-1]/b
        d[k-1] = b
        w[k], w[k-1] = w[k-1], w[k]
        for j in range(k-1):
            mu[k][j], mu[k-1][j] = mu[k-1][j], mu[k][j]
        mu[k][k-1] = new_t
        for i in range(k+1, n):
            v = mu[i][k]
            mu[i][k] = mu[i][k-1]-t*v
            mu[i][k-1] = v+new_t*mu[i][k]
        swaps += 1
        k = max(k-1, 1)
    W = sp.Matrix(w).T
    assert abs(determinant(W)) == 1
    H = W.T*g*W
    check_mu, check_d = gs(H)
    assert check_d == d
    assert all(abs(check_mu[i][j]) <= F(1, 2) for i in range(n) for j in range(i))
    assert all(d[i] >= (DELTA-check_mu[i][i-1]**2)*d[i-1] for i in range(1, n))
    return W, H, d, dict(swaps=swaps, size_reductions=reductions)


def root_gram(n):
    # D4 has three arms of length 1; E6/E8 have arms (2,2,1)/(2,4,1).
    arms = {4: (1, 1, 1), 6: (2, 2, 1), 8: (2, 4, 1)}[n]
    g = 2*sp.eye(n)
    v = 1
    for length in arms:
        previous = 0
        for _ in range(length):
            g[previous, v] = g[v, previous] = -1
            previous = v
            v += 1
    return g


def bw16():
    """BW16 = RM(2,4) + 2 Z^16 + Z*(1/2,...,1/2), integral norm 4."""
    rm = [[1]*16] + [[(x >> i) & 1 for x in range(16)] for i in range(4)]
    rm += [[((x >> i) & 1)*((x >> j) & 1) for x in range(16)]
           for i in range(4) for j in range(i+1, 4)]
    generators = sp.Matrix([[1]*16] + [[2*x for x in r] for r in rm]
                           + (4*sp.eye(16)).tolist()).T
    basis = hermite_normal_form(generators)/2
    g = integral(basis.T*basis)
    assert determinant(g) == 256
    assert lcm(*(int(x.q) for x in inv(g))) == 2
    words = [0]
    for row in rm:
        mask = sum(v << i for i, v in enumerate(row))
        words += [w ^ mask for w in words]
    assert len(set(words)) == 2048
    assert min(w.bit_count() for w in words if w) == 4
    # Integer coset: a nonzero codeword has weight >=4; zero codeword
    # gives a nonzero 2Z vector of norm >=4. Half coset: 16*(1/2)^2=4.
    witness = integral(inv(basis)*sp.Matrix([2]+[0]*15))
    assert (witness.T*g*witness)[0] == 4
    return g


def scramble(n, seed):
    rng = random.Random(seed)
    u = sp.eye(n)
    # Both directions, with high-amplitude shears and additional mixing.
    for step in range(2*n):
        i, j = rng.sample(range(n), 2)
        c = rng.choice((-1, 1))*rng.randint(2, 8)
        if step < n//2:
            c *= 256
        u[:, j] = u[:, j] + c*u[:, i]
    return u


def module_scramble(p, seed):
    rng = random.Random(seed)
    b = sp.eye(2*p)
    polynomials = []
    for step in range(4):
        f = [rng.randint(-3, 3) for _ in range(p)]
        f[rng.randrange(p)] += rng.choice((-64, 64))
        c = sp.Matrix(p, p, lambda i, j: f[(i-j) % p])
        s = sp.eye(2*p)
        if step % 2 == 0:
            s[:p, p:] = c
        else:
            s[p:, :p] = c
        b = b*s
        polynomials.append(f)
    P = sp.Matrix(p, p, lambda i, j: int((i+j) % p == 0))
    J = sp.zeros(2*p)
    J[:p, p:], J[p:, :p] = P, -P
    assert b*J*b.T == J and b.T*J*b == J
    return b, J, polynomials


def mpf(x):
    x = rational(x)
    return mp.mpf(x.numerator)/x.denominator


def bits(x):
    return mp.log(mpf(x), 2)


def modulus(squared_product):
    """Exact ceil(3+log2(sqrt(x))), including exact powers of four."""
    x = rational(squared_product)
    k = 3
    while F(4)**(k-3) < x:
        k += 1
    while F(4)**(k-4) >= x:
        k -= 1
    return k


def strings(xs):
    return [str(x) for x in xs]


def measure(name, family, g, alpha, seed, p=None):
    start = time.perf_counter()
    n = g.rows
    assert g == g.T
    _, gd = gs(g)
    det_g = prod(gd)
    gi = inv(g)
    assert lcm(*(int(x.q) for x in gi)) == alpha
    if p:
        u, jsym, polynomials = module_scramble(p, seed)
    else:
        u = scramble(n, seed)
        polynomials = None
    assert abs(determinant(u)) == 1
    q = u.T*g*u
    assert q == q.T
    _, raw = gs(q)
    assert prod(raw) == det_g  # exact SPD + determinant certificate
    qi = inv(q)
    assert q*qi == sp.eye(n)
    if p:
        assert prod(raw) == 1 and q*jsym*q.T == jsym
    # Q^-1 columns under Q have Gram Q^-1. J reverses the columns.
    J = sp.eye(n)[:, ::-1]
    _, dual_raw = gs(qi)
    _, rev_raw = gs(J.T*qi*J)
    assert rev_raw == [1/x for x in raw[::-1]]
    raw_product = max(raw)*max(1/x for x in raw)
    kraw = modulus(raw_product)
    defect = bits(max(dual_raw)/max(1/x for x in raw))/2
    W1, H, a, stats1 = lll(q)
    # W1^vee = Q^-1 W1^-T. Its Q-Gram is H^-1, independently
    # computed here, rather than defining reversed norms by reciprocals.
    W1i = inv(W1)
    dual_basis = qi*W1i.T*J
    reversed_gram = dual_basis.T*q*dual_basis
    assert reversed_gram == J.T*inv(H)*J
    _, rev = gs(reversed_gram)
    products = [rev[i]*a[n-1-i] for i in range(n)]
    assert all(x == 1 for x in products)
    error2 = max(abs(bits(x)) for x in products)
    assert error2 < mp.mpf('1e-10')
    qp = integral(alpha*qi)
    if alpha > 1:
        W2, H2, a2, stats2 = lll(qp)
    else:
        W2 = W1
        H2 = W2.T*qp*W2
        _, a2 = gs(H2)
        stats2 = None
    assert abs(determinant(W2)) == 1
    transported = qi*W2
    ht = transported.T*q*transported
    assert ht == H2/alpha
    _, adual = gs(ht)
    assert adual == [x/alpha for x in a2]
    R1 = mp.sqrt(mpf(max(a)))
    Rscaled = mp.sqrt(mpf(max(a2))/alpha)
    Rtransport = mp.sqrt(mpf(max(adual)))
    error4 = abs(Rscaled-Rtransport)
    assert error4 < mp.mpf('1e-10')
    kpre = modulus(max(a)*max(adual))
    corrected = None
    if alpha == 1:
        # Genuine self-dual reuse: Q^-1 (Q W1) = W1, since Q is integral
        # unimodular. This is an additional diagnostic, not W2=W1.
        reuse = integral(q*W1)
        assert abs(determinant(reuse)) == 1 and qi*reuse == W1
        corrected = modulus(max(a)**2)
    row = dict(name=name, family=family, dimension=n, seed=seed, alpha=alpha,
               det_G0=str(det_g), det_Q=str(prod(raw)), kappa_raw=kraw,
               kappa_pre=kpre, delta_kappa=kraw-kpre,
               unreversed_dual_defect_bits=float(defect), reversed_dual_defect_bits=0.0,
               theorem2_error_bits=float(error2), theorem4_absolute_norm_error=float(error4),
               R1=mp.nstr(R1, 30), R_M_scaled=mp.nstr(Rscaled, 30),
               R_transported=mp.nstr(Rtransport, 30),
               kappa_valid_primal_reuse=corrected,
               delta_kappa_valid_primal_reuse=None if corrected is None else kraw-corrected,
               W2_rule='W1 (literal requested reuse)' if alpha == 1 else 'independent LLL on alpha Q^-1',
               lll_primal=stats1, lll_dual=stats2,
               raw_gs_squared=strings(raw), raw_dual_gs_squared=strings(dual_raw),
               raw_reversed_dual_gs_squared=strings(rev_raw),
               pre_gs_squared=strings(a), pre_reversed_dual_gs_squared=strings(rev),
               Qprime_W2_gs_squared=strings(a2), transported_gs_squared=strings(adual),
               certificates=dict(G0=g.tolist(), U=u.tolist(), Q=q.tolist(),
                                 W1=W1.tolist(), W2=W2.tolist()),
               circulant_shear_polynomials=polynomials,
               runtime_seconds=round(time.perf_counter()-start, 6))
    # Keep exact integers as JSON numbers, not SymPy objects.
    row['certificates'] = {k: [[int(x) for x in r] for r in v]
                           for k, v in row['certificates'].items()}
    print(f"Verified {name:12s} seed={seed}: {row['runtime_seconds']:.2f}s", flush=True)
    return row


def main():
    start = time.perf_counter()
    e8 = root_gram(8)
    bw = bw16()
    for g, expected in [(root_gram(4), 4), (root_gram(6), 3), (e8, 1), (bw, 256)]:
        assert determinant(g) == expected
    rows = []
    # Always use three seeds at 16/32/48: deterministic coverage does not
    # depend on CPU speed. Try 64 once; record its actual time transparently.
    for n in (16, 32, 48):
        for seed in SEEDS:
            rows.append(measure(f'Z^{n}', 'simple', sp.eye(n), 1, seed))
    rows.append(measure('Z^64', 'simple', sp.eye(64), 1, SEEDS[0]))
    for copies in (1, 2, 4):
        rows.append(measure(f'E8^{copies}', 'remarkable_unimodular',
                            sp.diag(*([e8]*copies)), 1, SEEDS[0]))
    for name, g, alpha in [('D4', root_gram(4), 2), ('E6', root_gram(6), 3),
                           ('BW16', bw, 2), ('BW16^2', sp.diag(bw, bw), 2)]:
        rows.append(measure(name, 'nonunimodular_genus', g, alpha, SEEDS[0]))
    for p in (11, 23):
        rows.append(measure(f'Module p={p}', 'safe_prime_circulant',
                            sp.eye(2*p), 1, SEEDS[0], p))
    result = dict(schema_version=1, arithmetic='exact rational certificates; 80-digit mpmath',
                  delta='99/100', c=8, seeds=list(SEEDS),
                  notes=[
                      'All columns are measured basis vectors; Q^-1 J denotes reversed dual columns under Q.',
                      'Literal W2=W1 for alpha=1 need not reduce Q^-1; signed compression may be negative.',
                      'Valid primal reuse W2=Q W1 is separately measured for alpha=1.',
                      'Unreversed dual defect is signed and need not be positive.',
                      'BW16 minimum 4 certified by exhaustive RM(2,4) code weights and a norm-4 witness.',
                      'Timings vary by hardware; all lattice data and exact measurements are deterministic.',
                      'These are small-dimensional LLL experiments, not quantum attack or large-dimensional security estimates.'
                  ], rows=rows, total_runtime_seconds=round(time.perf_counter()-start, 6))
    output = Path(__file__).with_name('empirical_results.json')
    output.write_text(json.dumps(result, indent=2)+'\n')
    print('\n| Instance | Seed | m | alpha | raw k | pre k (literal) | saved | unrev bits | rev bits | valid reuse k | seconds |')
    print('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for r in rows:
        valid = r['kappa_valid_primal_reuse']
        print(f"| {r['name']} | {r['seed']} | {r['dimension']} | {r['alpha']} | {r['kappa_raw']} | {r['kappa_pre']} | {r['delta_kappa']:+d} | {r['unreversed_dual_defect_bits']:.2f} | 0.00 | {valid if valid is not None else '—'} | {r['runtime_seconds']:.2f} |")
    print(f"\nAll exact assertions passed. Total: {result['total_runtime_seconds']:.2f}s. Results: {output}")
    print('Caveat: literal W2=W1 is not generally short for Q^-1. Valid reuse uses W2=Q W1.')


if __name__ == '__main__':
    main()
