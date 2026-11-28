#!/usr/bin/env python3
"""Exact rational probabilities; displayed logarithms certified by integer powers.

Leaderboard scores are quoted external certificates, NOT re-proved here.
Sources: https://better.codes/ (2026-11-28) and
https://github.com/proximity-prize/proximity-prize (official profiles).
R = log2(k_row) is the conservative binary-fold-to-constant convention.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt


def bits(prob):
    """Round -log2(prob) to cents, then certify rounding using exact integers."""
    assert 0 < prob <= 1
    with localcontext() as ctx:
        ctx.prec = 60
        x = Decimal(prob.numerator) / Decimal(prob.denominator)
        cents = int((-100 * x.ln() / Decimal(2).ln()).to_integral_value())
    # cents - .5 <= -100 log2(prob) <= cents + .5.
    a, b = prob.numerator ** 200, prob.denominator ** 200
    lo, hi = 2 * cents - 1, 2 * cents + 1
    assert (a << max(lo, 0)) <= (b << max(-lo, 0))
    assert (a << max(hi, 0)) >= (b << max(-hi, 0))
    return f'{cents // 100}.{cents % 100:02d}'


def main():
    profiles = [('koalaIRS12', (2**31-2**24+1)**6, 2**18, 2**17, 8),
                ('binary-irs', 2**192, 2**21, 2**20, 64)]
    eps = F(1, 2**128)
    unique = F(3, 4)**128
    attack_delta = F(122369, 262144)
    attack = (1-attack_delta)**128
    assert bits(unique) == '53.12'  # 53.1247999..., not 53.13 rounded nearest.
    assert bits(attack) == '116.13'
    assert bits(F(1, 2)**128) == '128.00'
    # Johnson: (1/sqrt(2))^128 = 2^-64 exactly.
    johnson = F(1, 2**64)
    assert johnson**2 == F(1, 2)**128 and bits(johnson) == '64.00'
    # Rational enclosure of sqrt(1/2), hence of the halved Johnson endpoint.
    scale = 10**12
    root = isqrt(scale**2 // 2)
    low, high = F(root, scale), F(root+1, scale)
    assert low**2 < F(1, 2) < high**2
    lower_bits = bits(((1+low)/2)**128)
    assert lower_bits == bits(((1+high)/2)**128) == '29.24'
    rows = [('Unique decoding', '1/4', bits(unique), bits(unique)),
            ('Threshold halving (open endpoints)', '(delta_J/2, 1/4)', '(29.24, 53.12)', '(29.24, 53.12)'),
            ('Johnson', '1 - 1/sqrt(2)', bits(johnson), bits(johnson)),
            ('better.codes lower (Nov 24 snapshot)', 'external certificate', '69.61', '--'),
            ('better.codes lower (Nov 28 checked)', 'external certificate', '69.69', '--'),
            ('better.codes attack upper', '122369/262144', bits(attack), '--'),
            ('Capacity benchmark', '1/2', '128.00', '128.00')]
    print('| Bound / benchmark | Effective radius | koalaIRS12 bits | binary-irs bits |')
    print('|---|---|---:|---:|')
    for row in rows:
        print('| ' + ' | '.join(row) + ' |')
    print('\nCommit term nR/|F| (R = log2(k_row); not the Toy IOP combination certificate):')
    for name, field, n, k, s in profiles:
        r = k.bit_length()-1
        assert 2**r == k and F(k, n) == F(1, 2)
        commit = F(n*r, field)
        assert commit < eps
        print(f'{name}: n={n}, k_row={k}, s={s}, R={r}, |F|={field}; bits={bits(commit)}')
    print('\nLaTeX rows:')
    for row in rows:
        print(' & '.join(row).replace('_', r'\_') + r' \\')
    print('\nPASS: exact probability identities and rounding inequalities.')
    print('53.13 is a loose upward approximation; nearest 0.01 bit is 53.12.')
    print('Threshold-halving bounds hold throughout the open zone, including characteristic 2.')
    print('Scores are spot-check quantities, not total protocol security; no binary champion is inferred.')


if __name__ == '__main__':
    main()
