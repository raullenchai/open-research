#!/usr/bin/env python3
"""Verify challenge-3-39-0 using only the Python 3 standard library.

Raullen Chai (MachineFi Labs), raullen@machinefi.com.
Coefficient order: x_i*x_j for j=0..n-1, i=0..j; x_0..x_(n-1); 1.
No CUDA code, solver output, or external Python packages are used.
"""
import argparse
import bz2
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent
SOLUTION = (
    29, 16, 14, 28, 3, 25, 21, 3, 25, 28, 2, 11, 15,
    16, 23, 12, 19, 26, 12, 24, 11, 26, 20, 13, 22, 2,
    20, 18, 21, 8, 3, 14, 3, 6, 14, 2, 27, 0, 18,
)


def load_equations(path):
    """Reject malformed headers, rows, and noncanonical field coefficients."""
    with bz2.open(path, 'rt', encoding='ascii') as stream:
        text = stream.read()
    header, separator, body = text.partition('*********************')
    if not separator:
        raise ValueError('missing coefficient separator')
    metadata = {}
    for line in header.splitlines():
        if line.strip():
            key, sep, value = line.partition(':')
            if not sep or key.strip() in metadata:
                raise ValueError('malformed or duplicate metadata')
            metadata[key.strip()] = value.strip()
    expected = {
        'Galois Field': 'GF(31)', 'Number of variables (n)': '39',
        'Number of polynomials (m)': '78', 'Seed': '0',
        'Order': 'graded reverse lex order',
    }
    if metadata != expected:
        raise ValueError('header does not identify challenge-3-39-0')
    rows = body.split(';')
    if rows[-1].strip() or len(rows) - 1 != 78:
        raise ValueError('expected exactly 78 semicolon-terminated equations')
    width = 39 * (39 + 1) // 2 + 39 + 1
    equations = []
    for number, row in enumerate(rows[:-1], 1):
        coefficients = tuple(map(int, row.split()))
        if len(coefficients) != width:
            raise ValueError(f'equation {number}: invalid coefficient count')
        if any(c < 0 or c >= 31 for c in coefficients):
            raise ValueError(f'equation {number}: coefficient outside GF(31)')
        equations.append(coefficients)
    return equations


def residuals(equations, vector):
    if len(vector) != 39 or any(type(v) is not int or not 0 <= v < 31 for v in vector):
        raise ValueError('expected 39 canonical GF(31) coordinates')
    monomials = [vector[i] * vector[j] for j in range(39) for i in range(j + 1)]
    monomials.extend(vector)
    monomials.append(1)
    return [sum(c * t for c, t in zip(row, monomials)) % 31 for row in equations]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--challenge', type=Path,
                        default=ROOT / 'data/challenge-3-39-0.bz2')
    args = parser.parse_args()
    try:
        values = residuals(load_equations(args.challenge), SOLUTION)
    except (OSError, EOFError, UnicodeError, ValueError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 2
    failed = [i for i, value in enumerate(values, 1) if value]
    if failed:
        print(f'FAIL: nonzero equations (1-based): {failed}', file=sys.stderr)
        return 1
    print('PASS: challenge-3-39-0 — 78/78 equations == 0 mod 31')
    print('Solution (x_0 .. x_38):', list(SOLUTION))
    return 0


if __name__ == '__main__':
    sys.exit(main())
