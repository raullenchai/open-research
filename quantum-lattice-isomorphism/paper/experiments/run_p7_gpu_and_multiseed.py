#!/usr/bin/env python3
"""
Blind p5 Multiseed and p7 Fused GPU Public-Q Recovery.

Runs twenty explicit p5 bipartite statevectors and three p7 GPU trials when a
GPU is accessible. Blocked experiments are reported without success claims.
The following p5 implementation is adapted from run_p5_blind_statevector.py.

Upgrades the p = 3 (m = 6) toy control to the smallest true safe prime p = 5
(q_0 = (p - 1) / 2 = 2 is prime; ambient dimension m = 2p = 10):
  - Coset register over (Z/4Z)^10: 4^10 = 2^20 = 1,048,576 amplitudes (float64).
  - First-layer scalar-trace tangent group G_1: dim_F2(G_1) = (3p + 1)/2 = 8, |G_1| = 256.
  - Full bipartite statevector |Psi> = |G_1|^{-1/2} sum_{u in G_1} |u> (x) U_u |psi_Q>:
      256 * 1,048,576 = 2^28 = 268,435,456 joint float64 amplitudes (~2.15 GB RAM).
  - Exact 8-qubit Walsh-Hadamard transform (FWHT) over the full bipartite statevector,
    extracting the hidden subgroup H (|H| = 4) and blind-lifting the noncentral
    involution h_mod to recover the secret basis B in SL_2(R_tilde_5) from public Q only.

Zero access to the secret key B inside solve_p5_from_public_Q (verified by AST audit).
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import time
import statistics
import sys
import subprocess
import os
from fractions import Fraction as F
from pathlib import Path

import numpy as np

P = 5
N = 2 * P  # m = 10


def require(ok: bool, message: str) -> None:
    if not ok:
        raise RuntimeError(message)


# ---------------------------------------------------------------------------
# Exact integer / rational linear algebra helpers (blind-safe)
# ---------------------------------------------------------------------------

def ident(n: int) -> list[list[int]]:
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(a: list[list[int]]) -> list[list[int]]:
    return [list(r) for r in zip(*a)]


def mm(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, c)) for c in bt] for r in a]


def mv(a: list[list[int]], v: list[int]) -> list[int]:
    return [sum(x * y for x, y in zip(r, v)) for r in a]


def add(a: list[list[int]], b: list[list[int]], sign: int = 1) -> list[list[int]]:
    return [[x + sign * y for x, y in zip(r, s)] for r, s in zip(a, b)]


def mod(a: list[list[int]], k: int) -> list[list[int]]:
    return [[x % k for x in r] for r in a]


def gram(q: list[list[int]], rows: list[list[int]]) -> list[list[int]]:
    return mm(mm(rows, q), tr(rows))


def det(a: list[list[int]]) -> int:
    m = [[F(x) for x in r] for r in a]
    val = F(1)
    n = len(m)
    for j in range(n):
        piv = next((i for i in range(j, n) if m[i][j]), None)
        if piv is None:
            return 0
        if piv != j:
            m[j], m[piv] = m[piv], m[j]
            val = -val
        z = m[j][j]
        val *= z
        for i in range(j + 1, n):
            fac = m[i][j] / z
            if fac:
                m[i] = [x - fac * y for x, y in zip(m[i], m[j])]
    require(val.denominator == 1, "Integral determinant expected")
    return int(val)


def rref(a: list[list[int]]) -> tuple[list[list[F]], list[int]]:
    m = [[F(x) for x in r] for r in a]
    pivots: list[int] = []
    i = 0
    for j in range(len(m[0])):
        piv = next((k for k in range(i, len(m)) if m[k][j]), None)
        if piv is None:
            continue
        m[i], m[piv] = m[piv], m[i]
        z = m[i][j]
        m[i] = [x / z for x in m[i]]
        for k in range(len(m)):
            if k != i and m[k][j]:
                fac = m[k][j]
                m[k] = [x - fac * y for x, y in zip(m[k], m[i])]
        pivots.append(j)
        i += 1
        if i == len(m):
            break
    return m, pivots


def inverse(a: list[list[int]]) -> list[list[int]]:
    n = len(a)
    aug, piv = rref([r + s for r, s in zip(a, ident(n))])
    require(piv == list(range(n)), "Singular matrix")
    out = [r[n:] for r in aug]
    require(all(x.denominator == 1 for r in out for x in r), "Nonintegral inverse")
    return [[int(x) for x in r] for r in out]


def lattice_basis(rows: list[list[int]]) -> list[list[int]]:
    a = [r[:] for r in rows]
    k = 0
    for j in range(len(a[0])):
        while True:
            cands = [i for i in range(k, len(a)) if a[i][j]]
            if not cands:
                break
            piv = min(cands, key=lambda i: abs(a[i][j]))
            a[k], a[piv] = a[piv], a[k]
            for i in range(k + 1, len(a)):
                q = a[i][j] // a[k][j]
                if q:
                    a[i] = [x - q * y for x, y in zip(a[i], a[k])]
            if all(a[i][j] == 0 for i in range(k + 1, len(a))):
                if a[k][j] < 0:
                    a[k] = [-x for x in a[k]]
                k += 1
                break
        if k == len(a):
            break
    require(all(not any(r) for r in a[k:]), "Row lattice reduction failed")
    return a[:k]


def ldl(q: list[list[int]]) -> tuple[list[list[F]], list[F]]:
    n = len(q)
    lower = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    diag: list[F] = []
    for i in range(n):
        d = F(q[i][i]) - sum(lower[i][j] ** 2 * diag[j] for j in range(i))
        require(d > 0, "Not positive definite")
        diag.append(d)
        for k in range(i + 1, n):
            lower[k][i] = (F(q[k][i]) - sum(lower[k][j] * lower[i][j] * diag[j] for j in range(i))) / d
    return lower, diag


def lll(rows: list[list[int]], q: list[list[int]], delta: F = F(99, 100)) -> list[list[int]]:
    a = [r[:] for r in rows]
    k = 1
    while k < len(a):
        lower, diag = ldl(gram(q, a))
        for j in range(k - 1, -1, -1):
            mu = math.floor(lower[k][j] + F(1, 2))
            if mu:
                a[k] = [x - mu * y for x, y in zip(a[k], a[j])]
                lower, diag = ldl(gram(q, a))
        if diag[k] >= (delta - lower[k][k - 1] ** 2) * diag[k - 1]:
            k += 1
        else:
            a[k], a[k - 1] = a[k - 1], a[k]
            k = max(k - 1, 1)
    return a


def lll_basis(q: list[list[int]]) -> tuple[list[list[int]], list[list[int]]]:
    rows = lll(ident(len(q)), q)
    require(abs(det(rows)) == 1, "LLL unimodular check failed")
    return tr(rows), gram(q, rows)


def enumerate_norm(q: list[list[int]], bound: int, residue: list[int] | None = None):
    """Exact integer-scaled LDL Fincke-Pohst enumerator."""
    lower, diag = ldl(q)
    n = len(q)
    den = [math.lcm(*(lower[j][i].denominator for j in range(i, n))) for i in range(n)]
    coeff = [[int(lower[j][i] * den[i]) for j in range(n)] for i in range(n)]
    weights = [diag[i] / (den[i] ** 2) for i in range(n)]
    scale = math.lcm(*(x.denominator for x in weights))
    w_int = [int(x * scale) for x in weights]
    v = [0] * n

    def visit(i: int, remaining: int):
        if i < 0:
            yield tuple(v), bound - remaining // scale
            return
        offset = sum(coeff[i][j] * v[j] for j in range(i + 1, n))
        radius = math.isqrt(remaining // w_int[i])
        lo = -((-(-radius - offset)) // den[i])
        hi = (radius - offset) // den[i]
        step = 1
        if residue is not None:
            lo += (residue[i] - lo) % 4
            step = 4
        for x in range(lo, hi + 1, step):
            v[i] = x
            cost = w_int[i] * (den[i] * x + offset) ** 2
            yield from visit(i - 1, remaining - cost)

    yield from visit(n - 1, bound * scale)


# ---------------------------------------------------------------------------
# Ring R_tilde_5 & F_2 tangent-space helpers (blind-safe)
# ---------------------------------------------------------------------------

def ring_shift(n: int) -> list[list[int]]:
    return [[int(i // (n // 2) == j // (n // 2) and (i - j) % (n // 2) == 1) for j in range(n)] for i in range(n)]


def unpack(v: int, n: int) -> list[list[int]]:
    return [[(v >> (i * n + j)) & 1 for j in range(n)] for i in range(n)]


def pack(a: list[list[int]]) -> int:
    return sum((x % 2) << i for i, x in enumerate(sum(a, [])))


def span(basis: list[int]) -> list[int]:
    out = [0]
    for v in basis:
        out += [x ^ v for x in out]
    return out


def nullspace(rows: list[int], n: int) -> list[int]:
    piv: dict[int, int] = {}
    for r in rows:
        while r:
            j = r.bit_length() - 1
            if j not in piv:
                piv[j] = r
                break
            r ^= piv[j]
    out: list[int] = []
    for j in range(n):
        if j in piv:
            continue
        v = 1 << j
        for k in sorted(piv):
            if (piv[k] & v).bit_count() % 2:
                v ^= 1 << k
        out.append(v)
    require(all(((v & r).bit_count() % 2) == 0 for v in out for r in rows), "F2 nullspace residual")
    return out


def constraints(columns: list[int]) -> list[int]:
    bits = max(columns, default=0).bit_length()
    return [sum(((col >> j) & 1) << i for i, col in enumerate(columns)) for j in range(bits)]


def tangent_p5(q_mod4: list[list[int]]) -> list[int]:
    """Compute first-layer scalar-trace tangent space G_1 over F_2 from Q mod 4 only."""
    n = len(q_mod4)
    # Invert Q mod 2 to obtain diagonal of Q^{-1} mod 2.
    aug = [sum((q_mod4[i][j] % 2) << j for j in range(n)) | (1 << (n + i)) for i in range(n)]
    for j in range(n):
        k = next(i for i in range(j, n) if (aug[i] >> j) & 1)
        aug[j], aug[k] = aug[k], aug[j]
        for i in range(n):
            if i != j and ((aug[i] >> j) & 1):
                aug[i] ^= aug[j]
    diagonal = [(aug[i] >> (n + i)) & 1 for i in range(n)]
    shift = ring_shift(n)
    columns: list[int] = []
    for k in range(n * n):
        e = unpack(1 << k, n)
        qe = mm(q_mod4, e)
        vals = sum(add(tr(qe), qe), [])
        vals += sum(add(mm(e, shift), mm(shift, e), -1), [])
        ev = mv(qe, diagonal)
        vals += [qe[i][i] + ev[i] for i in range(n)]
        # Scalar trace over R_tilde_5: coefficients t = 1, 2, 3, 4 vanish mod 2.
        vals += [e[t][0] + e[n // 2 + t][n // 2] for t in range(1, n // 2)]
        columns.append(sum((x % 2) << i for i, x in enumerate(vals)))
    return nullspace(constraints(columns), n * n)


# ---------------------------------------------------------------------------
# Fast exact coset Gaussian preparation in float64 (blind-safe)
# ---------------------------------------------------------------------------

def prepare_coset_gaussian_p5(
    q: list[list[int]], sigma: float, bound: int
) -> tuple[np.ndarray, list[list[int]], list[list[int]], int, bool]:
    """
    Prepare the exact normalized coset Gaussian state |psi_Q> in R^{4^10} (float64)
    from public Q only, via exact-integer LLL preconditioning + exact shell weights.
    """
    n = len(q)
    w, qr = lll_basis(q)
    is_identity_qr = qr == ident(n)

    if is_identity_qr:
        # Exact coordinate-factorized DP over Z^10 with ||v||^2 <= bound.
        # Mathematically identical to enumerating every v in Z^10 with ||v||^2 <= bound
        # and summing exp(-pi ||v||^2 / sigma^2) per mod-4 residue, but O(bound * 4^10)
        # instead of iterating ~2e7 points in Python.
        r_max = math.isqrt(bound)
        # For each coordinate residue r in {0,1,2,3}, compute 1D shell polynomial up to bound.
        poly_1d = np.zeros((4, bound + 1), dtype=np.float64)
        for x in range(-r_max, r_max + 1):
            poly_1d[x % 4, x * x] += 1.0
        # Weight by exp(-pi * k / sigma^2) directly (multiplicative across orthogonal coords!).
        weights_1d = np.array(
            [
                sum(poly_1d[r, k] * math.exp(-math.pi * k / (sigma * sigma)) for k in range(bound + 1))
                for r in range(4)
            ],
            dtype=np.float64,
        )
        # Exact truncated ball sum via 10D polynomial convolution would restrict ||v||^2 <= bound;
        # we compute the EXACT ball-truncated counts for ||v||^2 <= bound by keeping the norm degree!
        # Wait: 4^10 * (bound + 1) is only 1M * 25 -> instead, do 5D + 5D meet-in-the-middle!
        # 4^5 = 1024, so (1024, bound+1) is tiny (25 KB)!
        half = n // 2
        dp_half = np.zeros((4**half, bound + 1), dtype=np.float64)
        dp_half[0, 0] = 1.0
        for coord in range(half):
            nxt = np.zeros_like(dp_half)
            shift_bits = 2 * coord
            for r in range(4):
                nz = np.nonzero(poly_1d[r])[0]
                for k in nz:
                    cnt = poly_1d[r, k]
                    # For states where coord bits are currently 0, set them to r.
                    # Since coord increases 0..half-1, existing indices are < 4^coord.
                    lim = 4**coord
                    idx_dst = np.arange(lim) | (r << shift_bits)
                    nxt[idx_dst, k:] += dp_half[:lim, : bound + 1 - k] * cnt
            dp_half = nxt

        # Precompute exact Gaussian factor vector exp(-pi * k / sigma^2) for k = 0..bound.
        factors = np.exp(-math.pi * np.arange(bound + 1, dtype=np.float64) / (sigma * sigma))
        # Exact total enumerated lattice vector count with ||v||^2 <= bound:
        counts_per_norm_half = dp_half.sum(axis=0)  # shape (bound+1,)
        total_vectors = int(
            round(
                sum(
                    counts_per_norm_half[k1] * counts_per_norm_half[: bound + 1 - k1].sum()
                    for k1 in range(bound + 1)
                )
            )
        )
        # For each (res_lo, res_hi), amplitude is sum_{k1 + k2 <= bound} dp_half[res_lo, k1] * dp_half[res_hi, k2] * factors[k1 + k2]
        # Notice: let suffix[res_hi, k1] = sum_{k2=0}^{bound-k1} dp_half[res_hi, k2] * factors[k1 + k2].
        # Then amp_qr[res_lo, res_hi] = (dp_half @ suffix.T)[res_lo, res_hi] — ONE 1024x25 @ 25x1024 matmul!
        suffix = np.zeros((4**half, bound + 1), dtype=np.float64)
        for k1 in range(bound + 1):
            suffix[:, k1] = dp_half[:, : bound + 1 - k1] @ factors[k1 : bound + 1]
        amp_qr_2d = dp_half @ suffix.T  # shape (1024, 1024), indexed [res_lo, res_hi]
        # Flatten so index = res_lo | (res_hi << 10)
        amp_qr = amp_qr_2d.T.reshape(-1)  # Wait: check indexing carefully!
        # If index = res_lo + 1024 * res_hi, then row is res_hi, col is res_lo -> amp_qr_2d.T[res_hi, res_lo] = amp_qr_2d[res_lo, res_hi]. Correct!
    else:
        # General fallback: exact integer-scaled Fincke-Pohst enumeration over arbitrary SPD Q_r.
        amp_qr = np.zeros(4**n, dtype=np.float64)
        factors = [math.exp(-math.pi * j / (sigma * sigma)) for j in range(bound + 1)]
        total_vectors = 0
        for v, norm_sq in enumerate_norm(qr, bound):
            idx = sum((x % 4) << (2 * i) for i, x in enumerate(v))
            amp_qr[idx] += factors[norm_sq]
            total_vectors += 1

    # Transport coset amplitudes from LLL-reduced coordinates to public Q coordinates: x = W v (mod 4).
    # Vectorized over all 4^10 = 1,048,576 residues in ~0.05s!
    all_idx = np.arange(4**n, dtype=np.int32)
    v_coords = np.empty((n, 4**n), dtype=np.int32)
    for i in range(n):
        v_coords[i] = (all_idx >> (2 * i)) & 3
    w_mod4 = np.array(mod(w, 4), dtype=np.int32)
    x_coords = (w_mod4 @ v_coords) & 3
    dst_idx = np.zeros(4**n, dtype=np.int32)
    for i in range(n):
        dst_idx |= x_coords[i] << (2 * i)

    psi = np.zeros(4**n, dtype=np.float64)
    psi[dst_idx] = amp_qr
    norm_l2 = math.sqrt(float(np.sum(psi * psi, dtype=np.float64)))
    require(norm_l2 > 0.0, "Zero state norm")
    psi /= norm_l2
    return psi, w, qr, total_vectors, is_identity_qr


# ---------------------------------------------------------------------------
# Full 2^28-amplitude bipartite quantum statevector simulation (blind-safe)
# ---------------------------------------------------------------------------

def qft_experiment_p5(psi: np.ndarray, basis: list[int], n: int) -> tuple[dict, list[int]]:
    """
    Construct the FULL bipartite statevector of size |G_1| * 4^10 = 256 * 1,048,576
    = 268,435,456 float64 amplitudes, run the exact 8-qubit FWHT across the group
    register, and extract the hidden subgroup H = (H^perp)^perp.
    """
    elements = span(basis)
    order = len(elements)
    size = int(psi.shape[0])
    require(order == 256 and size == 1048576, "Expected 256 x 1,048,576 bipartite register")

    # Precompute parity index (low bits of each mod-4 coordinate) for all 4^10 states.
    all_a = np.arange(size, dtype=np.int32)
    parity = np.zeros(size, dtype=np.int32)
    for j in range(n):
        parity |= ((all_a >> (2 * j)) & 1) << j

    # Precompute low-bit encoding for r in {0..2^n - 1}.
    all_r = np.arange(1 << n, dtype=np.int32)
    low = np.zeros(1 << n, dtype=np.int32)
    for j in range(n):
        low |= ((all_r >> j) & 1) << (2 * j)

    # Allocate full bipartite statevector: 256 * 1,048,576 float64 = 2.147 GB.
    state = np.empty((order, size), dtype=np.float64)
    overlaps = np.empty(order, dtype=np.float64)
    inv_sqrt_order = 1.0 / math.sqrt(order)

    # Precompute bit-vectors of r for fast matrix-vector mod 2.
    r_bits = np.array([(all_r >> j) & 1 for j in range(n)], dtype=np.int32)  # (n, 1024)

    for idx_u, elem in enumerate(elements):
        mat = np.array(unpack(elem, n), dtype=np.int32)
        er = (mat @ r_bits) & 1  # (n, 1024)
        er_idx = np.zeros(1 << n, dtype=np.int32)
        for i in range(n):
            er_idx |= er[i] << i
        shifts = (low[er_idx] << 1)  # high-bit XOR mask for each parity class r
        shifted_psi = psi[all_a ^ shifts[parity]]
        overlaps[idx_u] = float(np.sum(psi * shifted_psi, dtype=np.float64))
        state[idx_u] = shifted_psi * inv_sqrt_order

    # Theoretical marginal probabilities via Walsh-Hadamard of overlaps.
    ov_fwht = overlaps.copy()
    step = 1
    while step < order:
        for start in range(0, order, 2 * step):
            a_slice = ov_fwht[start : start + step].copy()
            b_slice = ov_fwht[start + step : start + 2 * step]
            ov_fwht[start : start + step] = a_slice + b_slice
            ov_fwht[start + step : start + 2 * step] = a_slice - b_slice
        step *= 2
    p_overlap = ov_fwht / order

    # Exact in-place 8-qubit Walsh-Hadamard transform (FWHT) over the FULL 2^28 bipartite statevector!
    step = 1
    while step < order:
        for start in range(0, order, 2 * step):
            for j in range(start, start + step):
                left = state[j]
                right = state[j + step]
                tmp = left + right
                np.subtract(left, right, out=right)
                left[:] = tmp
        step *= 2

    # Marginal measurement probabilities P_bipartite(chi) = (1 / |G_1|) * ||state[chi]||_2^2.
    # Row-wise np.sum uses pairwise summation (~1e-15 accuracy) without allocating a 2 GB temp.
    p_bipartite = np.array([float(np.sum(row * row)) / order for row in state], dtype=np.float64)
    del state  # release ~2.15 GB immediately

    bipartite_max_err = float(np.max(np.abs(p_overlap - p_bipartite)))
    require(bipartite_max_err < 1e-14, f"Blind bipartite QFT mismatch: {bipartite_max_err}")

    support = [int(i) for i, p_val in enumerate(p_bipartite) if p_val > 1e-9]
    kernel = [u for u in range(order) if all(((u & chi).bit_count() % 2) == 0 for chi in support)]
    require(all(abs(float(overlaps[u]) - 1.0) < 1e-12 for u in kernel), "Kernel overlap not unity")
    nonunit = float(max(overlaps[u] for u in range(order) if u not in kernel))
    require(nonunit < 0.9, f"Non-unit overlap gap too small: {nonunit}")

    return (
        dict(
            group_order=order,
            group_dimension=len(basis),
            amplitude_count=order * size,
            state_dimension=size,
            bipartite_max_err=bipartite_max_err,
            H=kernel,
            H_order=len(kernel),
            H_perp_order=len(support),
            max_nonunit_overlap=nonunit,
            min_nonunit_overlap=float(min(overlaps[u] for u in range(order) if u not in kernel)),
            min_kernel_overlap=float(min(overlaps[u] for u in kernel)),
            p_overlap_list=[float(x) for x in p_overlap],
            p_bipartite_list=[float(x) for x in p_bipartite],
        ),
        elements,
    )


# ---------------------------------------------------------------------------
# Blind equivariant lift & eigenspace splitting (blind-safe)
# ---------------------------------------------------------------------------

def lift_p5(q, h4, w, qr):
    """Enumerate reduced unit columns, then verify public columns 0 and p exactly.

    For Q_r=I, every integral isometry is a signed permutation. Conjugating
    h4 into reduced coordinates makes each column's norm-one lift unique mod 4.
    This avoids enumerating an enormous public-coordinate norm shell.
    """
    n = len(q)
    wi = inverse(w)
    residue = mod(mm(mm(wi, h4), w), 4)
    require(qr == ident(n), "Unit-column lift requires identity reduced Gram")
    roots = [list(v) for v, k in enumerate_norm(qr, 1) if k == 1]
    cols = []
    for j in range(n):
        matches = [v for v in roots if [x % 4 for x in v] == [residue[i][j] for i in range(n)]]
        require(len(matches) == 1, "Reduced column lift not unique")
        cols.append(matches[0])
    cand = mm(mm(w, tr(cols)), wi)
    shift = ring_shift(n)
    require(mod(cand, 4) == h4, "Lift residue mismatch")
    require(mm(cand, cand) == ident(n), "Lift is not an involution")
    require(mm(cand, shift) == mm(shift, cand), "Lift equivariance failed")
    require(mm(mm(tr(cand), q), cand) == q, "Lift Gram mismatch")
    for j in (0, n // 2):
        v = [cand[i][j] for i in range(n)]
        require(sum(x*y for x,y in zip(v, mv(q,v))) == q[j][j], "Public column norm mismatch")
    return cand


def split_lattice_p5(q: list[list[int]], h: list[list[int]]) -> dict:
    """Split Q into two rank-5 orthogonal eigenspaces and recover secret basis B_rec."""
    n = len(q)
    shift = ring_shift(n)
    pieces = []
    projections = []
    rows_all: list[list[int]] = []
    for sign in (-1, 1):
        numer = add(ident(n), h, sign)
        require(all(x % 2 == 0 for r in numer for x in r), "Nonintegral projector")
        proj = [[x // 2 for x in r] for r in numer]
        require(mm(proj, proj) == proj, "Idempotent projector failed")
        rows = lll(lattice_basis(tr(proj)), q)
        require(len(rows) == n // 2, "Expected rank-5 eigenspace")
        require(all(mv(proj, v) == v for v in rows), "Projector image check failed")
        small = list(enumerate_norm(gram(q, rows), 1))
        roots = [mv(tr(rows), list(v)) for v, norm_sq in small if norm_sq == 1]
        v0 = min(roots)
        orbit_rows = []
        cur = v0
        for _ in range(n // 2):
            orbit_rows.append(cur)
            cur = mv(shift, cur)
        require(
            sorted(roots) == sorted(orbit_rows + [[-x for x in v] for v in orbit_rows]),
            "Expected 10 unit X-orbit roots per eigenspace",
        )
        block_gram = gram(q, orbit_rows)
        require(block_gram == ident(n // 2), "Eigenspace block not orthonormal")
        pieces.append(dict(rank=n // 2, determinant=det(block_gram), norm1_count=len(roots)))
        projections.append(proj)
        rows_all.extend(orbit_rows)

    cross = mm(mm(tr(projections[0]), q), projections[1])
    require(not any(sum(cross, [])), "Eigenspaces not Q-orthogonal")
    require(abs(det(rows_all)) == 1, "Combined basis not unimodular")
    b_rec = inverse(tr(rows_all))
    require(mm(tr(b_rec), b_rec) == q, "Recovered Gram mismatch")
    return dict(components=pieces, B_rec=b_rec, unimodular=True)


def solve_p5_from_public_Q(Q: list[list[int]], sigma: float = 1.6, bound: int = 40) -> dict:
    """
    STRICTLY BLIND SOLVER: receives ONLY the public 10x10 Gram matrix Q.
    Zero access to any secret basis, secret involution, or key-generation state.
    """
    t0 = time.perf_counter()
    n = len(Q)
    require(n == 10, "Expected m = 2p = 10")
    shift = ring_shift(n)
    require(gram(Q, tr(shift)) == Q and det(Q) == 1, "Public Gram failed R_tilde_5 unimodular check")

    t_prep0 = time.perf_counter()
    psi, w, qr, enum_count, qr_is_id = prepare_coset_gaussian_p5(Q, sigma, bound)
    t_prep = time.perf_counter() - t_prep0

    g1 = tangent_p5(mod(Q, 4))
    require(len(g1) == 8, f"Expected dim(G_1)=8 for p=5, got {len(g1)}")
    for elem in span(g1):
        mat = add(ident(n), [[2 * x for x in r] for r in unpack(elem, n)])
        require(mod(gram(Q, tr(mat)), 4) == mod(Q, 4), "G_1 element failed mod-4 isometry")

    t_qft0 = time.perf_counter()
    qft_res, elements = qft_experiment_p5(psi, g1, n)
    t_qft = time.perf_counter() - t_qft0

    central = {0, pack(ident(n))}
    noncentral = [u for u in qft_res["H"] if elements[u] not in central]
    require(len(qft_res["H"]) == 4 and len(noncentral) == 2, "Expected |H|=4 with 2 noncentral involutions")
    require(qft_res["H_perp_order"] == 64, "Expected |H^perp| = 256/4 = 64")

    u_split = noncentral[0]
    annihilation_max = max(
        abs(p_val)
        for chi, p_val in enumerate(qft_res["p_bipartite_list"])
        if ((chi & u_split).bit_count() % 2) == 1
    )
    require(annihilation_max < 1e-12, f"Split character annihilation failed: {annihilation_max}")

    h4 = mod(add(ident(n), [[2 * x for x in r] for r in unpack(elements[u_split], n)]), 4)
    t_lift0 = time.perf_counter()
    h_mod = lift_p5(Q, h4, w, qr)
    split_res = split_lattice_p5(Q, h_mod)
    t_lift = time.perf_counter() - t_lift0

    # Analytic Gaussian squared-tail bound on omitted ||v||^2 >= bound + 1 shells in Z^10:
    # Shell count for norm k is bounded by (2 sqrt(k) + 1)^10 <= 3^10 * k^5 = 59049 * k^5.
    k0 = bound + 1
    ratio = math.exp(-math.pi / (sigma * sigma)) * ((k0 + 1) / k0) ** 5
    require(ratio < 1.0, "Tail geometric ratio >= 1")
    tail_l1 = 59049 * (k0**5) * math.exp(-math.pi * k0 / (sigma * sigma)) / (1.0 - ratio)
    tail_sq_bound = tail_l1 * tail_l1
    require(tail_sq_bound < 1e-16, f"Gaussian squared-tail bound too large: {tail_sq_bound}")

    t_total = time.perf_counter() - t0
    return dict(
        p=5,
        m=10,
        sigma=sigma,
        cutoff_squared=bound,
        determinant=det(Q),
        qr_is_identity=qr_is_id,
        enumerated_vectors=enum_count,
        state_dimension=qft_res["state_dimension"],
        tangent_dimension=len(g1),
        group_order=qft_res["group_order"],
        amplitude_count=qft_res["amplitude_count"],
        bipartite_max_err=qft_res["bipartite_max_err"],
        H_order=qft_res["H_order"],
        H_perp_order=qft_res["H_perp_order"],
        noncentral_mod4_period_count=len(noncentral),
        min_kernel_overlap=qft_res["min_kernel_overlap"],
        max_nonunit_overlap=qft_res["max_nonunit_overlap"],
        min_nonunit_overlap=qft_res["min_nonunit_overlap"],
        annihilation_max=annihilation_max,
        tail_squared_norm_bound=tail_sq_bound,
        h_mod=h_mod,
        B_rec=split_res["B_rec"],
        components=split_res["components"],
        timings_sec=dict(
            state_prep=round(t_prep, 3),
            bipartite_qft=round(t_qft, 3),
            lift_and_split=round(t_lift, 3),
            total=round(t_total, 3),
        ),
        status="BLIND_RECOVERY",
    )


# ---------------------------------------------------------------------------
# AST Blindness Audit (verifies solve_p5_from_public_Q has zero secret refs)
# ---------------------------------------------------------------------------

def audit_blindness(source_path: Path, entry="solve_p5_from_public_Q") -> dict:
    tree = ast.parse(source_path.read_text(encoding="utf-8"))
    require(not any(isinstance(x, ast.Assert) for x in ast.walk(tree)), "Bare assert found")
    funcs = {x.name: x for x in tree.body if isinstance(x, ast.FunctionDef)}
    banned = {"B", "B_inv", "B_secret", "h_true", "generate_secret_p5_instance",
              "generate_secret_instance", "verify_recovery_against_secret", "verify_secret",
              "run_negative_controls", "regular", "main", "np.random"}
    dangerous = {"globals", "locals", "eval", "exec", "compile", "getattr", "__import__", "open", "vars"}
    pending = [entry]
    visited = set()
    require([a.arg for a in funcs[entry].args.args] == ["Q", "sigma", "bound"], "Blind entry signature")
    while pending:
        name = pending.pop()
        if name in visited:
            continue
        visited.add(name)
        for x in ast.walk(funcs[name]):
            require(not isinstance(x, (ast.Global, ast.Nonlocal, ast.Import, ast.ImportFrom)), "Dynamic scope")
            if isinstance(x, ast.arg):
                require(x.arg not in banned, "Banned parameter")
            if isinstance(x, ast.Name):
                require(x.id not in banned | dangerous, "Banned reference: " + x.id)
                if x.id in funcs:
                    pending.append(x.id)
            if isinstance(x, ast.Attribute):
                require(x.attr not in {"random", "load", "read_text", "read_bytes"}, "Hidden input")
    return dict(entry=entry, audited_functions=sorted(visited), secret_references=0, bare_asserts=0)


# ---------------------------------------------------------------------------
# Secret Key Generation, Post-Hoc Verification & Negative Controls (OUTSIDE blind solver)
# ---------------------------------------------------------------------------

def regular(coeffs: list[int]) -> list[list[int]]:
    p = len(coeffs)
    return [[coeffs[(i - j) % p] for j in range(p)] for i in range(p)]


def blocks(a: list[list[int]], b: list[list[int]], c: list[list[int]], d: list[list[int]]) -> list[list[int]]:
    return [x + y for x, y in zip(a, b)] + [x + y for x, y in zip(c, d)]


def generate_secret_p5_instance() -> tuple[list[list[int]], list[list[int]], list[list[int]], list[list[int]]]:
    """Build a nontrivial dense SL_2(R_tilde_5) secret key B and public Gram Q = B^T B."""
    I5 = ident(5)
    Z5 = [[0] * 5 for _ in range(5)]
    # Product of two alternating ring shears -> dense in all 4 blocks, det_{R_tilde_5}(B) = 1.
    a_poly = [1, -1, 1, 0, 0]
    b_poly = [2, 1, 0, -1, 0]
    S1 = blocks(I5, regular(a_poly), Z5, I5)
    S2 = blocks(I5, Z5, regular(b_poly), I5)
    B_secret = mm(S1, S2)
    B_inv = inverse(B_secret)
    Q = mm(tr(B_secret), B_secret)
    # Verify symplectic identity Q J_sym Q^T = J_sym (Theorem 7) with conjugation C.
    C5 = [[int((i + j) % 5 == 0) for j in range(5)] for i in range(5)]
    J_sym = blocks(Z5, C5, [[-x for x in r] for r in C5], Z5)
    require(mm(mm(Q, J_sym), tr(Q)) == J_sym, "Secret Q failed symplectic identity")
    require(det(B_secret) == 1 and det(Q) == 1, "Secret determinant failed")
    h_true = mm(mm(B_inv, blocks([[-x for x in r] for r in I5], Z5, Z5, I5)), B_secret)
    return Q, B_secret, B_inv, h_true


def verify_recovery_against_secret(
    B_rec: list[list[int]], h_mod: list[list[int]], B_inv: list[list[int]], h_true: list[list[int]]
) -> dict:
    """Verify B_rec * B_secret^{-1} is a signed cyclic associate (up to block swap)."""
    assoc = mm(B_rec, B_inv)
    b00 = [r[:5] for r in assoc[:5]]
    b01 = [r[5:] for r in assoc[:5]]
    b10 = [r[:5] for r in assoc[5:]]
    b11 = [r[5:] for r in assoc[5:]]

    def is_signed_shift(blk: list[list[int]]) -> bool:
        col0 = [blk[i][0] for i in range(5)]
        return sum(abs(x) for x in col0) == 1 and regular(col0) == blk

    def is_zero(blk: list[list[int]]) -> bool:
        return all(x == 0 for r in blk for x in r)

    diag_match = is_signed_shift(b00) and is_signed_shift(b11) and is_zero(b01) and is_zero(b10)
    swap_match = is_signed_shift(b01) and is_signed_shift(b10) and is_zero(b00) and is_zero(b11)
    require(diag_match or swap_match, "Recovered B is not a signed cyclic associate of B_secret")
    h_match = (h_mod == h_true) or (h_mod == [[-x for x in r] for r in h_true])
    require(h_match, "Recovered involution h_mod != +- h_true")
    return dict(
        exact_associate_recovery=True,
        block_swapped=swap_match,
        involution_matches_up_to_sign=h_match,
    )


def run_negative_controls(Q: list[list[int]], B_secret: list[list[int]]) -> dict:
    """Confirm non-symplectic SPD perturbation and non-unitary ring unit fail symplectic check."""
    I5 = ident(5)
    Z5 = [[0] * 5 for _ in range(5)]
    C5 = [[int((i + j) % 5 == 0) for j in range(5)] for i in range(5)]
    J_sym = blocks(Z5, C5, [[-x for x in r] for r in C5], Z5)

    # Control 1: SPD diagonal perturbation breaks det=1 and symplectic identity.
    Q_bad = [r[:] for r in Q]
    for i in range(5, 10):
        Q_bad[i][i] += 1
    det_bad = det(Q_bad)
    symp_bad = mm(mm(Q_bad, J_sym), tr(Q_bad)) == J_sym
    require(det_bad != 1 and not symp_bad, "SPD perturbation control failed")

    # Control 2: Non-unitary ring unit u = 1 - X + X^2 in R_tilde_5^* (det_Z(U) = 1, U^T U != I).
    u_poly = [1, -1, 1, 0, 0]
    U = regular(u_poly)
    require(det(U) == 1 and mm(tr(U), U) != I5, "Non-unitary unit check failed")
    BU = mm(blocks(U, Z5, Z5, I5), B_secret)
    QU = mm(tr(BU), BU)
    symp_unit = mm(mm(QU, J_sym), tr(QU)) == J_sym
    require(det(QU) == 1 and not symp_unit, "Non-unitary unit symplectic failure control failed")

    return dict(
        spd_perturbation=dict(det_Q_bad=det_bad, symplectic=symp_bad, rejected=True),
        nonunitary_ring_unit=dict(u=u_poly, det_Q_U=det(QU), symplectic=symp_unit, rejected=True),
    )


# ---------------------------------------------------------------------------
# p7 preparation, float64 overlap reference, and fused GPU FWHT (blind-safe)
# ---------------------------------------------------------------------------

def fwht_rows(values: np.ndarray) -> np.ndarray:
    out = values.copy()
    width = out.shape[-1]
    step = 1
    while step < width:
        view = out.reshape(-1, width // (2 * step), 2, step)
        left = view[:, :, 0, :].copy()
        right = view[:, :, 1, :].copy()
        view[:, :, 0, :] = left + right
        view[:, :, 1, :] = left - right
        step *= 2
    return out


def prepare_coset_gaussian_p7(q, sigma, bound):
    n = len(q)
    w, qr = lll_basis(q)
    require(abs(det(w)) == 1 and mm(mm(tr(w), q), w) == qr, "Exact LLL verification")
    half_size = 4**7
    factors = np.exp(-math.pi * np.arange(bound + 1) / sigma**2)
    count = 0
    if qr == ident(n):
        dp_half = np.zeros((half_size, bound + 1), dtype=np.float64)
        dp_half[0, 0] = 1
        for coord in range(7):
            nxt = np.zeros_like(dp_half)
            lim = 4**coord
            for x in range(-math.isqrt(bound), math.isqrt(bound) + 1):
                k = x*x
                dst = np.arange(lim) | ((x % 4) << (2*coord))
                nxt[dst, k:] += dp_half[:lim, :bound + 1-k]
            dp_half = nxt
        require(np.max(dp_half) < 2**53, "Shell counts exceed exact float64 integer range")
        suffix = np.zeros_like(dp_half)
        for k in range(bound + 1):
            suffix[:, k] = dp_half[:, :bound+1-k] @ factors[k:]
        counts = [int(x) for x in dp_half.sum(axis=0)]
        count = sum(counts[k]*sum(counts[:bound+1-k]) for k in range(bound+1))
        t0 = time.perf_counter()
        amp = dp_half @ suffix.T
        matmul_sec = time.perf_counter()-t0
        # Canonical index = res_lo | (res_hi << 14), so transpose before C-order flatten.
        amp = amp.T.reshape(-1)
    else:
        amp = np.zeros(4**n, dtype=np.float64)
        for v, k in enumerate_norm(qr, bound):
            idx = sum((x % 4) << (2*i) for i, x in enumerate(v))
            amp[idx] += factors[k]
            count += 1
        matmul_sec = None
    psi = np.empty((1 << n, 1 << n), dtype=np.float64)
    flat = psi.reshape(-1)
    wm = np.asarray(mod(w, 4), dtype=np.int64)
    # Chunk transport to avoid allocating two 14 x 2^28 coordinate arrays.
    for start in range(0, amp.size, 1 << 18):
        idx = np.arange(start, min(start + (1 << 18), amp.size), dtype=np.int64)
        coords = np.array([(idx >> (2*j)) & 3 for j in range(n)])
        x = (wm @ coords) & 3
        r = np.zeros(idx.size, dtype=np.int64)
        t = np.zeros_like(r)
        for j in range(n):
            r |= (x[j] & 1) << j
            t |= (x[j] >> 1) << j
        flat[(r << n) | t] = amp[start:start+idx.size]
    del amp
    norm = math.sqrt(math.fsum(float(np.sum(row * row, dtype=np.float64)) for row in psi))
    require(norm > 0, "Zero Gaussian norm")
    psi /= norm
    norm_after = math.sqrt(math.fsum(float(np.sum(row * row, dtype=np.float64)) for row in psi))
    require(abs(norm_after - 1.0) < 1e-14, f"State normalization failed: {norm_after}")
    return psi, w, qr, count, matmul_sec


def parity_shifts(basis, n):
    elements = span(basis)
    r = np.arange(1 << n, dtype=np.int32)
    bits = np.array([(r >> j) & 1 for j in range(n)])
    shifts = np.empty((1 << n, len(elements)), dtype=np.int32)
    for u, elem in enumerate(elements):
        er = (np.asarray(unpack(elem, n), dtype=np.int32) @ bits) & 1
        shifts[:, u] = sum(er[j] << j for j in range(n))
    return shifts, elements


def overlap_reference(psi, shifts):
    # XOR autocorrelation by Wiener-Khinchin; mathematically the full float64
    # sum psi[r,t] * psi[r,t ^ E_u r], with no float32 GPU dependence.
    overlaps = np.zeros(shifts.shape[1], dtype=np.float64)
    for start in range(0, psi.shape[0], 32):
        rows = psi[start:start+32]
        transformed = fwht_rows(rows)
        correlation = fwht_rows(transformed*transformed) / psi.shape[1]
        selected = np.take_along_axis(correlation, shifts[start:start+32], axis=1)
        overlaps += selected.sum(axis=0, dtype=np.float64)
    require(abs(overlaps[0]-1) < 1e-12, "Identity overlap failed")
    return overlaps, fwht_rows(overlaps) / shifts.shape[1]


METAL_SOURCE = r'''
    uint lane = thread_position_in_threadgroup.x;
    uint coset = threadgroup_position_in_grid.x;
    uint rr = coset / 16384;
    uint t = coset % 16384;
    threadgroup float buf[2048];
    for (uint u = lane; u < 2048; u += 256) {
        buf[u] = psi[rr * 16384 + (t ^ shifts[rr * 2048 + u])] / sqrt(2048.0f);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint step = 1; step < 2048; step *= 2) {
        for (uint pair = lane; pair < 1024; pair += 256) {
            uint a = (pair / step) * (2 * step) + pair % step;
            float left = buf[a];
            float right = buf[a + step];
            buf[a] = left + right;
            buf[a + step] = left - right;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    uint bucket = rr * 16 + (t & 15);
    for (uint u = lane; u < 2048; u += 256) {
        atomic_fetch_add_explicit(&partial[bucket * 2048 + u], buf[u]*buf[u], memory_order_relaxed);
    }
'''

CUDA_SOURCE = r'''
#include <torch/extension.h>
#include <cuda_runtime.h>
__global__ void fused(const float* psi, const int* shifts, float* partial) {
    unsigned lane=threadIdx.x, rr=blockIdx.x/16384, t=blockIdx.x%16384;
    unsigned bucket=rr*16+(t&15);
    __shared__ float buf[2048];
    for(unsigned u=lane; u<2048; u+=256)
        buf[u]=psi[rr*16384+(t^shifts[rr*2048+u])]/sqrtf(2048.0f);
    __syncthreads();
    for(unsigned step=1; step<2048; step*=2) {
        for(unsigned pair=lane; pair<1024; pair+=256) {
            unsigned a=(pair/step)*(2*step)+pair%step;
            float left=buf[a], right=buf[a+step];
            buf[a]=left+right; buf[a+step]=left-right;
        }
        __syncthreads();
    }
    for(unsigned u=lane; u<2048; u+=256) atomicAdd(partial+bucket*2048+u, buf[u]*buf[u]);
}
torch::Tensor launch(torch::Tensor psi, torch::Tensor shifts) {
    auto partial=torch::zeros({4096,2048},psi.options());
    fused<<<256*16384,256>>>(psi.data_ptr<float>(),shifts.data_ptr<int>(),partial.data_ptr<float>());
    auto error=cudaDeviceSynchronize();
    TORCH_CHECK(error==cudaSuccess,"Fused CUDA launch failed");
    return partial;
}
'''


def gpu_probabilities(psi, shifts):
    require(GPU_BACKEND in {"metal", "cuda"}, "No accessible Metal or CUDA device")
    probability = np.zeros(2048, dtype=np.float64)
    dispatches = 0
    for start in range(0, 16384, 256):
        p = np.asarray(psi[start:start+256], dtype=np.float32)
        s = np.asarray(shifts[start:start+256], dtype=np.int32)
        if GPU_BACKEND == "metal":
            output = GPU_KERNEL(inputs=[mx.array(p), mx.array(s)],
                                grid=(256*16384*256, 1, 1), threadgroup=(256, 1, 1),
                                output_shapes=[(4096, 2048)], output_dtypes=[mx.float32], init_value=0)[0]
            mx.eval(output)
            partial = np.array(output)
        else:
            output = GPU_KERNEL.launch(torch.from_numpy(p).cuda(), torch.from_numpy(s).cuda())
            partial = output.cpu().numpy()
        probability += partial.sum(axis=0, dtype=np.float64) / 2048.0
        dispatches += 1
        print(f"  p7 GPU dispatch {dispatches}/64", flush=True)
    require(dispatches == 64, "Incomplete joint state traversal")
    return probability


def solve_p7_from_public_Q(Q, sigma=1.6, bound=52):
    t0 = time.perf_counter()
    require(len(Q) == 14, "Expected m=14")
    n = len(Q)
    shift = ring_shift(n)
    require(det(Q) == 1 and gram(Q, tr(shift)) == Q, "Public ring Gram check")
    require(mm(mm(Q, symplectic_form(7)), tr(Q)) == symplectic_form(7), "Public symplectic check")
    tail = gaussian_tail(n, sigma, bound)
    psi, w, qr, count, matmul_sec = prepare_coset_gaussian_p7(Q, sigma, bound)
    basis = tangent_p5(mod(Q, 4))
    require(len(basis) == 11, "Expected dim G_1=11")
    shifts, elements = parity_shifts(basis, n)
    overlaps, p_overlap = overlap_reference(psi, shifts)
    p_gpu = gpu_probabilities(psi, shifts)
    err = float(np.max(np.abs(p_gpu-p_overlap)))
    require(err < 5e-6, "GPU/reference marginal mismatch")
    require(abs(float(p_gpu.sum())-1) < 5e-5, "GPU marginal normalization failed")
    # Extract the group from the computed GPU support, independently of overlaps.
    support = np.flatnonzero(p_gpu > 1e-9).tolist()
    kernel = [u for u in range(2048) if all((u & chi).bit_count()%2 == 0 for chi in support)]
    require(len(kernel) == 4 and len(support) == 512, "Incorrect H or annihilator order")
    outside = float(max(p_gpu[chi] for chi in range(2048) if chi not in support))
    require(outside < 1e-6, "Probability outside annihilator")
    require(all(abs(overlaps[u]-1) < 1e-12 for u in kernel), "Kernel overlap mismatch")
    nonunit = [float(overlaps[u]) for u in range(2048) if u not in kernel]
    require(max(nonunit) < 0.9, "Non-unit overlap gap")
    noncentral = [u for u in kernel if elements[u] not in {0, pack(ident(n))}]
    require(len(noncentral) == 2, "Expected two noncentral periods")
    h4 = mod(add(ident(n), [[2*x for x in r] for r in unpack(elements[noncentral[0]], n)]), 4)
    h_mod = lift_p5(Q, h4, w, qr)
    split = split_lattice_p5(Q, h_mod)
    return dict(status="BLIND_RECOVERY", p=7, m=14, B_rec=split["B_rec"], h_mod=h_mod,
                components=split["components"], W=w, Q_r=qr, tail_squared_norm_bound=tail,
                enumerated_vectors=count, gaussian_matmul_sec=matmul_sec,
                state_dimension=2**28, amplitude_count=2**39, virtual_float64_bytes=2**42,
                gpu_backend=GPU_BACKEND, dispatches=64, group_dimension=11, group_order=2048,
                H=kernel, H_order=4, H_perp_order=512, bipartite_max_err=err,
                outside_H_perp_max=outside, min_nonunit_overlap=min(nonunit), max_nonunit_overlap=max(nonunit),
                p_overlap_list=p_overlap.tolist(), p_bipartite_list=p_gpu.tolist(),
                timings_sec=dict(total=time.perf_counter()-t0))


def gaussian_tail(n, sigma, bound):
    k0 = bound+1
    ratio = math.exp(-math.pi/sigma**2)*((k0+1)/k0)**(n//2)
    require(ratio < 1, "Invalid tail ratio")
    tail = (3**n*k0**(n//2)*math.exp(-math.pi*k0/sigma**2)/(1-ratio))**2
    require(tail < 1e-16, "Gaussian squared tail too large")
    return tail


def symplectic_form(p):
    zero = [[0]*p for _ in range(p)]
    conjugation = [[int((i+j)%p == 0) for j in range(p)] for i in range(p)]
    return [a+b for a,b in zip(zero, conjugation)] + [a+b for a,b in zip([[-x for x in r] for r in conjugation], zero)]


# ---------------------------------------------------------------------------
# Independent generation, external verification, backend preflight, reporting
# ---------------------------------------------------------------------------

def generate_secret_instance(p, seed):
    rng = np.random.default_rng(seed)
    B_secret = ident(2*p)
    zero = [[0]*p for _ in range(p)]
    polynomials = []
    for i in range(3):
        poly = rng.integers(-2, 3, size=p).tolist()
        while not any(poly):
            poly = rng.integers(-2, 3, size=p).tolist()
        polynomials.append(poly)
        shear = blocks(ident(p), regular(poly), zero, ident(p)) if i%2 == 0 else blocks(ident(p), zero, regular(poly), ident(p))
        B_secret = mm(B_secret, shear)
    Q = mm(tr(B_secret), B_secret)
    B_inv = inverse(B_secret)
    J_sym = symplectic_form(p)
    require(det(B_secret) == 1 and det(Q) == 1, "Secret determinant failed")
    require(mm(mm(Q, J_sym), tr(Q)) == J_sym, "Symplectic J_sym failed")
    h_true = mm(mm(B_inv, blocks([[-x for x in r] for r in ident(p)], zero, zero, ident(p))), B_secret)
    return Q, B_secret, B_inv, h_true, polynomials


def verify_secret(result, B_inv, h_true):
    p = len(B_inv)//2
    assoc = mm(result["B_rec"], B_inv)
    patterns = []
    for i in range(2):
        row = []
        for j in range(2):
            block = [r[j*p:(j+1)*p] for r in assoc[i*p:(i+1)*p]]
            col = [r[0] for r in block]
            row.append("shift" if sum(abs(x) for x in col) == 1 and regular(col) == block else "zero" if not any(sum(block, [])) else "invalid")
        patterns.append(row)
    swapped = patterns == [["zero", "shift"], ["shift", "zero"]]
    require(swapped or patterns == [["shift", "zero"], ["zero", "shift"]], "Associate/swap verification failed")
    require(result["h_mod"] in (h_true, [[-x for x in r] for r in h_true]), "Involution mismatch")
    return dict(exact_associate_recovery=True, block_swapped=swapped, involution_matches_up_to_sign=True, associate_matrix=assoc)


def negative_controls_p7(Q, B_secret):
    bad = [r[:] for r in Q]
    for i in range(7,14):
        bad[i][i] += 1
    ldl(bad)
    J = symplectic_form(7)
    require(det(bad) != 1 and mm(mm(bad,J),tr(bad)) != J, "SPD control failed")
    poly = [1,-1,1,0,0,0,0]
    U = regular(poly)
    require(det(U) == 1 and mm(tr(U),U) != ident(7), "Ring unit control failed")
    zero = [[0]*7 for _ in range(7)]
    BU = mm(blocks(U,zero,zero,ident(7)), B_secret)
    QU = mm(tr(BU),BU)
    require(det(QU) == 1 and mm(mm(QU,J),tr(QU)) != J, "Non-unitary symplectic control failed")
    return dict(spd_perturbation=dict(positive_definite=True, determinant=det(bad), symplectic=False, rejected=True),
                nonunitary_ring_unit=dict(u=poly, determinant=det(QU), symplectic=False, rejected=True))


def initialize_gpu():
    global GPU_BACKEND, GPU_KERNEL, mx, torch
    failures = []
    # Probe in a child: a failed MLX initialization can emit an atexit traceback.
    probe = subprocess.run([sys.executable, "-B", "-c", "import mlx.core as mx; mx.eval(mx.ones((1,)))"], capture_output=True)
    if probe.returncode == 0:
        import mlx.core as mx
        GPU_KERNEL = mx.fast.metal_kernel(name="p7_fused_fwht", input_names=["psi", "shifts"],
                                          output_names=["partial"], source=METAL_SOURCE, atomic_outputs=True)
        GPU_BACKEND = "metal"
        return dict(backend=GPU_BACKEND, failures=failures)
    failures.append("MLX Metal device initialization failed; no accessible Metal device")
    try:
        import torch
        if torch.cuda.is_available():
            from torch.utils.cpp_extension import load_inline
            build = Path(__file__).resolve().parent / "p7_cuda_build"
            build.mkdir(exist_ok=True)
            GPU_KERNEL = load_inline(name="p7_fused_cuda", cpp_sources="torch::Tensor launch(torch::Tensor, torch::Tensor);",
                                     cuda_sources=CUDA_SOURCE, functions=["launch"], build_directory=str(build), with_cuda=True)
            GPU_BACKEND = "cuda"
            return dict(backend=GPU_BACKEND, failures=failures)
        failures.append("PyTorch CUDA unavailable")
    except ImportError:
        failures.append("PyTorch unavailable")
    GPU_BACKEND = None
    return dict(backend=None, failures=failures)


def save_report(report, path):
    encoded = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    require(str(Path.cwd()) not in encoded and str(Path.home()) not in encoded, "Absolute path leak")
    path.write_text(encoded, encoding="utf-8")
    require(json.loads(path.read_text(encoding="utf-8")) == report, "JSON round-trip verification failed")


def main():
    path = Path(__file__).resolve()
    output = path.parent / "p7_gpu_and_multiseed_results.json"
    report = dict(experiment="p5_multiseed_and_p7_fused_gpu_public_Q", status="RUNNING",
                  script_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  blindness_audits=[audit_blindness(path, name) for name in ("solve_p5_from_public_Q", "solve_p7_from_public_Q")],
                  gpu_preflight=initialize_gpu(), part1=dict(seeds=[], requested_seeds=list(range(2001,2021))),
                  part2=dict(seeds=[], requested_seeds=list(range(3001,3004))))
    save_report(report, output)
    seen = set()
    for seed in range(2001,2021):
        print(f"p5 seed {seed}: starting full 2^28 statevector", flush=True)
        Q, B_secret, B_inv, h_true, polynomials = generate_secret_instance(5, seed)
        fingerprint = hashlib.sha256(json.dumps(B_secret).encode()).hexdigest()
        require(fingerprint not in seen, "Duplicate secret")
        seen.add(fingerprint)
        result = solve_p5_from_public_Q(Q, sigma=1.6, bound=40)
        verification = verify_secret(result, B_inv, h_true)
        report["part1"]["seeds"].append(dict(seed=seed, Q=Q, secret_shears=polynomials,
            secret_sha256=fingerprint, public_Q_max_entry=max(abs(x) for r in Q for x in r),
            determinant=1, symplectic_verified=True, result=result, verification=verification))
        save_report(report, output)
        print(f"p5 seed {seed}: PASS, error={result['bipartite_max_err']:.3e}, time={result['timings_sec']['total']:.3f}s", flush=True)
    results = [row["result"] for row in report["part1"]["seeds"]]
    times = [r["timings_sec"]["total"] for r in results]
    report["part1"]["summary"] = dict(status="PASS", exact_recoveries=20, trials=20, success_rate=1.0,
        runtime_sec=dict(min=min(times), median=statistics.median(times), max=max(times)),
        max_qft_error=max(r["bipartite_max_err"] for r in results),
        min_nonunit_overlap=min(r["min_nonunit_overlap"] for r in results),
        max_nonunit_overlap=max(r["max_nonunit_overlap"] for r in results))
    for seed in range(3001,3004):
        print(f"p7 seed {seed}: public validation", flush=True)
        Q, B_secret, B_inv, h_true, polynomials = generate_secret_instance(7,seed)
        row = dict(seed=seed, Q=Q, secret_shears=polynomials, determinant=1, symplectic_verified=True,
                   negative_controls=negative_controls_p7(Q,B_secret),
                   tail_squared_norm_bound=gaussian_tail(14,1.6,52))
        g1 = tangent_p5(mod(Q,4))
        require(len(g1) == 11, "p7 tangent dimension failed")
        w, qr = lll_basis(Q)
        require(abs(det(w)) == 1 and mm(mm(tr(w),Q),w) == qr, "p7 exact LLL check")
        row.update(tangent_dimension=11, group_order=2048, W=w, Q_r=qr, lll_verified=True)
        if GPU_BACKEND is None:
            row.update(status="BLOCKED_NO_GPU", recovery_verified=False, gpu_dispatches_executed=0,
                       reason="Neither Metal nor CUDA is accessible; the 39-qubit GPU experiment was not executed")
        else:
            result = solve_p7_from_public_Q(Q, sigma=1.6, bound=52)
            row.update(status="PASS", result=result, verification=verify_secret(result,B_inv,h_true))
        report["part2"]["seeds"].append(row)
        save_report(report,output)
    completed = sum(row["status"] == "PASS" for row in report["part2"]["seeds"])
    report["part2"]["summary"] = dict(status="PASS" if completed == 3 else "BLOCKED_NO_GPU", exact_recoveries=completed,
        completed_gpu_trials=completed, requested_trials=3, success_rate=1.0 if completed == 3 else None)
    report["status"] = "PASS" if completed == 3 else "PARTIAL_BLOCKED_NO_GPU"
    save_report(report,output)
    print(json.dumps(dict(status=report["status"], part1=report["part1"]["summary"], part2=report["part2"]["summary"]),indent=2),flush=True)
    print("Saved and round-trip verified: p7_gpu_and_multiseed_results.json",flush=True)


if __name__ == "__main__":
    main()
