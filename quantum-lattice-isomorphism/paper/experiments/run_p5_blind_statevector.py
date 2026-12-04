#!/usr/bin/env python3
"""
Blind Public-Q-Only Quantum Statevector Validation for the Smallest True Safe Prime p = 5.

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

def ring_shift_p5() -> list[list[int]]:
    return [[int(i // 5 == j // 5 and (i - j) % 5 == 1) for j in range(10)] for i in range(10)]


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
    shift = ring_shift_p5()
    columns: list[int] = []
    for k in range(n * n):
        e = unpack(1 << k, n)
        qe = mm(q_mod4, e)
        vals = sum(add(tr(qe), qe), [])
        vals += sum(add(mm(e, shift), mm(shift, e), -1), [])
        ev = mv(qe, diagonal)
        vals += [qe[i][i] + ev[i] for i in range(n)]
        # Scalar trace over R_tilde_5: coefficients t = 1, 2, 3, 4 vanish mod 2.
        vals += [e[t][0] + e[5 + t][5] for t in (1, 2, 3, 4)]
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
    norm_l2 = float(np.linalg.norm(psi))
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
        overlaps[idx_u] = float(np.dot(psi, shifted_psi))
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
    require(bipartite_max_err < 1e-12, f"Blind bipartite QFT mismatch: {bipartite_max_err}")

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
            min_kernel_overlap=float(min(overlaps[u] for u in kernel)),
            p_overlap_list=[float(x) for x in p_overlap],
            p_bipartite_list=[float(x) for x in p_bipartite],
        ),
        elements,
    )


# ---------------------------------------------------------------------------
# Blind equivariant lift & eigenspace splitting (blind-safe)
# ---------------------------------------------------------------------------

def lift_p5(q: list[list[int]], h4: list[list[int]], w: list[list[int]], qr: list[list[int]]) -> list[list[int]]:
    """Blindly lift h4 (mod 4) to an exact R_tilde_5-equivariant involution in Aut(Q)."""
    n = len(q)
    shift = ring_shift_p5()
    wi = inverse(w)
    # Enumerate candidate columns 0 and 5 via LLL-reduced Q_r for speed, then map back!
    candidates: list[list[list[int]]] = []
    for j in (0, 5):
        target_col = [h4[i][j] for i in range(n)]
        # Map target_col to reduced basis: v = W^{-1} x (mod 4)
        res_r = [x % 4 for x in mv(wi, target_col)]
        cands_j = []
        for v_r, norm_sq in enumerate_norm(qr, q[j][j], res_r):
            if norm_sq == q[j][j]:
                cands_j.append(mv(w, list(v_r)))
        candidates.append(cands_j)

    for a, b in itertools.product(*candidates):
        cols = []
        cur = a
        for _ in range(5):
            cols.append(cur)
            cur = mv(shift, cur)
        cur = b
        for _ in range(5):
            cols.append(cur)
            cur = mv(shift, cur)
        cand = tr(cols)
        if gram(q, cols) == q and mm(cand, cand) == ident(n):
            require(mod(cand, 4) == h4, "Lift residue mismatch")
            require(mm(cand, shift) == mm(shift, cand), "Lift equivariance failed")
            return cand
    raise RuntimeError("No equivariant integral lift found")


def split_lattice_p5(q: list[list[int]], h: list[list[int]]) -> dict:
    """Split Q into two rank-5 orthogonal eigenspaces and recover secret basis B_rec."""
    n = len(q)
    shift = ring_shift_p5()
    pieces = []
    projections = []
    rows_all: list[list[int]] = []
    for sign in (-1, 1):
        numer = add(ident(n), h, sign)
        require(all(x % 2 == 0 for r in numer for x in r), "Nonintegral projector")
        proj = [[x // 2 for x in r] for r in numer]
        require(mm(proj, proj) == proj, "Idempotent projector failed")
        rows = lll(lattice_basis(tr(proj)), q)
        require(len(rows) == 5, "Expected rank-5 eigenspace")
        require(all(mv(proj, v) == v for v in rows), "Projector image check failed")
        small = list(enumerate_norm(gram(q, rows), 1))
        roots = [mv(tr(rows), list(v)) for v, norm_sq in small if norm_sq == 1]
        v0 = min(roots)
        orbit_rows = []
        cur = v0
        for _ in range(5):
            orbit_rows.append(cur)
            cur = mv(shift, cur)
        require(
            sorted(roots) == sorted(orbit_rows + [[-x for x in v] for v in orbit_rows]),
            "Expected 10 unit X-orbit roots per eigenspace",
        )
        block_gram = gram(q, orbit_rows)
        require(block_gram == ident(5), "Eigenspace block not orthonormal")
        pieces.append(dict(rank=5, determinant=det(block_gram), norm1_count=len(roots)))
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
    shift = ring_shift_p5()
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

def audit_blindness(source_path: Path) -> dict:
    raw = source_path.read_text(encoding="utf-8")
    tree = ast.parse(raw)
    funcs = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}
    banned = {
        "B", "B_inv", "B_secret", "h_true", "generate_secret_p5_instance",
        "verify_recovery_against_secret", "run_negative_controls", "regular",
    }
    dangerous = {"globals", "locals", "eval", "exec", "compile", "getattr", "__import__", "open", "vars"}
    pending = ["solve_p5_from_public_Q"]
    visited: set[str] = set()
    require([a.arg for a in funcs[pending[0]].args.args] == ["Q", "sigma", "bound"], "Blind entry signature")
    while pending:
        name = pending.pop()
        if name in visited:
            continue
        visited.add(name)
        node = funcs[name]
        for x in ast.walk(node):
            require(not isinstance(x, (ast.Global, ast.Nonlocal, ast.Import, ast.ImportFrom)), "Dynamic scope")
            if isinstance(x, ast.arg):
                require(x.arg not in banned, f"Banned parameter: {x.arg}")
            if isinstance(x, ast.Name):
                require(x.id not in (banned | dangerous), f"Banned reference: {x.id}")
                if x.id in funcs:
                    pending.append(x.id)
    return dict(
        entry="solve_p5_from_public_Q",
        audited_functions=sorted(visited),
        secret_references=0,
    )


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


def main() -> None:
    script_path = Path(__file__).resolve()
    blind_audit = audit_blindness(script_path)
    Q, B_secret, B_inv, h_true = generate_secret_p5_instance()

    # Pass ONLY public Q to the blind quantum statevector solver.
    res = solve_p5_from_public_Q(Q, sigma=1.6, bound=40)
    verif = verify_recovery_against_secret(res["B_rec"], res["h_mod"], B_inv, h_true)
    neg_controls = run_negative_controls(Q, B_secret)

    # Compact JSON output (omit raw 10x10 matrices if bulky? No, 10x10 is tiny and auditable!).
    report = dict(
        experiment="p5_blind_public_Q_quantum_statevector",
        safe_prime_p=5,
        sophie_germain_q0=2,
        ambient_dimension_m=10,
        blindness_audit=blind_audit,
        public_Q_max_entry=max(abs(x) for r in Q for x in r),
        public_Q_trace=sum(Q[i][i] for i in range(10)),
        blind_result={k: v for k, v in res.items() if k not in ("h_mod", "B_rec")},
        post_hoc_secret_verification=verif,
        negative_controls=neg_controls,
        script_sha256=hashlib.sha256(script_path.read_bytes()).hexdigest(),
    )

    out_path = script_path.parent / "p5_blind_statevector_results.json"
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print("=" * 72)
    print("p = 5 (m = 10) BLIND PUBLIC-Q QUANTUM STATEVECTOR VALIDATION: PASS")
    print("=" * 72)
    print(f"  Safe prime p = 5 (q_0 = 2 prime), m = 2p = 10, det(Q) = {res['determinant']}")
    print(f"  Public Q max |entry| = {report['public_Q_max_entry']}, Tr(Q) = {report['public_Q_trace']}")
    print(f"  Coset register: 4^10 = {res['state_dimension']:,} amplitudes (float64)")
    print(f"  Tangent group G_1: dim = {res['tangent_dimension']}, |G_1| = {res['group_order']}")
    print(f"  Full bipartite statevector: {res['amplitude_count']:,} joint amplitudes (2^28)")
    print(f"  Enumerated lattice vectors (||v||^2 <= {res['cutoff_squared']}): {res['enumerated_vectors']:,}")
    print(f"  Bipartite FWHT max error: {res['bipartite_max_err']:.3e}")
    print(f"  Recovered kernel |H| = {res['H_order']}, |H^perp| = {res['H_perp_order']}")
    print(f"  Overlap gap: min(H) = {res['min_kernel_overlap']:.12f}, max(G_1\\H) = {res['max_nonunit_overlap']:.6f}")
    print(f"  Character annihilation max: {res['annihilation_max']:.3e}")
    print(f"  Gaussian squared-tail bound: {res['tail_squared_norm_bound']:.3e}")
    print(f"  Secret associate recovery: {verif}")
    print(f"  Timings (s): {res['timings_sec']}")
    print(f"  Saved JSON: {out_path}")


if __name__ == "__main__":
    main()
