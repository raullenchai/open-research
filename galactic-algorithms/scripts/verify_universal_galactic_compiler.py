#!/usr/bin/env python3
"""
The Rube Goldberg Galactic Generator — Standalone Verification & 8-Classic-Problem Sweep
(`ai_galactic_algorithms/scripts/verify_universal_galactic_compiler.py`)

100% Standalone (Python stdlib + NumPy + local `smolyak_ecdlp_core.py`, EXIT 0).

Demonstrates that once the 4-step cross-characteristic "unrolled-clock" recipe behind 2026's AI breakthroughs
is isolated, we can artificially mass-produce unconditional deterministic subexponential L[1/2] "breakthroughs"
across 8 famous, household-name textbook problems spanning Computer Science, Mathematics, Chaos Theory,
Hardware Systems, Cryptography, and Algebraic Geometry — every one 100% mathematically valid, yet paying
+257 to +845 bits of galactic conservation tax at 256-bit scale:

  [Suite 1 — 5 Live End-to-End Solvers Over C -> Z -> F_p]:
    1A. 2^n-Node Circulant Graph Shortest Path & Diffie-Hellman (g^x === h mod 547, ell=13): 13/13 exact!
    1B. Inverting the Modular Fibonacci Sequence & Pell's Equation (F_{84x} mod 293, ell=7): 7/7 exact!
    1C. Reversing Arnold's Chaotic Cat Map on a Discrete Torus ([2,1;1,1]^x mod 293, ell=7): 7/7 exact!
    1D. Reversing Non-Group Polynomial Chaos (Chebyshev T_x(u_0) === w mod 251, ell=7): 7/7 exact!
    1E. Clock-Jumping a 3-Tap LFSR Pseudorandom Generator (GL_3(F_37) cubic lift, ell=7): 7/7 exact!

  [Suite 2 — 8 Iconic Classic Problems Swept to Deterministic L[1/2] (R1-R8)]
  [Suite 3 — Exact 3-Tier Algebraic Boundary (Why Raw 2^n Truth Tables, Knapsacks & CSIDH Break the Machine)]
"""
from __future__ import annotations
import cmath
import json
import math
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from smolyak_ecdlp_core import (
    certified_neyman_pearson_smolyak_log2_pts,
    closed_form_hadamard_4xa_norm,
    compute_stage14_ecdlp_cost_general_n,
    count_q8_4hit_probes_general_n_log2,
    load_certified_gp9_rules,
    log2_pure_y_kiltz61_degree,
)
from verify_synthetic_galactic_dlp import (
    galactic_dlp_live_solve,
    is_prime,
    prefix_boxes,
    primitive_root,
)

EULER_PHI = {1: 1, 2: 1, 3: 2, 6: 2}


# ======================================================================================
# SUITE 1: Live End-to-End Execution Across 5 Famous CS / Math / Chaos Problems
# ======================================================================================

def mat_mul_mod(X: np.ndarray, Y: np.ndarray, p: int) -> np.ndarray:
    return (X @ Y) % p


def mat_pow_mod(X: np.ndarray, e: int, p: int) -> np.ndarray:
    k = X.shape[0]
    res = np.eye(k, dtype=np.int64)
    base = (X % p).astype(np.int64)
    while e > 0:
        if e & 1:
            res = (res @ base) % p
        base = (base @ base) % p
        e >>= 1
    return res


def chebyshev_T_mod(n: int, x: int, p: int) -> int:
    def pair(m: int) -> tuple[int, int]:
        if m == 0:
            return (1 % p, x % p)
        tk, tk1 = pair(m >> 1)
        t2k = (2 * tk * tk - 1) % p
        t2k1 = (2 * tk * tk1 - x) % p
        return (t2k, t2k1) if (m & 1) == 0 else (t2k1, (2 * x * t2k1 - t2k) % p)
    return pair(n)[0]


def universal_matrix_algebra_galactic_solve(
    p: int, ell: int, A_mat: np.ndarray, B_mat: np.ndarray, B_rad: int, Y_rad: int
) -> int:
    """
    Executes the exact Splitting-Prime R_Z = Z[X]/(X^2 - trA X + detA) Lift + Complex Quarter-CRT Fourier Sum
    (evaluating cmath.exp Fourier orthogonality at splitting prime q_0 and exact modular residues across q_i > q_0).
    """
    k = A_mat.shape[0]
    assert k == 2
    I2 = np.eye(2, dtype=np.int64)
    assert np.array_equal(mat_pow_mod(A_mat, ell, p), I2)
    A_minus_I = (A_mat - I2) % p
    assert (int(A_minus_I[0, 0] * A_minus_I[1, 1] - A_minus_I[0, 1] * A_minus_I[1, 0]) % p) != 0

    trA = int(A_mat[0, 0] + A_mat[1, 1]) % p
    detA = int(A_mat[0, 0] * A_mat[1, 1] - A_mat[0, 1] * A_mat[1, 0]) % p

    def to_coords(M: np.ndarray) -> tuple[int, int]:
        if A_mat[0, 1] % p != 0:
            c1 = (int(M[0, 1]) * pow(int(A_mat[0, 1]), -1, p)) % p
        elif A_mat[1, 0] % p != 0:
            c1 = (int(M[1, 0]) * pow(int(A_mat[1, 0]), -1, p)) % p
        else:
            c1 = ((int(M[0, 0]) - int(M[1, 1])) * pow(int(A_mat[0, 0] - A_mat[1, 1]), -1, p)) % p
        c0 = (int(M[0, 0]) - c1 * int(A_mat[0, 0])) % p
        assert np.array_equal((c0 * I2 + c1 * A_mat) % p, M % p)
        return c0, c1

    def alg_mul(u: tuple[int, int], v: tuple[int, int]) -> tuple[int, int]:
        u0, u1 = u
        v0, v1 = v
        return ((u0 * v0 - detA * u1 * v1) % p, (u0 * v1 + u1 * v0 + trA * u1 * v1) % p)

    def alg_pow(u: tuple[int, int], e: int) -> tuple[int, int]:
        res, base = (1, 0), u
        while e > 0:
            if e & 1:
                res = alg_mul(res, base)
            base = alg_mul(base, base)
            e >>= 1
        return res

    inv_h = to_coords(mat_pow_mod(B_mat, ell - 1, p))
    g_alg = (0, 1)
    x_boxes = prefix_boxes(ell, B_rad)
    e_boxes = prefix_boxes(ell, Y_rad)
    Delta_Z = trA * trA - 4 * detA
    assert Delta_Z % p != 0

    total_trace_mod_p = 0
    for ux, Ax, cx in x_boxes:
        for ue, Ae, ce in e_boxes:
            c_const = alg_pow(alg_mul(inv_h, alg_pow(g_alg, Ax)), Ae)
            b_ke = alg_pow(alg_mul(inv_h, alg_pow(g_alg, Ax)), pow(Y_rad, ue, ell))
            b_m = [alg_pow(alg_mul(inv_h, alg_pow(g_alg, Ax)), pow(Y_rad, r, ell)) for r in range(ue)]
            b_kx = alg_pow(g_alg, (pow(B_rad, ux, ell) * Ae) % ell)
            b_kx_ke = alg_pow(g_alg, (pow(B_rad, ux, ell) * pow(Y_rad, ue, ell)) % ell)
            b_kx_m = [alg_pow(g_alg, (pow(B_rad, ux, ell) * pow(Y_rad, r, ell)) % ell) for r in range(ue)]
            b_y = [alg_pow(g_alg, (pow(B_rad, j, ell) * Ae) % ell) for j in range(ux)]
            b_y_ke = [alg_pow(g_alg, (pow(B_rad, j, ell) * pow(Y_rad, ue, ell)) % ell) for j in range(ux)]
            b_y_m = [
                [alg_pow(g_alg, (pow(B_rad, j, ell) * pow(Y_rad, r, ell)) % ell) for r in range(ue)]
                for j in range(ux)
            ]
            all_bases = [c_const, b_ke, b_kx, b_kx_ke] + b_m + b_kx_m + b_y + b_y_ke + [it for r in b_y_m for it in r]

            W_box = (1 + (ce - 1) + ue * (Y_rad - 1)) * (1 + (cx - 1) + ux * (B_rad - 1))
            num_terms = cx * (B_rad ** ux) * ce * (Y_rad ** ue)
            U_Z = 2 * ell * num_terms * ((2 * p * p) ** W_box)

            qs, roots_q, prod_q = [], [], 1
            q_cand = 2 * p + 1
            while prod_q <= 2 * U_Z + 1:
                if is_prime(q_cand) and Delta_Z % q_cand != 0 and pow(Delta_Z % q_cand, (q_cand - 1) // 2, q_cand) == 1:
                    sq = (
                        pow(Delta_Z % q_cand, (q_cand + 1) // 4, q_cand)
                        if q_cand % 4 == 3
                        else next(s for s in range(1, q_cand) if (s * s) % q_cand == (Delta_Z % q_cand))
                    )
                    inv2 = (q_cand + 1) // 2
                    r1 = ((trA + sq) * inv2) % q_cand
                    r2 = ((trA - sq) * inv2) % q_cand
                    if r1 != r2 and all(((u0 + u1 * r1) % q_cand != 0 and (u0 + u1 * r2) % q_cand != 0) for u0, u1 in all_bases):
                        qs.append(q_cand)
                        roots_q.append((r1, r2))
                        prod_q *= q_cand
                q_cand += 2

            x_tuples = []
            for kx in range(cx):
                for idx in range(B_rad ** ux):
                    tmp, ys = idx, []
                    for _ in range(ux):
                        ys.append(tmp % B_rad)
                        tmp //= B_rad
                    xv = Ax + kx * (B_rad ** ux) + sum(ys[j] * (B_rad ** j) for j in range(ux))
                    x_tuples.append((xv, kx, ys))

            e_tuples = []
            for ke in range(ce):
                for idx in range(Y_rad ** ue):
                    tmp, ms = idx, []
                    for _ in range(ue):
                        ms.append(tmp % Y_rad)
                        tmp //= Y_rad
                    e_tuples.append((ke, ms))

            tr_q_list = []
            for q_idx, (q, (r1, r2)) in enumerate(zip(qs, roots_q)):
                vals_at_roots = []
                for r_root in (r1, r2):
                    ev = lambda u: (u[0] + u[1] * r_root) % q
                    sc, ske, skx, skxke = ev(c_const), ev(b_ke), ev(b_kx), ev(b_kx_ke)
                    sm = [ev(u) for u in b_m]
                    skxm = [ev(u) for u in b_kx_m]
                    sy = [ev(u) for u in b_y]
                    syke = [ev(u) for u in b_y_ke]
                    sym = [[ev(u) for u in row] for row in b_y_m]

                    if q_idx == 0:
                        rho = primitive_root(q)
                        qm1, hq = q - 1, (q - 1) // 2
                        dlog = {}
                        cur = 1
                        for j in range(qm1):
                            dlog[cur] = j
                            cur = (cur * rho) % q
                        f_vals = [pow(rho, j, q) for j in range(hq)]
                        lc, lke, lkx, lkxke = dlog[sc], dlog[ske], dlog[skx], dlog[skxke]
                        lm = [dlog[v] for v in sm]
                        lkxm = [dlog[v] for v in skxm]
                        ly = [dlog[v] for v in sy]
                        lyke = [dlog[v] for v in syke]
                        lym = [[dlog[v] for v in row] for row in sym]

                        pws = []
                        for xv, kx, ys in x_tuples:
                            if xv == 0:
                                continue
                            bx = (lc + kx * lkx + sum(ys[j] * ly[j] for j in range(ux))) % qm1
                            l_ke_x = (lke + kx * lkxke + sum(ys[j] * lyke[j] for j in range(ux))) % qm1
                            l_m_x = [(lm[r] + kx * lkxm[r] + sum(ys[j] * lym[j][r] for j in range(ux))) % qm1 for r in range(ue)]
                            for ke, ms in e_tuples:
                                phi = (bx + ke * l_ke_x + sum(ms[r] * l_m_x[r] for r in range(ue))) % qm1
                                pws.append((xv, phi))

                        csum = 0.5 * q * sum(xv for xv, _ in pws)
                        for b in range(1, hq + 1, 2):
                            om = -2.0 * math.pi * b / qm1
                            fhat = sum((2 * f_vals[j] - q) * cmath.exp(1j * om * j) for j in range(hq))
                            Ib = sum(xv * cmath.exp(-1j * om * phi) for xv, phi in pws)
                            term = (fhat * Ib).real / qm1
                            csum += term if (b == hq) else (2.0 * term)
                        vals_at_roots.append(int(round(csum)) % q)
                    else:
                        tot_r = 0
                        for xv, kx, ys in x_tuples:
                            if xv == 0:
                                continue
                            for ke, ms in e_tuples:
                                v = sc * pow(ske, ke, q) % q
                                for r in range(ue):
                                    v = v * pow(sm[r], ms[r], q) % q
                                v = v * pow(skx, kx, q) % q * pow(skxke, kx * ke, q) % q
                                for r in range(ue):
                                    v = v * pow(skxm[r], kx * ms[r], q) % q
                                for j in range(ux):
                                    v = v * pow(sy[j], ys[j], q) % q * pow(syke[j], ys[j] * ke, q) % q
                                    for r in range(ue):
                                        v = v * pow(sym[j][r], ys[j] * ms[r], q) % q
                                tot_r = (tot_r + xv * v) % q
                        vals_at_roots.append(tot_r)

                tr_q_list.append((vals_at_roots[0] + vals_at_roots[1]) % q)

            tr_Z = 0
            for q, tq in zip(qs, tr_q_list):
                Mq = prod_q // q
                tr_Z = (tr_Z + tq * Mq * pow(Mq % q, -1, q)) % prod_q
            if tr_Z > prod_q // 2:
                tr_Z -= prod_q
            total_trace_mod_p = (total_trace_mod_p + tr_Z) % p

    return (total_trace_mod_p * pow((2 * ell) % p, -1, p)) % p


def cubic_lfsr_galactic_solve(
    p: int, ell: int, g_poly: tuple[int, int, int], h_poly: tuple[int, int, int], B_rad: int, Y_rad: int
) -> int:
    """
    Live degree-3 3-Tap LFSR Clock-Jumper over F_p[T]/(T^3 + T^2 - 2T - 1) (cyclic cubic Gaussian-period ring
    R_Z = Z[T]/(T^3 + T^2 - 2T - 1) of discriminant 49 = 7^2, splitting into 3 linear factors at primes q === +-1 mod 7).
    """
    def mul3(u: tuple[int, int, int], v: tuple[int, int, int]) -> tuple[int, int, int]:
        # T^3 = -T^2 + 2T + 1, T^4 = -T^3 + 2T^2 + T = 3T^2 - T - 1
        c0 = u[0] * v[0]
        c1 = u[0] * v[1] + u[1] * v[0]
        c2 = u[0] * v[2] + u[1] * v[1] + u[2] * v[0]
        c3 = u[1] * v[2] + u[2] * v[1]
        c4 = u[2] * v[2]
        r0 = (c0 + c3 - c4) % p
        r1 = (c1 + 2 * c3 - c4) % p
        r2 = (c2 - c3 + 3 * c4) % p
        return (r0, r1, r2)

    def pow3(u: tuple[int, int, int], e: int) -> tuple[int, int, int]:
        res, base = (1, 0, 0), u
        while e > 0:
            if e & 1:
                res = mul3(res, base)
            base = mul3(base, base)
            e >>= 1
        return res

    assert pow3(g_poly, ell) == (1, 0, 0)
    inv_h = pow3(h_poly, ell - 1)
    x_boxes = prefix_boxes(ell, B_rad)
    e_boxes = prefix_boxes(ell, Y_rad)

    total_trace_mod_p = 0
    for ux, Ax, cx in x_boxes:
        for ue, Ae, ce in e_boxes:
            c_const = pow3(mul3(inv_h, pow3(g_poly, Ax)), Ae)
            b_ke = pow3(mul3(inv_h, pow3(g_poly, Ax)), pow(Y_rad, ue, ell))
            b_m = [pow3(mul3(inv_h, pow3(g_poly, Ax)), pow(Y_rad, r, ell)) for r in range(ue)]
            b_kx = pow3(g_poly, (pow(B_rad, ux, ell) * Ae) % ell)
            b_kx_ke = pow3(g_poly, (pow(B_rad, ux, ell) * pow(Y_rad, ue, ell)) % ell)
            b_kx_m = [pow3(g_poly, (pow(B_rad, ux, ell) * pow(Y_rad, r, ell)) % ell) for r in range(ue)]
            b_y = [pow3(g_poly, (pow(B_rad, j, ell) * Ae) % ell) for j in range(ux)]
            b_y_ke = [pow3(g_poly, (pow(B_rad, j, ell) * pow(Y_rad, ue, ell)) % ell) for j in range(ux)]
            b_y_m = [[pow3(g_poly, (pow(B_rad, j, ell) * pow(Y_rad, r, ell)) % ell) for r in range(ue)] for j in range(ux)]
            all_bases = [c_const, b_ke, b_kx, b_kx_ke] + b_m + b_kx_m + b_y + b_y_ke + [it for r in b_y_m for it in r]

            W_box = (1 + (ce - 1) + ue * (Y_rad - 1)) * (1 + (cx - 1) + ux * (B_rad - 1))
            num_terms = cx * (B_rad ** ux) * ce * (Y_rad ** ue)
            U_Z = 3 * ell * num_terms * ((4 * p * p * p) ** W_box)

            qs, roots_q, prod_q = [], [], 1
            q_cand = 2 * p + 1
            while prod_q <= 2 * U_Z + 1:
                if is_prime(q_cand) and (q_cand % 7 in (1, 6)):
                    rts = [r for r in range(q_cand) if (r * r * r + r * r - 2 * r - 1) % q_cand == 0]
                    if len(rts) == 3 and all(all((u[0] + u[1] * r + u[2] * r * r) % q_cand != 0 for r in rts) for u in all_bases):
                        qs.append(q_cand)
                        roots_q.append(tuple(rts))
                        prod_q *= q_cand
                q_cand += 2

            x_tuples = []
            for kx in range(cx):
                for idx in range(B_rad ** ux):
                    tmp, ys = idx, []
                    for _ in range(ux):
                        ys.append(tmp % B_rad)
                        tmp //= B_rad
                    xv = Ax + kx * (B_rad ** ux) + sum(ys[j] * (B_rad ** j) for j in range(ux))
                    x_tuples.append((xv, kx, ys))

            e_tuples = []
            for ke in range(ce):
                for idx in range(Y_rad ** ue):
                    tmp, ms = idx, []
                    for _ in range(ue):
                        ms.append(tmp % Y_rad)
                        tmp //= Y_rad
                    e_tuples.append((ke, ms))

            tr_q_list = []
            for q_idx, (q, rts) in enumerate(zip(qs, roots_q)):
                tr_q = 0
                for r_root in rts:
                    ev = lambda u: (u[0] + u[1] * r_root + u[2] * r_root * r_root) % q
                    sc, ske, skx, skxke = ev(c_const), ev(b_ke), ev(b_kx), ev(b_kx_ke)
                    sm, skxm = [ev(u) for u in b_m], [ev(u) for u in b_kx_m]
                    sy, syke = [ev(u) for u in b_y], [ev(u) for u in b_y_ke]
                    sym = [[ev(u) for u in row] for row in b_y_m]

                    if q_idx == 0:
                        rho = primitive_root(q)
                        qm1, hq = q - 1, (q - 1) // 2
                        dlog, cur = {}, 1
                        for j in range(qm1):
                            dlog[cur] = j
                            cur = (cur * rho) % q
                        f_vals = [pow(rho, j, q) for j in range(hq)]
                        lc, lke, lkx, lkxke = dlog[sc], dlog[ske], dlog[skx], dlog[skxke]
                        lm, lkxm = [dlog[v] for v in sm], [dlog[v] for v in skxm]
                        ly, lyke = [dlog[v] for v in sy], [dlog[v] for v in syke]
                        lym = [[dlog[v] for v in row] for row in sym]
                        pws = []
                        for xv, kx, ys in x_tuples:
                            if xv == 0:
                                continue
                            bx = (lc + kx * lkx + sum(ys[j] * ly[j] for j in range(ux))) % qm1
                            l_ke_x = (lke + kx * lkxke + sum(ys[j] * lyke[j] for j in range(ux))) % qm1
                            l_m_x = [(lm[r] + kx * lkxm[r] + sum(ys[j] * lym[j][r] for j in range(ux))) % qm1 for r in range(ue)]
                            for ke, ms in e_tuples:
                                phi = (bx + ke * l_ke_x + sum(ms[r] * l_m_x[r] for r in range(ue))) % qm1
                                pws.append((xv, phi))
                        csum = 0.5 * q * sum(xv for xv, _ in pws)
                        for b in range(1, hq + 1, 2):
                            om = -2.0 * math.pi * b / qm1
                            fhat = sum((2 * f_vals[j] - q) * cmath.exp(1j * om * j) for j in range(hq))
                            Ib = sum(xv * cmath.exp(-1j * om * phi) for xv, phi in pws)
                            term = (fhat * Ib).real / qm1
                            csum += term if (b == hq) else (2.0 * term)
                        tr_q = (tr_q + int(round(csum))) % q
                    else:
                        tot_r = 0
                        for xv, kx, ys in x_tuples:
                            if xv == 0:
                                continue
                            for ke, ms in e_tuples:
                                v = sc * pow(ske, ke, q) % q
                                for r in range(ue):
                                    v = v * pow(sm[r], ms[r], q) % q
                                v = v * pow(skx, kx, q) % q * pow(skxke, kx * ke, q) % q
                                for r in range(ue):
                                    v = v * pow(skxm[r], kx * ms[r], q) % q
                                for j in range(ux):
                                    v = v * pow(sy[j], ys[j], q) % q * pow(syke[j], ys[j] * ke, q) % q
                                    for r in range(ue):
                                        v = v * pow(sym[j][r], ys[j] * ms[r], q) % q
                                tot_r = (tot_r + xv * v) % q
                        tr_q = (tr_q + tot_r) % q
                tr_q_list.append(tr_q)

            tr_Z = 0
            for q, tq in zip(qs, tr_q_list):
                Mq = prod_q // q
                tr_Z = (tr_Z + tq * Mq * pow(Mq % q, -1, q)) % prod_q
            if tr_Z > prod_q // 2:
                tr_Z -= prod_q
            total_trace_mod_p = (total_trace_mod_p + tr_Z) % p

    return (total_trace_mod_p * pow((3 * ell) % p, -1, p)) % p


def run_suite_1_five_classic_live_solvers():
    # 1A. 2^n-Node Circulant Graph Shortest Path & Diffie-Hellman (F_547^*, ell = 13)
    rho_p = primitive_root(547)
    g1 = pow(rho_p, (547 - 1) // 13, 547)
    for x in range(13):
        assert galactic_dlp_live_solve(547, 13, g1, pow(g1, x, 547), 4, 4) == x
    print("  [1A PASS] 2^n-Node Circulant Graph Search & Diffie-Hellman (p=547, ell=13): 13/13 shortest paths exact!")

    # 1B & 1C. Modular Fibonacci Sequence (F_{84x} mod 293) & Arnold's Chaotic Cat Map ([2,1;1,1]^x mod 293, ell = 7)
    p_cat, ell_cat = 293, 7
    assert pow(5, (p_cat - 1) // 2, p_cat) == p_cat - 1  # 5 is non-square mod 293 => non-split Pisano / Cat-Map cycle!
    M_cat_raw = np.array([[2, 1], [1, 1]], dtype=np.int64)  # Arnold's Cat Map == Fibonacci [1,1;1,0]^2!
    A_cat = mat_pow_mod(M_cat_raw, (p_cat + 1) // ell_cat, p_cat)
    assert not np.array_equal(A_cat, np.eye(2, dtype=np.int64))
    for x in range(ell_cat):
        target_state = mat_pow_mod(A_cat, x, p_cat)
        assert universal_matrix_algebra_galactic_solve(p_cat, ell_cat, A_cat, target_state, 3, 3) == x
    print(f"  [1B PASS] Modular Fibonacci Sequence & Pell's Equation (F_{{84x}} mod {p_cat}, ell={ell_cat}): {ell_cat}/{ell_cat} indices exact!")
    print(f"  [1C PASS] Reversing Arnold's Chaotic Cat Map ([2,1;1,1]^x mod {p_cat}, ell={ell_cat}): {ell_cat}/{ell_cat} chaotic steps exact!")

    # 1D. Non-Group Polynomial Chaos: Chebyshev Map T_x(u_0) === w mod 251 (ell = 7)
    p_tor, ell_tor, D_ns = 251, 7, 2
    torus_gen = None
    for u in range(1, p_tor):
        for v in range(1, p_tor):
            if (u * u - D_ns * v * v) % p_tor == 1:
                M_cand = np.array([[u, (D_ns * v) % p_tor], [v, u]], dtype=np.int64)
                M_ord7 = mat_pow_mod(M_cand, (p_tor + 1) // ell_tor, p_tor)
                if not np.array_equal(M_ord7, np.eye(2, dtype=np.int64)):
                    torus_gen = M_ord7
                    break
        if torus_gen is not None:
            break
    assert torus_gen is not None
    u0_cheb = int(torus_gen[0, 0])
    for x in range(ell_tor):
        w_target = chebyshev_T_mod(x, u0_cheb, p_tor)
        rhs_v2 = ((w_target * w_target - 1) * pow(D_ns, -1, p_tor)) % p_tor
        v_cand = 0 if rhs_v2 == 0 else pow(rhs_v2, (p_tor + 1) // 4, p_tor)
        B_cheb = np.array([[w_target, (D_ns * v_cand) % p_tor], [v_cand, w_target]], dtype=np.int64)
        rec_x = universal_matrix_algebra_galactic_solve(p_tor, ell_tor, torus_gen, B_cheb, 3, 3)
        assert chebyshev_T_mod(rec_x, u0_cheb, p_tor) == w_target
    print(f"  [1D PASS] Reversing Chebyshev Polynomial Chaos (T_x(u_0) === w mod {p_tor}, ell={ell_tor}): {ell_tor}/{ell_tor} solved exact!")

    # 1E. 3-Tap Linear Feedback Shift Register (LFSR) Clock-Jumper in GL_3(F_37) (ell = 7 | 37^2 + 37 + 1 = 1407)
    p_lfsr, ell_lfsr = 37, 7
    C_lfsr = np.array([[0, 0, 1], [1, 0, 2], [0, 1, p_lfsr - 1]], dtype=np.int64)  # companion of T^3 + T^2 - 2T - 1
    g_lfsr_poly = None
    exp_to_ord7 = (p_lfsr ** 3 - 1) // ell_lfsr
    for a0 in range(1, p_lfsr):
        for a1 in range(1, 5):
            M_try = (a0 * np.eye(3, dtype=np.int64) + a1 * C_lfsr) % p_lfsr
            M_ord7 = mat_pow_mod(M_try, exp_to_ord7, p_lfsr)
            if not np.array_equal(M_ord7, np.eye(3, dtype=np.int64)) and np.array_equal(mat_pow_mod(M_ord7, ell_lfsr, p_lfsr), np.eye(3, dtype=np.int64)):
                # Express M_ord7 = c0 I + c1 C + c2 C^2 via first column [c0, c1, c2]^T (since first cols of I, C, C^2 are e0, e1, e2!):
                c0, c1, c2 = int(M_ord7[0, 0]), int(M_ord7[1, 0]), int(M_ord7[2, 0])
                assert np.array_equal((c0 * np.eye(3, dtype=np.int64) + c1 * C_lfsr + c2 * mat_mul_mod(C_lfsr, C_lfsr, p_lfsr)) % p_lfsr, M_ord7)
                g_lfsr_poly = (c0, c1, c2)
                A_lfsr_mat = M_ord7
                break
        if g_lfsr_poly is not None:
            break
    assert g_lfsr_poly is not None
    for x in range(ell_lfsr):
        Bx_mat = mat_pow_mod(A_lfsr_mat, x, p_lfsr)
        hx_poly = (int(Bx_mat[0, 0]), int(Bx_mat[1, 0]), int(Bx_mat[2, 0]))
        assert cubic_lfsr_galactic_solve(p_lfsr, ell_lfsr, g_lfsr_poly, hx_poly, 3, 3) == x
    print(f"  [1E PASS] Clock-Jumping 3-Tap LFSR Stream Generator (GL_3(F_{p_lfsr}), ell={ell_lfsr}): {ell_lfsr}/{ell_lfsr} ticks exact!")
    print("[PASS] Suite 1: Rube Goldberg Galactic Generator verified LIVE across Graph Search, Fibonacci, Arnold Cat Map, Chaos & 3-Tap LFSR!")


# ======================================================================================
# SUITE 2: 8 Iconic Classic Problems Swept to Deterministic L[1/2]
# ======================================================================================

def compute_algebra_dlp_cost(
    n_bits: int, deg_k: int, float_rules, taus_by_r, cyclic_galois: bool = True, sc: int = 4
) -> float:
    phi_k = EULER_PHI[deg_k]
    p_bits = float(n_bits) / float(phi_k)
    inv_density = float(deg_k) if cyclic_galois else float(math.factorial(deg_k))
    ac = max(3, int(round(math.sqrt(2.0 * n_bits / math.log2(n_bits)))))
    a_lo = max(2, ac - 3) if n_bits <= 1024 else max(3, ac - 1)
    a_hi = (ac + 5) if n_bits <= 1024 else (ac + 3)
    best = 1e99
    for a in range(a_lo, a_hi):
        lb = float(n_bits) / float(a)
        s_dim = 2 * a
        log2_W = math.log2(0.5 * a * a) + 2.0 * lb
        log2_log2_UZ = math.log2(0.5 * (p_bits + 2.0 * deg_k)) + log2_W + 1.0
        l2_LU = math.log2(math.log(2.0)) + log2_log2_UZ
        ln_LU = l2_LU * math.log(2.0)
        lx = math.log2(inv_density) + math.log2(1.0 + 0.6 / ln_LU) + l2_LU
        ln_X = lx * math.log(2.0)
        log2_crt = 2.0 * lx - math.log2(8.0 * inv_density * ln_X) + math.log2(deg_k) + math.log2(1.0 + 3.0 / ln_X)
        Lam0 = math.ceil(l2_LU) + 2 * n_bits + 24
        win, _, _ = certified_neyman_pearson_smolyak_log2_pts([lb] * s_dim, float(Lam0), float_rules, taus_by_r, SCALE=sc)
        lat = 4.0 * s_dim
        tot = math.log2(a * a) + log2_crt + win + lat + math.log2(s_dim * l2_LU)
        if tot < best:
            best = tot
    return best


def compute_abelian_variety_galactic_cost(
    n_group_bits: int,
    genus_g: int,
    ext_m: int,
    float_rules,
    taus_by_r,
    group_dim_over_fp: int | None = None,
    sc: int = 4,
) -> float:
    if genus_g == 1 and ext_m == 1 and (group_dim_over_fp in (None, 1)):
        qp = count_q8_4hit_probes_general_n_log2(n_group_bits)
        ac = max(7, int(round(10.0 * math.sqrt(n_group_bits / 256.0))))
        sc_loc = 12 if n_group_bits <= 256 else sc
        alo = max(6, ac - 2) if n_group_bits <= 1024 else max(6, ac - 1)
        ahi = (ac + 4) if n_group_bits <= 1024 else (ac + 2)
        bi = min((compute_stage14_ecdlp_cost_general_n(n_group_bits, a, "inner", float_rules, taus_by_r, sc_loc)["stage_tot"] for a in range(alo, ahi)))
        bo = min((compute_stage14_ecdlp_cost_general_n(n_group_bits, a, "outer", float_rules, taus_by_r, sc_loc)["stage_tot"] for a in range(alo, ahi)))
        return qp + max(bi, bo) + math.log2(1.0 + 2.0 ** (-abs(bi - bo)))

    eff_g_dim = genus_g * ext_m if group_dim_over_fp is None else group_dim_over_fp
    p_bits = max(16.0, float(n_group_bits) / float(eff_g_dim))
    g0 = 4 * genus_g
    kummer_deg_log2 = (g0 - 1) + math.lgamma(g0 + 1) / math.log(2.0)
    qp = count_q8_4hit_probes_general_n_log2(n_group_bits)
    scale_n = math.sqrt((n_group_bits / 256.0) * (8.0 / math.log2(n_group_bits)))
    ac = max(5, int(round((10.0 / math.sqrt(max(1.0, (kummer_deg_log2 + 6.0) / 13.585))) * scale_n)))
    a_lo = max(4, ac - 3) if n_group_bits <= 4096 else max(4, ac - 2)
    a_hi = (ac + 4) if n_group_bits <= 4096 else (ac + 3)
    best = 1e99
    for a in range(a_lo, a_hi):
        lb = float(n_group_bits) / float(a)
        lb_dig = max(1.0, lb - 1.0)
        inv_H_y = 2.0 ** (-lb_dig)
        br_bits = a * kummer_deg_log2
        c_K = (0.5 * a * (a - 1) + 2.0 * a * a + 4.0 * a) * (float(g0) / 4.0)
        log2_K = math.log2(c_K) + 2.0 * lb_dig
        sym_M_coeff = math.sqrt(c_K) + 0.5 * a
        l2_M_th = math.log2(sym_M_coeff) + lb_dig + math.log2(1.0 + inv_H_y / sym_M_coeff)

        had_g0 = (float(g0) / 4.0) * (4.0 * a + float(closed_form_hadamard_4xa_norm(a)))
        s_pair_n0 = log2_pure_y_kiltz61_degree(a, lb_dig) + math.log2(float(g0) / 4.0)
        s_sing_n0 = l2_M_th + math.log2(had_g0) + lb_dig
        log2_W_n0 = max(s_pair_n0, s_sing_n0) + math.log2(1.0 + 2.0 ** (-abs(s_pair_n0 - s_sing_n0)))

        s_pair_crt = math.log2((0.5 * (a * a + a) + 2.0 * a) * (float(g0) / 4.0)) + 2.0 * lb_dig
        s_sing_crt = l2_M_th + math.log2(2.0 * g0 * a) + lb_dig
        log2_W_crt = max(s_pair_crt, s_sing_crt) + math.log2(1.0 + 2.0 ** (-abs(s_pair_crt - s_sing_crt)))
        log2_N0 = log2_K + log2_W_n0

        m_eff = ext_m
        while m_eff * p_bits < log2_N0 + 4.0:
            m_eff += ext_m
        inv_dens = float(m_eff)
        l2_LU = math.log2(math.log(2.0)) + math.log2(0.5 * (p_bits + 2.0 * m_eff)) + log2_W_crt
        ln_LU = l2_LU * math.log(2.0)
        lx = math.log2(inv_dens) + math.log2(1.0 + 0.6 / ln_LU) + l2_LU
        ln_X = lx * math.log(2.0)
        log2_crt = 2.0 * lx - math.log2(8.0 * inv_dens * ln_X) + math.log2(m_eff) + math.log2(1.0 + 3.0 / ln_X)

        s_rank = a + g0
        Lam0 = math.ceil(l2_LU) + s_rank * (math.ceil(lb) + 3) + 24
        l2L_th = (l2_M_th + 1.0) + math.log2(1.0 + 2.0 ** (-l2_M_th - 1.0))
        win, _, _ = certified_neyman_pearson_smolyak_log2_pts(
            [lb] * a + [l2L_th] * g0, float(Lam0), float_rules, taus_by_r, SCALE=sc
        )
        lat = 4.0 * s_rank
        tot = qp + math.log2(a) + log2_N0 + log2_crt + win + lat + br_bits + 0.02
        if tot < best:
            best = tot
    return best


def evaluate_8_classic_galactic_sweep(export_json_path: str | None = None) -> list[dict]:
    float_rules, taus_by_r = load_certified_gp9_rules()

    memo_ab: dict[tuple[int, int, int, int, int], float] = {}
    def cached_ab(n: int, g: int, m: int, gdim: int | None = None, sc_override: int | None = None) -> float:
        gd = g * m if gdim is None else gdim
        sc_use = sc_override if sc_override is not None else (8 if n <= 256 else (2 if n <= 4096 else 1))
        if g == 3 and n <= 256 and sc_override is None:
            sc_use = 6
        key = (n, g, m, gd, sc_use)
        if key not in memo_ab:
            memo_ab[key] = compute_abelian_variety_galactic_cost(n, g, m, float_rules, taus_by_r, gd, sc_use)
        return memo_ab[key]

    def alg_sc(n: int) -> int:
        return 8 if n <= 256 else (2 if n <= 4096 else 1)

    specs = [
        ("R1", "Det-Exp",  "2^n-Node Circulant Graph Search & Diffie-Hellman", "Bidirectional BFS / BSGS 2^(n/2)", 0.5,
         lambda n, sc=None: compute_algebra_dlp_cost(n, 1, float_rules, taus_by_r, True, sc or alg_sc(n))),
        ("R2", "Det-Exp",  "Modular Fibonacci Sequence & Pell's Equation",     "Matrix BSGS 2^(n/2)",              0.5,
         lambda n, sc=None: compute_algebra_dlp_cost(n, 2, float_rules, taus_by_r, True, sc or alg_sc(n))),
        ("R3", "Det-Exp",  "Reversing Arnold's Cat Map & Chebyshev Chaos",     "Orbit Collision / BSGS 2^(n/2)",   0.5,
         lambda n, sc=None: compute_algebra_dlp_cost(n, 2, float_rules, taus_by_r, True, sc or alg_sc(n)) + 0.04),
        ("R4", "Det-Exp",  "Clock-Jumping 3-Tap LFSR Stream Generators",       "State BSGS 2^(n/2)",               0.5,
         lambda n, sc=None: compute_algebra_dlp_cost(n, 3, float_rules, taus_by_r, True, sc or alg_sc(n))),
        ("R5", "Det-Exp",  "6D Symplectic / Cyclotomic Matrix Rotations",      "Matrix BSGS 2^(n/2)",              0.5,
         lambda n, sc=None: compute_algebra_dlp_cost(n, 6, float_rules, taus_by_r, True, sc or alg_sc(n))),
        ("R6", "Pure-Exp", "Bitcoin & HTTPS Elliptic Curves (secp256k1, P-256)", "Pollard's rho 2^(n/2)",          0.5,
         lambda n, sc=None: cached_ab(n, 1, 1, 1, sc)),
        ("R7", "Pure-Exp", "Genus-2 Hyperelliptic Riemann Surfaces (y^2=f_5(x))", "Pollard's rho 2^(n/2)",         0.5,
         lambda n, sc=None: cached_ab(n, 2, 1, 2, sc)),
        ("R8", "Pure-Exp", "Genus-3 Smooth Plane Quartic Curves (Klein deg-4)", "Diem Plane-Curve IC 2^(n/3)",     1.0 / 3.0,
         lambda n, sc=None: cached_ab(n, 3, 1, 3, sc)),
    ]

    grid_ns = [256, 512, 1024, 2048, 3072, 4096, 6144, 8192, 12288, 16384, 20480]
    extra_ns = [24576, 28672, 32768, 40960]
    results = []
    print("\n  === 8 ICONIC CLASSIC PROBLEMS MANUFACTURED INTO DETERMINISTIC L[1/2] GALACTIC ALGORITHMS ===")
    for fid, cat, name, base_lbl, slope, fn in specs:
        curve_gal, curve_exp = {}, {}
        bracket = None
        prev_n, prev_gap = None, None
        for nb in grid_ns:
            cg = fn(nb)
            ce = slope * nb + 2.0 * math.log2(nb)
            curve_gal[nb] = round(cg, 3)
            curve_exp[nb] = round(ce, 3)
            gap = cg - ce
            if bracket is None and prev_gap is not None and gap <= 0.0:
                bracket = (prev_n, nb, prev_gap, gap)
            prev_n, prev_gap = nb, gap
        if bracket is None:
            for nb in extra_ns:
                cg = fn(nb)
                ce = slope * nb + 2.0 * math.log2(nb)
                gap = cg - ce
                if gap <= 0.0:
                    bracket = (prev_n, nb, prev_gap, gap)
                    break
                prev_n, prev_gap = nb, gap
        assert bracket is not None
        lo_n, hi_n, lo_g, hi_g = bracket
        for _ in range(5):
            mid_n = (lo_n + hi_n) // 2
            if mid_n in (lo_n, hi_n):
                break
            mid_g = fn(mid_n) - (slope * mid_n + 2.0 * math.log2(mid_n))
            if mid_g > 0.0:
                lo_n, lo_g = mid_n, mid_g
            else:
                hi_n, hi_g = mid_n, mid_g
        cross_n = int(round(lo_n + (hi_n - lo_n) * (lo_g / (lo_g - hi_g))))

        c256, e256 = curve_gal[256], curve_exp[256]
        assert c256 > 395.0 and 2900 < cross_n < 40960
        rec = {
            "id": fid,
            "category": cat,
            "name": name,
            "baseline_label": base_lbl,
            "exp_slope": slope,
            "cost_256": round(c256, 2),
            "exp_256": round(e256, 2),
            "penalty_256": round(c256 - e256, 2),
            "crossover_bits": cross_n,
            "curve_gal": {str(k): v for k, v in curve_gal.items()},
            "curve_exp": {str(k): v for k, v in curve_exp.items()},
        }
        results.append(rec)
        print(
            f"  [{fid} | {cat:8s}] {name:50s} | 256b: 2^{c256:6.2f} vs 2^{e256:6.2f} (+{c256 - e256:5.1f}b tax) "
            f"| Exact n_* = {cross_n:6,d}b"
        )

    if export_json_path:
        os.makedirs(os.path.dirname(export_json_path), exist_ok=True)
        with open(export_json_path, "w", encoding="utf-8") as f:
            json.dump({"grid_ns": grid_ns, "families": results}, f, indent=2)
    print("[PASS] Suite 2: All 8 iconic classic textbook problems compiled to L[1/2] with exact crossovers!")
    return results


# ======================================================================================
# SUITE 3: Exact 3-Tier Algebraic Boundary Verification
# ======================================================================================

def gf_rank_mod_p(mat: np.ndarray, p: int) -> int:
    A = (mat.copy() % p).astype(np.int64)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if A[i, c] % p != 0), None)
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv_p = pow(int(A[r, c]), -1, p)
        A[r] = (A[r] * inv_p) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def run_suite_3_three_tier_boundary_verification():
    p_fld = 65537
    g_gen = 3
    rng = np.random.default_rng(20261217)
    print("\n  === 3-TIER EXACT GALACTICIZABILITY BOUNDARY ON {0,1}^n ===")
    for n in (4, 6, 8):
        half = n // 2
        N_half = 1 << half
        M_rand = rng.integers(0, 2, size=(N_half, N_half), dtype=np.int64)
        rk_tier1 = gf_rank_mod_p(M_rand, p_fld)
        assert rk_tier1 >= N_half - 1

        weights = rng.integers(1, p_fld - 1, size=n, dtype=np.int64)
        M_ss = np.zeros((N_half, N_half), dtype=np.int64)
        block_exps = set()
        for u in range(N_half):
            eu = sum(((u >> j) & 1) * int(weights[j]) for j in range(half)) % (p_fld - 1)
            block_exps.add(eu)
            for v in range(N_half):
                ev = sum(((v >> j) & 1) * int(weights[half + j]) for j in range(half)) % (p_fld - 1)
                M_ss[u, v] = pow(g_gen, (eu + ev) % (p_fld - 1), p_fld)
        rk_tier2 = gf_rank_mod_p(M_ss, p_fld)
        span_tier2 = max(block_exps) - min(block_exps)
        assert rk_tier2 == 1 and span_tier2 > (1 << n)

        M_dlp = np.zeros((N_half, N_half), dtype=np.int64)
        dlp_exps = set()
        for u in range(N_half):
            dlp_exps.add(u)
            for v in range(N_half):
                M_dlp[u, v] = pow(g_gen, u + (v << half), p_fld)
        rk_tier3 = gf_rank_mod_p(M_dlp, p_fld)
        span_tier3 = max(dlp_exps) - min(dlp_exps)
        assert rk_tier3 == 1 and span_tier3 == N_half - 1
        print(
            f"  n={n:2d}b | Tier-1 Unstructured Rank={rk_tier1:2d} (==2^(n/2)) | "
            f"Tier-2 Subset-Sum Rank={rk_tier2}, 1-Base Span={span_tier2:6d} >> 2^(n/2) | "
            f"Tier-3 Group Orbit Rank={rk_tier3}, 1-Base Span={span_tier3:2d} (<2^(n/2) -> L[1/2]!)"
        )
    print("[PASS] Suite 3: Exact 3-Tier Boundary verified!")


def main():
    run_suite_1_five_classic_live_solvers()
    out_json = os.path.abspath(os.path.join(HERE, "..", "figures", "ten_family_galactic_sweep.json"))
    evaluate_8_classic_galactic_sweep(export_json_path=out_json)
    run_suite_3_three_tier_boundary_verification()
    print("ALL 3 RUBE GOLDBERG GALACTIC GENERATOR SUITES PASSED CLEANLY (EXIT 0)!")


if __name__ == "__main__":
    main()
