#!/usr/bin/env python3
"""
Self-contained Neyman-Pearson Sparse Smolyak & Stage-14 ECDLP Cost Core
(`ai_galactic_algorithms/scripts/smolyak_ecdlp_core.py`).

Eliminates all external relative imports so `ai_galactic_algorithms/` runs 100% standalone
in any isolated directory using only Python stdlib + NumPy and `gp9_rules_cache.json`.
"""
from __future__ import annotations
import cmath
import json
import math
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GP9_JSON_PATH = os.path.join(HERE, "gp9_rules_cache.json")
HADAMARD_REM8_TABLE = (0, 4, 4, 6, 8, 10, 10, 12)
_HYBRID_AXIS_CACHE: dict[tuple[float, float, float], tuple[float, list[float], list[float]]] = {}
_GP9_LOADED: tuple | None = None


def closed_form_hadamard_4xa_norm(a: int) -> int:
    assert a >= 1
    return 12 * (a // 8) + HADAMARD_REM8_TABLE[a % 8]


def pure_y_kiltz61_degree_coeff(a: int, H_y: float) -> float:
    if a % 2 == 0:
        return (0.5 * a * a + a) * (H_y * H_y) + a * H_y
    return (0.5 * a * a + a - 0.5) * (H_y * H_y) + (a + 1.0) * H_y


def log2_pure_y_kiltz61_degree(a: int, lb_dig: float) -> float:
    c2 = (0.5 * a * a + a) if (a % 2 == 0) else (0.5 * a * a + a - 0.5)
    c1 = float(a) if (a % 2 == 0) else (a + 1.0)
    return 2.0 * lb_dig + math.log2(c2 + c1 * (2.0 ** (-lb_dig)))


def load_certified_gp9_rules() -> tuple[list[tuple[np.ndarray, np.ndarray]], list[dict[int, float]]]:
    global _GP9_LOADED
    if _GP9_LOADED is not None:
        return _GP9_LOADED
    with open(GP9_JSON_PATH, "r", encoding="utf-8") as f:
        raw = json.load(f)
    float_rules = [(np.array(zs, dtype=np.float64), np.array(ws, dtype=np.float64)) for zs, ws in raw["float_rules"]]
    taus_by_r = [{int(k): float(v) for k, v in td.items()} for td in raw["taus_by_r"]]
    _GP9_LOADED = (float_rules, taus_by_r)
    return _GP9_LOADED


def jacobi_K_and_theta_ratio_from_at(t0: float):
    e2 = math.exp(-2.0 * t0)
    sk = (1.0 - e2) / (1.0 + e2)
    sqrt_1_minus_m = math.sqrt((2.0 * e2 / (1.0 + e2)) * (1.0 + sk) * (1.0 + sk * sk))

    def agm_from_b(b0: float) -> float:
        a, b = 1.0, max(1e-300, b0)
        for _ in range(35):
            a, b = 0.5 * (a + b), math.sqrt(a * b)
            if abs(a - b) <= 1e-15 * a:
                break
        return 0.5 * math.pi / a

    K_val = agm_from_b(sqrt_1_minus_m)
    Kp_val = agm_from_b(sk * sk)
    q = math.exp(-math.pi * Kp_val / K_val)

    def phi_and_dphi_u(u: complex) -> tuple[complex, complex]:
        num, dnum = 0j, 0j
        for n in range(25):
            qn = q ** ((n + 0.5) ** 2)
            if qn < 1e-30:
                break
            sg, k = (-1.0 if (n & 1) else 1.0), 2 * n + 1
            num += sg * qn * cmath.sin(k * u)
            dnum += sg * qn * k * cmath.cos(k * u)
        den, dden = 1.0 + 0j, 0j
        for n in range(1, 25):
            qn = q ** (n * n)
            if qn < 1e-30:
                break
            sg, k = (-1.0 if (n & 1) else 1.0), 2 * n
            den += 2.0 * sg * qn * cmath.cos(k * u)
            dden -= 2.0 * sg * qn * k * cmath.sin(k * u)
        return (2.0 * num) / den, 2.0 * (dnum * den - num * dden) / (den * den)

    return K_val, Kp_val, q, phi_and_dphi_u


def exact_real_axis_lipschitz_bounds(
    log2_L: float,
    t0_m: float,
    float_rules: list[tuple[np.ndarray, np.ndarray]],
    max_r_real: int = 3,
    N_tau: int = 16384,
) -> tuple[list[float], list[float]]:
    lnL = max(1.0, log2_L) * math.log(2.0)
    t0 = min(14.5, t0_m * 0.5 * lnL)
    _, _, _, phi_fn = jacobi_K_and_theta_ratio_from_at(t0)

    L_PSI = 0.3259
    PEAK_PSI = 1.0 / math.sqrt(2.0 * math.pi * math.e)

    tau_min, tau_max = -38.0, lnL + 8.0
    taus = np.linspace(tau_min, tau_max, N_tau + 1, dtype=np.float64)
    h_tau = (tau_max - tau_min) / float(N_tau)
    sp = math.sqrt(math.pi)
    I_grid = np.array(
        [
            0.5 * (
                (1.0 if t > 6.0 else math.erf(sp * math.exp(t)))
                - (1.0 if (t - lnL) > 6.0 else math.erf(sp * math.exp(t - lnL)))
            )
            for t in taus
        ],
        dtype=np.float64,
    )

    Q_grids, S_Ws = [], []
    for r in range(max_r_real + 1):
        zs, ws = float_rules[r]
        us, Ws = [], []
        for z, w in zip(zs, ws):
            fz = float(z)
            wd_c, dw_c = phi_fn(complex(math.asin(fz), 0.0))
            wd, dw = wd_c.real, dw_c.real
            u_val = (lnL / 2.0) * (1.0 + 0.5 * math.log((1.0 + wd) / (1.0 - wd)) / t0)
            du_dz = (lnL / (2.0 * t0)) * dw / (math.sqrt(1.0 - fz * fz) * (1.0 - wd * wd))
            us.append(u_val)
            Ws.append(float(w) * du_dz)
        us_arr = np.array(us, dtype=np.float64)
        Ws_arr = np.array(Ws, dtype=np.float64)
        S_Ws.append(float(np.sum(Ws_arr)))
        diff = taus[:, None] - us_arr[None, :]
        y_mat = np.exp(np.clip(diff, -60.0, 10.0))
        psi_mat = np.where((diff > 6.0) | (diff < -55.0), 0.0, y_mat * np.exp(-math.pi * y_mat * y_mat))
        Q_grids.append(psi_mat @ Ws_arr)

    U_rem_real, U_del_real = [], []
    tail_exp = math.exp(tau_min)
    for r in range(max_r_real + 1):
        rem_grid = np.abs(I_grid - Q_grids[r])
        lip_rem = PEAK_PSI + L_PSI * S_Ws[r]
        tail_rem = max(lnL, S_Ws[r]) * tail_exp
        U_rem_real.append(max(tail_rem, float(np.max(rem_grid)) + 0.5 * h_tau * lip_rem + 1e-5))
        if r == 0:
            U_del_real.append(S_Ws[0] * PEAK_PSI + 1e-5)
        else:
            del_grid = np.abs(Q_grids[r] - Q_grids[r - 1])
            lip_del = L_PSI * (S_Ws[r] + S_Ws[r - 1])
            tail_del = max(S_Ws[r], S_Ws[r - 1]) * tail_exp
            U_del_real.append(max(tail_del, float(np.max(del_grid)) + 0.5 * h_tau * lip_del + 1e-5))
    return U_rem_real, U_del_real


def compute_axis_lipschitz_stieltjes_bounds(
    log2_L: float,
    eps_b: float,
    t0_m: float,
    float_rules: list[tuple[np.ndarray, np.ndarray]],
    taus_by_r: list[dict[int, float]],
) -> tuple[float, list[float], list[float]]:
    key = (round(log2_L, 4), round(eps_b, 5), round(t0_m, 5))
    if key in _HYBRID_AXIS_CACHE:
        return _HYBRID_AXIS_CACHE[key]

    lnL = max(1.0, log2_L) * math.log(2.0)
    strip_half = (1.0 - eps_b) * math.pi / 4.0
    t0 = min(14.0, t0_m * 0.5 * lnL)
    Kv, Kpv, _, phi_fn = jacobi_K_and_theta_ratio_from_at(t0)

    frac_cap = min(0.996, 0.999 * (1.0 - eps_b) * (2.0 * t0 / lnL))
    lo_a, hi_a = 0.05, frac_cap
    test_angs = np.concatenate([np.geomspace(1e-7, 0.04, 64), np.linspace(0.04, 0.5 * math.pi, 257)])
    for _ in range(26):
        mid = 0.5 * (lo_a + hi_a)
        rt = math.exp(mid * math.pi * Kpv / (4.0 * Kv))
        ch, sh = 0.5 * (rt + 1.0 / rt), 0.5 * (rt - 1.0 / rt)
        ok = True
        for ang in test_angs:
            z = complex(ch * math.cos(float(ang)), sh * math.sin(float(ang)))
            wd, _ = phi_fn(cmath.asin(z))
            if abs(wd) >= 1.0 - 1e-11 or abs((lnL / 2.0) * (0.5 * cmath.log((1.0 + wd) / (1.0 - wd)).imag / t0)) > strip_half:
                ok = False
                break
        if ok:
            lo_a = mid
        else:
            hi_a = mid

    rho = math.exp(0.9995 * lo_a * math.pi * Kpv / (4.0 * Kv))
    l2r = math.log2(rho)
    ch, sh = 0.5 * (rho + 1.0 / rho), 0.5 * (rho - 1.0 / rho)
    N_ang, M_sub = 1024, 32
    N_fft = N_ang * M_sub
    dth = 2.0 * math.pi / float(N_ang)
    ths = np.arange(N_ang, dtype=np.float64) * dth
    re_u = np.empty(N_ang, dtype=np.float64)
    im_u = np.empty(N_ang, dtype=np.float64)
    du_dz_abs = np.empty(N_ang, dtype=np.float64)
    for idx, th in enumerate(ths):
        z = complex(ch * math.cos(th), sh * math.sin(th))
        wd, dw = phi_fn(cmath.asin(z))
        uv = (lnL / 2.0) * (1.0 + 0.5 * cmath.log((1.0 + wd) / (1.0 - wd)) / t0)
        re_u[idx] = uv.real
        im_u[idx] = uv.imag
        du_dz_abs[idx] = abs((lnL / (2.0 * t0)) * dw / (cmath.sqrt(1.0 - z * z) * (1.0 - wd * wd)))

    cs2 = np.cos(2.0 * im_u)
    taus = np.linspace(-10.0, lnL + 10.0, 512)
    diff = taus[:, None] - re_u[None, :]
    ym = np.exp(np.clip(diff, -50.0, 15.0))
    g_mat = np.where(diff > 12.0, 0.0, ym * np.exp(-math.pi * cs2[None, :] * ym * ym)) * du_dz_abs[None, :]
    g_darboux = np.maximum(g_mat, np.roll(g_mat, -1, axis=1))

    def rigorous_fft_bin_envelope(coeff_dict: dict[int, float], scale_b: int, tail_const: float) -> np.ndarray:
        ks = sorted(coeff_dict.keys())
        k_cut = ks[-1]
        spec = np.zeros(N_fft, dtype=np.complex128)
        for k in ks:
            spec[k] = coeff_dict[k] * (2.0 ** (scale_b - k * l2r))
        vals_abs = np.abs(np.fft.fft(spec))
        ez_sup = float(np.max(vals_abs)) / math.cos(math.pi * k_cut / float(N_fft))
        sub_pad = (math.pi * k_cut / float(N_fft)) * ez_sup
        tail_sc = tail_const * (2.0 ** (scale_b - (k_cut + 2) * l2r)) / (1.0 - 1.0 / (rho * rho))
        reshaped = vals_abs.reshape(N_ang, M_sub)
        right_ep = np.roll(reshaped[:, 0], -1)
        bin_max = np.maximum(np.max(reshaped, axis=1), right_ep)
        return bin_max + sub_pad + tail_sc

    U_rem_c = []
    for r, td in enumerate(taus_by_r):
        ep1 = 2 if r == 0 else (6 if r == 1 else 3 * (1 << r))
        scale_b = int(math.floor(ep1 * l2r))
        om_bins = rigorous_fft_bin_envelope(td, scale_b, 2.05)
        ub_sc = 1.04 * float(np.max(g_darboux @ om_bins)) * dth / math.pi
        U_rem_c.append(math.ldexp(ub_sc, -scale_b))

    U_del_c = [0.5 + U_rem_c[0]]
    for r in range(1, len(taus_by_r)):
        td_prev, td_cur = taus_by_r[r - 1], taus_by_r[r]
        ep1_prev = 2 if (r - 1) == 0 else (6 if (r - 1) == 1 else 3 * (r and (1 << (r - 1))))
        scale_b = int(math.floor(ep1_prev * l2r))
        diff_d = {k: td_prev[k] - td_cur.get(k, 0.0) for k in td_prev}
        om_diff_bins = rigorous_fft_bin_envelope(diff_d, scale_b, 4.05)
        ub_d_sc = 1.04 * float(np.max(g_darboux @ om_diff_bins)) * dth / math.pi
        U_del_c.append(min(U_rem_c[r - 1] + U_rem_c[r], math.ldexp(ub_d_sc, -scale_b)))

    K_cert = 1.04 * float(np.max(np.sum(g_darboux, axis=1))) * dth / math.pi
    ep1_10 = 3 * (1 << 10)
    u_rem_10 = K_cert * 2.05 * (2.0 ** (-ep1_10 * l2r)) / (1.0 - 1.0 / (rho * rho))
    U_rem_c.append(u_rem_10)
    U_del_c.append(U_rem_c[9] + u_rem_10)

    ur_real, ud_real = exact_real_axis_lipschitz_bounds(log2_L, t0_m, float_rules, max_r_real=3)
    for r in range(len(ur_real)):
        U_rem_c[r] = min(U_rem_c[r], ur_real[r])
        U_del_c[r] = min(U_del_c[r], ud_real[r])

    res = (l2r, U_rem_c, U_del_c)
    _HYBRID_AXIS_CACHE[key] = res
    return res


def certified_neyman_pearson_smolyak_log2_pts(
    log2_Ls: list[float],
    Lam_req: float,
    float_rules: list[tuple[np.ndarray, np.ndarray]],
    taus_by_r: list[dict[int, float]],
    eps_y: float = 0.012,
    t0_y: float = 0.9985,
    eps_th: float = 0.012,
    t0_th: float = 0.9985,
    lam_knap: float = 1.00,
    SCALE: int = 64,
) -> tuple[float, float, int]:
    d_dim = len(log2_Ls)
    ax_cache: dict[tuple[float, float, float], tuple[float, list[float], list[float]]] = {}
    axis_data = []
    for idx, l2L in enumerate(log2_Ls):
        ep_k, t0_k = (eps_y, t0_y) if idx < max(1, d_dim - 4) else (eps_th, t0_th)
        ck = (round(float(l2L), 12), ep_k, t0_k)
        if ck not in ax_cache:
            ax_cache[ck] = compute_axis_lipschitz_stieltjes_bounds(l2L, ep_k, t0_k, float_rules, taus_by_r)
        axis_data.append(ax_cache[ck])

    per_ws, per_l2_ur, per_l2_ud, per_l2_mu = [], [], [], []
    target_axis_l2 = -Lam_req - math.log2(max(2, d_dim)) - 24.0
    for l2r, u_rem, u_del in axis_data:
        l2_ur = [math.log2(max(1e-300, v)) for v in u_rem]
        l2_ud = [math.log2(max(1e-300, v)) for v in u_del]
        r_ex = 11
        while l2_ud[-1] > target_axis_l2 or r_ex < 16:
            ep1 = 3 * (1 << r_ex)
            l2_gl = 5.0 - ep1 * l2r
            l2_prev = l2_ur[-1]
            l2_ur.append(l2_gl)
            l2_ud.append(max(l2_prev, l2_gl) + math.log2(1.0 + 2.0 ** (-abs(l2_prev - l2_gl))))
            r_ex += 1
        l2_mults = [0.0] + [
            float(r) if r <= 10 else (math.log2(3.0) + float(r - 1)) for r in range(1, len(l2_ud))
        ]
        ws = [0]
        l2_u0 = l2_ud[0]
        for r in range(1, len(l2_ud)):
            gb = max(0.05, l2_u0 - l2_ud[r]) + lam_knap * l2_mults[r]
            ws.append(max(ws[-1] + 1, int(round(SCALE * gb))))
        per_ws.append(ws)
        per_l2_ur.append(l2_ur)
        per_l2_ud.append(l2_ud)
        per_l2_mu.append(l2_mults)

    w_req_max = max(
        next(w for w, lud in zip(ws, l2_ud) if lud <= -Lam_req - math.log2(max(2, d_dim)) - 6.0)
        for ws, l2_ud in zip(per_ws, per_l2_ud)
    )
    B_cap = int(w_req_max + math.ceil(SCALE * d_dim * (24.0 + 6.0 * max(0.0, lam_knap))))
    ws0, l2_ur0, l2_mu0 = per_ws[0], per_l2_ur[0], per_l2_mu[0]

    b_grid = np.arange(B_cap + 1, dtype=np.int64)
    l2_err_dp = np.asarray(l2_ur0, dtype=np.float64)[np.searchsorted(ws0, b_grid, side="right") - 1]
    l2_cnt_dp = np.full(B_cap + 1, -np.inf, dtype=np.float64)
    for w, l2_m in zip(ws0, l2_mu0):
        if w <= B_cap:
            l2_cnt_dp[w] = np.logaddexp2(l2_cnt_dp[w], 2.0 + l2_m)

    for k in range(1, d_dim):
        wsk, l2_urk, l2_udk, l2_muk = per_ws[k], per_l2_ur[k], per_l2_ud[k], per_l2_mu[k]
        new_l2_err = -float(k) + np.asarray(l2_urk, dtype=np.float64)[np.searchsorted(wsk, b_grid, side="right") - 1]
        for r, w in enumerate(wsk):
            if w <= B_cap:
                new_l2_err[w:] = np.logaddexp2(new_l2_err[w:], l2_err_dp[: B_cap + 1 - w] + l2_udk[r])
        l2_err_dp = new_l2_err + 1e-11

        new_l2_cnt = np.full(B_cap + 1, -np.inf, dtype=np.float64)
        for w, l2_m in zip(wsk, l2_muk):
            if w <= B_cap:
                new_l2_cnt[w:] = np.logaddexp2(new_l2_cnt[w:], l2_cnt_dp[: B_cap + 1 - w] + (2.0 + l2_m))
        l2_cnt_dp = new_l2_cnt

    vbs = np.where(l2_err_dp <= -Lam_req)[0]
    assert len(vbs) > 0, f"B_cap={B_cap} insufficient for Lam_req={Lam_req}"
    B_star = int(vbs[0])
    max_r = max(max(r for r, w in enumerate(ws) if w <= B_star) for ws in per_ws)
    cert_err_l2 = float(l2_err_dp[B_star])
    win_l2 = float(np.logaddexp2.reduce(l2_cnt_dp[: B_star + 1]))
    return win_l2, cert_err_l2, max_r


def compute_stage14_ecdlp_cost_general_n(
    n_bits: int,
    a: int,
    stage: str,
    float_rules: list[tuple[np.ndarray, np.ndarray]],
    taus_by_r: list[dict[int, float]],
    scale_dp: int = 64,
) -> dict:
    n_b = float(n_bits)
    lb = n_b / float(a)
    lb_dig = lb - 1.0
    inv_H_y = 2.0 ** (-lb_dig)
    had_coeff = 4.0 * a + float(closed_form_hadamard_4xa_norm(a))

    s_pair_n0 = log2_pure_y_kiltz61_degree(a, lb_dig)
    q_coeff_crt = 0.5 * (a * a + a) + 2.0 * a
    s_pair_crt = math.log2(q_coeff_crt) + 2.0 * lb_dig

    if stage == "inner":
        c_K = float(a)
        br_bits = 4.0 * max(0, a - 2) + 12.0
        log2_K = math.log2(c_K) + 2.0 * lb_dig
        s_sing_crt = 0.5 * (log2_K + 1.0) + math.log2(8.0 * a) + lb_dig
        s_sing_n0 = 0.5 * (log2_K + 1.0) + math.log2(had_coeff) + lb_dig
        l2L_theta = 0.5 * log2_K + 1.55
    else:
        c_K = 0.5 * a * (a - 1) + 2.0 * a * a + 4.0 * a
        br_bits = a * math.log2(192.0)
        log2_K = math.log2(c_K) + 2.0 * lb_dig
        sym_M_coeff = math.sqrt(c_K) + 0.5 * a
        l2_M_theta = math.log2(sym_M_coeff) + lb_dig + math.log2(1.0 + inv_H_y / sym_M_coeff)
        s_sing_crt = l2_M_theta + math.log2(8.0 * a) + lb_dig
        s_sing_n0 = l2_M_theta + math.log2(had_coeff) + lb_dig
        l2L_theta = (l2_M_theta + 1.0) + math.log2(1.0 + 2.0 ** (-l2_M_theta - 1.0))

    log2_W_n0 = max(s_pair_n0, s_sing_n0) + math.log2(1.0 + 2.0 ** (-abs(s_pair_n0 - s_sing_n0)))
    log2_W_crt = max(s_pair_crt, s_sing_crt) + math.log2(1.0 + 2.0 ** (-abs(s_pair_crt - s_sing_crt)))
    log2_N0 = log2_K + log2_W_n0 + math.log2(1.0 + 11.0 * (2.0 ** (-log2_W_n0)))

    log2_MF = 0.5 * log2_N0 + 0.5
    l2_t1 = math.log2(0.5 * n_b) + log2_W_crt
    l2_t2 = 2.0 + log2_K + math.log2(log2_MF)
    log2_log2_UZ = max(l2_t1, l2_t2) + math.log2(1.0 + 2.0 ** (-abs(l2_t1 - l2_t2)))
    l2_LU = math.log2(math.log(2.0)) + log2_log2_UZ
    ln_LU = l2_LU * math.log(2.0)

    lx = math.log2(1.0 + 0.6 / ln_LU) + l2_LU
    ln_X = lx * math.log(2.0)
    log2_crt = 2.0 * lx - math.log2(8.0 * ln_X) + math.log2(1.0 + 3.0 / ln_X)

    log2_Ls = [lb] * a + [l2L_theta] * 4
    s_rank = a + 4
    Lam0 = math.ceil(l2_LU) + s_rank * (math.ceil(lb) + 3) + 24

    win, cert_err_l2, max_r = certified_neyman_pearson_smolyak_log2_pts(
        log2_Ls, float(Lam0), float_rules, taus_by_r, SCALE=scale_dp
    )
    assert cert_err_l2 <= -float(Lam0) + 1e-9
    lat = 4.0 * s_rank
    tot_stage = math.log2(a) + log2_N0 + log2_crt + win + lat + br_bits
    return {
        "n": n_bits,
        "a": a,
        "log2_B": round(lb, 2),
        "N0": log2_N0,
        "CRT": log2_crt,
        "alg": log2_N0 + log2_crt,
        "win": win,
        "lat": lat,
        "br": br_bits,
        "box_bits": math.log2(a),
        "Lam0": Lam0,
        "max_r": max_r,
        "stage_tot": tot_stage,
    }


def count_q8_4hit_probes_general_n_log2(n_bits: int) -> float:
    target_bits = 2.0 * float(n_bits) + 1.0
    l2p, wc_tot, rc = 0.0, 0, 5
    while l2p < target_bits:
        if all(rc % k != 0 for k in range(3, int(rc ** 0.5) + 1, 2)):
            p_r = 10 if rc == 5 else (11 if rc == 7 else (3 + (rc + 3) // 2 + (rc - 2) // 4 + 2))
            wc_tot += p_r
            l2p += math.log2(rc)
        rc += 2
    return math.log2(wc_tot)
