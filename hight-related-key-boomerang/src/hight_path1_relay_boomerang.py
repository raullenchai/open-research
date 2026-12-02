#!/usr/bin/env python3
"""Path 1: Multi-byte non-MSB relay-cancellation related-key boomerang search for ISO/IEC 18033-3 HIGHT.

All internal arrays (X0..X7, MK0..MK15) use ascending index order.
Public cipher reference calls reverse MK/block bytes per hight_cipher.py conventions.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes as C
from fractions import Fraction
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import random
import subprocess
import time

import numpy as np
from ortools.sat.python import cp_model

import hight_cipher as hc
from hight_32r_early_abort_kr import Expressions
from hight_rk_cpsat import concrete_pair, key_index, xdp_add

HERE = Path(__file__).resolve().parent
MASK64 = (1 << 64) - 1

XDP_TABLE = [
    (a0, b0, c0, a1, b1, c1, int(not a0 == b0 == c0))
    for a0, b0, c0, a1, b1, c1 in itertools.product(range(2), repeat=6)
    if not a0 == b0 == c0 or a1 ^ b1 ^ c1 == a0
]

XDP_LIN_TABLE = []
for _a0, _b0, _c0, _a1, _b1, _c1 in itertools.product(range(2), repeat=6):
    if not _a0 == _b0 == _c0 or _a1 ^ _b1 ^ _c1 == _a0:
        XDP_LIN_TABLE.append((0, _a0, _b0, _c0, _a1, _b1, _c1, int(not _a0 == _b0 == _c0)))
    if _c1 == (_a1 ^ _b1):
        XDP_LIN_TABLE.append((1, _a0, _b0, _c0, _a1, _b1, _c1, 0))


def xor_bytes(a, b):
    return [x ^ y for x, y in zip(a, b)]


def wilson_ci(hits, total):
    if total <= 0:
        return [0.0, 1.0]
    p = hits / total
    z = 1.959963984540054
    denom = 1.0 + z * z / total
    mid = (p + z * z / (2.0 * total)) / denom
    rad = z * math.sqrt(p * (1.0 - p) / total + z * z / (4.0 * total * total)) / denom
    return [max(0.0, mid - rad), min(1.0, mid + rad)]


def scan_oriented_geometries(rounds, orient, k_min=1, k_max=4, top_n=24, seconds=10.0):
    """Stage 1: Truncated byte-activity CP-SAT scan for relay zero-window geometries."""
    m = cp_model.CpModel()
    start = m.new_int_var(0, 32 - rounds, "start")
    act_mk = [m.new_bool_var(f"mk_{i}") for i in range(16)]
    m.add(sum(act_mk) >= k_min)
    m.add(sum(act_mk) <= k_max)

    act_sk = []
    for t in range(4 * rounds):
        v = m.new_bool_var("")
        m.add_element(start, [act_mk[key_index(t + 4 * p)] for p in range(32 - rounds + 1)], v)
        act_sk.append(v)

    x = [m.new_bool_var(f"x0_{j}") for j in range(8)]
    states = [x]
    active_ops = []
    triples = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
    for step in range(rounds):
        y = x[:]
        for j in range(4):
            fx = x[2 * j]
            sk = act_sk[4 * step + j]
            if j % 2 == 0:
                t = m.new_bool_var("")
                m.add_allowed_assignments([fx, sk, t], triples)
                out = m.new_bool_var("")
                m.add_allowed_assignments([x[2 * j + 1], t, out], triples)
                op_act = m.new_bool_var("")
                m.add_max_equality(op_act, [x[2 * j + 1], t])
                active_ops.append(op_act)
                y[2 * j + 1] = out
            else:
                t = m.new_bool_var("")
                m.add_allowed_assignments([fx, sk, t], triples)
                op_act = m.new_bool_var("")
                m.add_max_equality(op_act, [fx, sk])
                active_ops.append(op_act)
                out = m.new_bool_var("")
                m.add_allowed_assignments([x[2 * j + 1], t, out], triples)
                y[2 * j + 1] = out
        is_31 = m.new_bool_var("")
        m.add(start + step == 31).only_enforce_if(is_31)
        m.add(start + step != 31).only_enforce_if(is_31.Not())
        nx = [m.new_bool_var("") for _ in range(8)]
        for i in range(8):
            m.add(nx[i] == y[(i - 1) % 8]).only_enforce_if(is_31.Not())
            m.add(nx[i] == y[i]).only_enforce_if(is_31)
        x = nx
        states.append(x)

    if orient == "E0":
        m.add(start <= 7)
        for b in states[-1]:
            m.add(b == 0)
        obj = 10 * sum(active_ops) + sum(states[0])
    elif orient == "E0_1act":
        m.add(start <= 7)
        m.add(sum(states[-1]) == 1)
        obj = 10 * sum(active_ops) + sum(states[0])
    elif orient == "E1":
        m.add(start + rounds >= 25)
        for b in states[0]:
            m.add(b == 0)
        obj = 10 * sum(active_ops) + sum(states[-1])
    elif orient == "E1_1act":
        m.add(start + rounds >= 25)
        m.add(sum(states[0]) == 1)
        obj = 10 * sum(active_ops) + sum(states[-1])
    else:
        raise ValueError(orient)

    m.minimize(obj)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.num_search_workers = 8
    solver.parameters.random_seed = 18033

    found = []
    seen = set()
    for _ in range(top_n):
        st = solver.solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            break
        sv = solver.value(start)
        s_tuple = tuple(i for i in range(16) if solver.value(act_mk[i]))
        zv = [int(all(solver.value(b) == 0 for b in st2)) for st2 in states]
        ops = sum(solver.value(v) for v in active_ops)
        ext = sum(solver.value(b) for b in (states[0] if orient.startswith("E0") else states[-1]))
        key = (sv, s_tuple, tuple(zv))
        if key not in seen:
            seen.add(key)
            found.append(
                dict(
                    orient=orient,
                    rounds=rounds,
                    start=sv,
                    stop=sv + rounds,
                    active_mk=list(s_tuple),
                    ops=int(ops),
                    ext_act=int(ext),
                    zeros=zv,
                )
            )
        b_start = m.new_bool_var("")
        m.add(start == sv).only_enforce_if(b_start)
        m.add(start != sv).only_enforce_if(b_start.Not())
        m.add(
            sum(act_mk[i] for i in s_tuple)
            + sum(1 - act_mk[i] for i in range(16) if i not in s_tuple)
            + b_start
            <= 16
        )
    return found


def compute_exact_weak_key_sets(start, rounds, dmk, dsk, lins=()):
    """Compute exact per-byte weak-key value subsets in {0..255} and total wk_bits."""
    valid_sets = {}
    wk_bits = 0.0
    lin_set = set(lins)
    for idx in range(16):
        ts = [t for t in range(4 * start, 4 * (start + rounds)) if key_index(t) == idx]
        dm = dmk[idx]
        need_lin = [t for t in ts if t in lin_set]
        if dm == 0 and not need_lin:
            continue
        vs = []
        for k in range(256):
            ok = True
            for t in ts:
                sk_a = (k + hc.DELTA[t]) & 255
                sk_b = ((k ^ dm) + hc.DELTA[t]) & 255
                if (sk_a ^ sk_b) != dsk[t - 4 * start]:
                    ok = False
                    break
                if t in need_lin and (sk_a & 0x7F) != 0:
                    ok = False
                    break
            if ok:
                vs.append(k)
        valid_sets[idx] = vs
        if not vs:
            return None, 999.0
        wk_bits += 8.0 - math.log2(len(vs))
    return valid_sets, wk_bits


def empirical_half_hull(trail, valid_sets, samples=200000, seed=18033):
    """Vectorized NumPy empirical trail & differential hull measurement in the weak-key class."""
    start = trail["start"]
    rounds = trail["rounds"]
    dmk = trail["dmk"]
    st0 = trail["states"][0]
    st_end = trail["states"][-1]
    rng = np.random.default_rng(seed)
    mk_arr = rng.integers(0, 256, (samples, 16), dtype=np.uint16)
    for idx, vs in valid_sets.items():
        choices = np.array(vs, dtype=np.uint16)
        mk_arr[:, idx] = choices[rng.integers(0, len(choices), samples)]
    mk2 = mk_arr ^ np.array(dmk, dtype=np.uint16)
    xa = rng.integers(0, 256, (samples, 8), dtype=np.uint16)
    xa_init = xa[:16].copy()
    mk_init = mk_arr[:16].copy()
    xb = xa ^ np.array(st0, dtype=np.uint16)
    f0 = np.array(hc.F0_TABLE, dtype=np.uint16)
    f1 = np.array(hc.F1_TABLE, dtype=np.uint16)
    alive = np.ones(samples, dtype=bool)
    for step in range(rounds):
        r = start + step
        for stv, kv in ((xa, mk_arr), (xb, mk2)):
            sk = [(kv[:, key_index(4 * r + j)] + hc.DELTA[4 * r + j]) & 255 for j in range(4)]
            stv[:, 1] = (stv[:, 1] + (f1[stv[:, 0]] ^ sk[0])) & 255
            stv[:, 3] ^= (f0[stv[:, 2]] + sk[1]) & 255
            stv[:, 5] = (stv[:, 5] + (f1[stv[:, 4]] ^ sk[2])) & 255
            stv[:, 7] ^= (f0[stv[:, 6]] + sk[3]) & 255
        if r != 31:
            xa = np.roll(xa, 1, axis=1)
            xb = np.roll(xb, 1, axis=1)
        alive &= np.all((xa ^ xb) == trail["states"][step + 1], axis=1)
    trail_hits = int(alive.sum())
    hull_hits = int(np.all((xa ^ xb) == st_end, axis=1).sum())
    # Cross-check 16 samples against pure-Python round_range
    for j in range(16):
        got = hc.round_range(
            bytes(map(int, xa_init[j])),
            bytes(reversed(list(map(int, mk_init[j])))),
            start,
            start + rounds,
        )
        assert list(got) == list(xa[j]), (j, list(got), list(xa[j]))
    return dict(
        samples=samples,
        trail_hits=trail_hits,
        hull_hits=hull_hits,
        trail_prob=trail_hits / samples,
        hull_prob=hull_hits / samples,
        trail_minus_log2=(-math.log2(trail_hits / samples) if trail_hits else None),
        hull_minus_log2=(-math.log2(hull_hits / samples) if hull_hits else None),
        hull_wilson95=wilson_ci(hull_hits, samples),
        reference_crosschecks=16,
    )


def solve_concrete_relay_job(job):
    """Stage 2: Concrete-pair-enforced bit-exact CP-SAT search on a candidate topology."""
    (
        orient,
        start,
        rounds,
        active_mk,
        z_pattern,
        allow_lin,
        max_lin,
        max_wk_proxy,
        only_khk_40,
        seconds,
        cpsat_workers,
    ) = job
    m = cp_model.CpModel()

    def byte():
        return [m.new_bool_var("") for _ in range(8)]

    def const(x):
        return [m.new_constant(x >> i & 1) for i in range(8)]

    def xor(*args):
        out = byte()
        for i in range(8):
            m.add_bool_xor([a[i] for a in args] + [out[i].Not()])
        return out

    def f(x, which):
        shifts = (1, 2, 7) if which == 0 else (3, 4, 6)
        return xor(*[[x[(i - r) % 8] for i in range(8)] for r in shifts])

    def actual_add(a, b):
        c = byte()
        carry = m.new_bool_var("")
        m.add(sum((1 << i) * (a[i] + b[i] - c[i]) for i in range(8)) == 256 * carry)
        return c

    weights = []

    def add_xdp(a, b):
        c = byte()
        m.add_bool_xor([a[0], b[0], c[0].Not()])
        for i in range(7):
            w = m.new_bool_var("")
            m.add_allowed_assignments([a[i], b[i], c[i], a[i + 1], b[i + 1], c[i + 1], w], XDP_TABLE)
            weights.append(w)
        return c

    def add_f0(a, b, lf):
        c = byte()
        m.add_bool_xor([a[0], b[0], c[0].Not()])
        for i in range(7):
            w = m.new_bool_var("")
            m.add_allowed_assignments([lf, a[i], b[i], c[i], a[i + 1], b[i + 1], c[i + 1], w], XDP_LIN_TABLE)
            weights.append(w)
        return c

    Sset = set(active_mk)
    dmk = [byte() if i in Sset else const(0) for i in range(16)]
    for i in active_mk:
        m.add(sum(dmk[i]) >= 1)
        if only_khk_40:
            # Restrict active bytes to {0x40, 0x80, 0xc0} (bits 0..5 == 0)
            for bit in range(6):
                m.add(dmk[i][bit] == 0)

    # Only instantiate k0[i] when i is in Sset or F0 linearization is allowed (or needed for concrete round_range)
    # Wait: concrete xa/xb needs all round subkeys sk0[t] = k0[idx] + DELTA[t], so keep k0[i] for active/used idx!
    used_idx = {key_index(t) for t in range(4 * start, 4 * (start + rounds))}
    k0 = [byte() if (i in Sset or i in used_idx) else const(0) for i in range(16)]
    k1 = [xor(a, b) if i in Sset else a for i, (a, b) in enumerate(zip(k0, dmk))]

    sk0, sk1, dsk, lin_flags = {}, {}, {}, {}
    for t in range(4 * start, 4 * (start + rounds)):
        idx = key_index(t)
        s0 = actual_add(k0[idx], const(hc.DELTA[t]))
        s1 = actual_add(k1[idx], const(hc.DELTA[t])) if idx in Sset else s0
        ds = xor(s0, s1)
        sk0[t], sk1[t], dsk[t] = s0, s1, ds
        if t % 2 == 1:
            if allow_lin:
                lf = m.new_bool_var("")
                for bit in range(7):
                    m.add(s0[bit] <= 1 - lf)
                    m.add(ds[bit] <= 1 - lf)
                lin_flags[t] = lf
            else:
                lin_flags[t] = m.new_constant(0)
    if allow_lin:
        m.add(sum(lin_flags.values()) <= max_lin)

    x = [byte() for _ in range(8)]
    states = [x]
    xa = [byte() for _ in range(8)]
    xa_init_vars = xa[:]
    xb = [xor(a, b) for a, b in zip(xa, x)]
    for r in range(start, start + rounds):
        y = x[:]
        y[1] = add_xdp(x[1], xor(f(x[0], 1), dsk[4 * r]))
        y[3] = xor(x[3], add_f0(f(x[2], 0), dsk[4 * r + 1], lin_flags[4 * r + 1]))
        y[5] = add_xdp(x[5], xor(f(x[4], 1), dsk[4 * r + 2]))
        y[7] = xor(x[7], add_f0(f(x[6], 0), dsk[4 * r + 3], lin_flags[4 * r + 3]))
        x = y[-1:] + y[:-1] if r != 31 else y
        states.append(x)

        ya = xa[:]
        ya[1] = actual_add(xa[1], xor(f(xa[0], 1), sk0[4 * r]))
        ya[3] = xor(xa[3], actual_add(f(xa[2], 0), sk0[4 * r + 1]))
        ya[5] = actual_add(xa[5], xor(f(xa[4], 1), sk0[4 * r + 2]))
        ya[7] = xor(xa[7], actual_add(f(xa[6], 0), sk0[4 * r + 3]))
        xa = ya[-1:] + ya[:-1] if r != 31 else ya

        yb = xb[:]
        yb[1] = actual_add(xb[1], xor(f(xb[0], 1), sk1[4 * r]))
        yb[3] = xor(xb[3], actual_add(f(xb[2], 0), sk1[4 * r + 1]))
        yb[5] = actual_add(xb[5], xor(f(xb[4], 1), sk1[4 * r + 2]))
        yb[7] = xor(xb[7], actual_add(f(xb[6], 0), sk1[4 * r + 3]))
        xb = yb[-1:] + yb[:-1] if r != 31 else yb

        for aa, bb, dd in zip(xa, xb, x):
            df = xor(aa, bb)
            for u, v in zip(df, dd):
                m.add(u == v)

    for zb, st in zip(z_pattern, states):
        if zb:
            for b in st:
                for v in b:
                    m.add(v == 0)

    if orient == "E0_1act":
        act_end = [m.new_bool_var("") for _ in range(8)]
        for j, b in enumerate(states[-1]):
            for v in b:
                m.add(v <= act_end[j])
        m.add(sum(act_end) <= 1)
    elif orient == "E1_1act":
        act_beg = [m.new_bool_var("") for _ in range(8)]
        for j, b in enumerate(states[0]):
            for v in b:
                m.add(v <= act_beg[j])
        m.add(sum(act_beg) <= 1)

    if max_wk_proxy is not None and allow_lin:
        lin_sum = sum(lin_flags.values())
        m.add(7 * lin_sum <= max_wk_proxy)

    obj_terms = 2 * sum(weights) + (7 * sum(lin_flags.values()) if allow_lin else 0)
    m.minimize(obj_terms)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.num_search_workers = cpsat_workers
    solver.parameters.random_seed = 18033
    st = solver.solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return dict(
            orient=orient,
            start=start,
            rounds=rounds,
            active_mk=list(active_mk),
            allow_lin=allow_lin,
            only_khk_40=only_khk_40,
            status=solver.status_name(st),
            seconds=round(solver.wall_time, 2),
        )

    val = lambda b: sum(solver.value(v) << i for i, v in enumerate(b))
    dmk_arr = [val(dmk[i]) for i in range(16)]
    dsk_arr = [val(dsk[t]) for t in range(4 * start, 4 * (start + rounds))]
    st_arr = [[val(b) for b in st2] for st2 in states]
    lins = [t for t, lf in lin_flags.items() if allow_lin and solver.value(lf)]
    w_data = int(sum(solver.value(w) for w in weights))
    # Direct round-by-round Python verification of the solved concrete witness
    k0_witness = [val(k0[i]) for i in range(16)]
    x0_witness = [val(v) for v in xa_init_vars]
    ka = bytes(reversed(k0_witness))
    kb = bytes(reversed(xor_bytes(k0_witness, dmk_arr)))
    pa, pb = bytes(x0_witness), bytes(xor_bytes(x0_witness, st_arr[0]))
    for step in range(rounds):
        r = start + step
        pa = hc.round_range(pa, ka, r, r + 1)
        pb = hc.round_range(pb, kb, r, r + 1)
        assert xor_bytes(list(pa), list(pb)) == st_arr[step + 1]
    cp = dict(status="VERIFIED", key=k0_witness, state=x0_witness, independently_verified=True)
    trail = dict(
        orient=orient,
        rounds=rounds,
        start=start,
        stop=start + rounds,
        active_mk=list(active_mk),
        dmk=dmk_arr,
        dsk=dsk_arr,
        states=st_arr,
        weight=w_data,
        lower_bound=solver.best_objective_bound / 2.0,
        status=solver.status_name(st),
        seconds=round(solver.wall_time, 2),
        allow_lin=allow_lin,
        only_khk_40=only_khk_40,
        lins=lins,
        concrete_pair=cp,
        realizable=True,
    )
    valid_sets, wk_bits = compute_exact_weak_key_sets(start, rounds, dmk_arr, dsk_arr, lins)
    trail["wk_bits"] = round(wk_bits, 4)
    trail["valid_set_sizes"] = {str(k): len(v) for k, v in valid_sets.items()} if valid_sets else {}
    trail["valid_sets"] = {str(k): v for k, v in valid_sets.items()} if valid_sets else {}
    if valid_sets and w_data <= 26:
        trail["empirical"] = empirical_half_hull(
            trail, valid_sets, samples=200000, seed=18033 + start * 37 + rounds + (1 if allow_lin else 0)
        )
    return trail


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phase", choices=["search", "all"], default="search")
    ap.add_argument("--seconds", type=float, default=12.0)
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args()

    t0 = time.monotonic()
    geoms = []
    for orient in ("E0", "E1", "E0_1act", "E1_1act"):
        for rounds in (11, 12, 13, 14):
            res = scan_oriented_geometries(rounds, orient, k_min=1, k_max=4, top_n=12, seconds=8.0)
            geoms.extend(res)

    # Deduplicate by (start, rounds, tuple(active_mk), tuple(zeros)) keeping first orient
    uniq = {}
    for g in geoms:
        k = (g["start"], g["rounds"], tuple(g["active_mk"]), tuple(g["zeros"]))
        if k not in uniq:
            uniq[k] = g

    top_geoms = []
    for orient, keep in (("E0", 4), ("E1", 4), ("E0_1act", 3), ("E1_1act", 3)):
        for r in (11, 12, 13):
            cands = [
                g for g in uniq.values()
                if g["orient"] == orient and g["rounds"] == r
            ]
            cands.sort(key=lambda g: (g["ops"], g["ext_act"], g["start"]))
            top_geoms.extend(cands[:keep])

    cpsat_workers = 8 if args.workers == 1 else max(1, 8 // args.workers)
    jobs = []
    for g in top_geoms:
        for allow_lin, max_lin, khk40 in [(False, 0, False)]:
            jobs.append((
                g["orient"],
                g["start"],
                g["rounds"],
                tuple(g["active_mk"]),
                tuple(g["zeros"]),
                allow_lin,
                max_lin,
                20,
                khk40,
                args.seconds,
                cpsat_workers,
            ))

    print(f"Stage 1 found {len(uniq)} unique geometries; running {len(jobs)} concrete Stage-2 jobs (workers={args.workers}, cpsat_workers={cpsat_workers})...", flush=True)
    from concurrent.futures import as_completed
    trails = []
    if args.workers == 1:
        for job in jobs:
            res = solve_concrete_relay_job(job)
            if res.get("realizable"):
                trails.append(res)
                emp = res.get("empirical", {})
                hlog = emp.get("hull_minus_log2")
                hstr = f"{hlog:.2f}" if hlog is not None else "n/a"
                print(
                    f"{res['orient']:7s} [{res['start']:2d},{res['stop']:2d}) R={res['rounds']} "
                    f"w={res['weight']:2d} wk={res['wk_bits']:5.2f}b lin={res['lins']} khk={res['only_khk_40']} "
                    f"hull={emp.get('hull_hits','-')}/{emp.get('samples','-')} (-{hstr}) "
                    f"dmk={[(i,hex(v)) for i,v in enumerate(res['dmk']) if v]} "
                    f"st0={res['states'][0]} stE={res['states'][-1]}",
                    flush=True,
                )
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(solve_concrete_relay_job, job) for job in jobs]
            for fut in as_completed(futs):
                res = fut.result()
                if res.get("realizable"):
                    trails.append(res)
                    emp = res.get("empirical", {})
                    hlog = emp.get("hull_minus_log2")
                    hstr = f"{hlog:.2f}" if hlog is not None else "n/a"
                    print(
                        f"{res['orient']:7s} [{res['start']:2d},{res['stop']:2d}) R={res['rounds']} "
                        f"w={res['weight']:2d} wk={res['wk_bits']:5.2f}b lin={res['lins']} khk={res['only_khk_40']} "
                        f"hull={emp.get('hull_hits','-')}/{emp.get('samples','-')} (-{hstr}) "
                        f"dmk={[(i,hex(v)) for i,v in enumerate(res['dmk']) if v]} "
                        f"st0={res['states'][0]} stE={res['states'][-1]}",
                        flush=True,
                    )

    out_path = HERE / "hight_path1_relay_boomerang_results.json"
    summary = dict(
        phase=args.phase,
        elapsed_seconds=round(time.monotonic() - t0, 2),
        geometries=top_geoms,
        trails=sorted(trails, key=lambda r: (r["rounds"], r["weight"], r["wk_bits"])),
    )
    out_path.write_text(json.dumps(summary, separators=(",", ":")) + "\n")
    print(f"Saved {len(trails)} verified realizable trails to {out_path} in {summary['elapsed_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
