#!/usr/bin/env python3
"""4-Byte Disjoint Subset CP-SAT Relay Search, Outer-Boundary Partition Tradeoffs,
and Multi-Cycle Hull Amplification Audit for 32-Round ISO/IEC 18033-3 HIGHT.

All internal arrays use ascending byte order: X0..X7, MK0..MK15.
Public hight_cipher reference calls reverse MK/block bytes per hight_cipher.py.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import ctypes as C
import json
import math
from pathlib import Path
import random
import time

import numpy as np
from ortools.sat.python import cp_model

import hight_cipher as hc
from hight_32r_early_abort_kr import Expressions
from hight_path1_relay_boomerang import (
    XDP_LIN_TABLE,
    XDP_TABLE,
    compute_exact_weak_key_sets,
    wilson_ci,
    xor_bytes,
)
from hight_rk_cpsat import key_index

HERE = Path(__file__).resolve().parent
LIB_PATH = HERE / "hight_path1_relay_verify.so"
OUT_JSON = (HERE.parent / "results" if (HERE.parent / "results").exists() else HERE) / "hight_32r_sub60_relay_results.json"
FLAGSHIP_JSON = (
    HERE / "hight_30r_flagship.json"
    if (HERE / "hight_30r_flagship.json").exists()
    else HERE.parent / "results" / "hight_30r_flagship.json"
)

SEED = 20261201
THREADS_C = 10


# ---------------------------------------------------------------------------
# Fast HIGHT Helpers & C11 Engine Bindings
# ---------------------------------------------------------------------------

def load_c_lib():
    if not LIB_PATH.exists():
        import subprocess
        subprocess.run(["cc", "-O3", "-shared", "-fPIC", str(HERE / "hight_path1_relay_verify.c"), "-o", str(LIB_PATH), "-lpthread"], check=True)
    lib = C.CDLL(str(LIB_PATH))
    u8p = C.POINTER(C.c_uint8)
    u16p = C.POINTER(C.c_uint16)
    u64p = C.POINTER(C.c_uint64)
    lib.hight_path1_diff_wk.argtypes = [
        C.c_int, C.c_int, u8p, u8p, u8p, u16p, u8p,
        C.c_uint64, C.c_uint64, C.c_int, C.c_uint64, u64p,
    ]
    lib.hight_path1_diff_wk.restype = C.c_int
    lib.hight_path1_boomerang_wk.argtypes = [
        C.c_int, C.c_int, C.c_int, u8p, u8p, u8p, u8p, u16p, u8p,
        C.c_uint64, C.c_uint64, C.c_int, C.c_uint64, u64p,
        C.c_void_p, C.c_int, C.POINTER(C.c_int),
    ]
    lib.hight_path1_boomerang_wk.restype = C.c_int
    return lib


def to_u8(arr):
    return (C.c_uint8 * len(arr))(*arr)


def build_wk_tables(valid_sets):
    counts = (C.c_uint16 * 16)()
    vals = (C.c_uint8 * (16 * 256))()
    for j in range(16):
        vs = valid_sets.get(str(j), valid_sets.get(j))
        if vs is not None and len(vs) < 256:
            counts[j] = len(vs)
            for idx, v in enumerate(vs):
                vals[j * 256 + idx] = v
        else:
            counts[j] = 0
    return counts, vals


def c_eval_diff(lib, start, rounds, dp, dmk, db, valid_sets, n_per_key, m_keys=128, seed=0x1337):
    if rounds == 0:
        assert dp == db
        return dict(
            mode="diff", start=start, rounds=0, hits=n_per_key * m_keys,
            total=n_per_key * m_keys, M_keys=m_keys, nz_keys=m_keys,
            prob=1.0, minus_log2=0.0, wilson95=[1.0, 1.0], seconds=0.0,
        )
    wk_c, wk_v = build_wk_tables(valid_sets)
    out = (C.c_uint64 * m_keys)()
    t0 = time.perf_counter()
    rc = lib.hight_path1_diff_wk(
        start, rounds, to_u8(dp), to_u8(dmk), to_u8(db),
        wk_c, wk_v, n_per_key, m_keys, THREADS_C, seed, out,
    )
    dt = time.perf_counter() - t0
    assert rc == 0, f"diff rc={rc}"
    arr = [int(out[i]) for i in range(m_keys)]
    hits = sum(arr)
    total = n_per_key * m_keys
    prob = hits / total
    return dict(
        mode="diff", start=start, rounds=rounds, hits=hits, total=total,
        M_keys=m_keys, nz_keys=sum(1 for h in arr if h > 0),
        prob=prob, minus_log2=(-math.log2(prob) if hits > 0 else None),
        wilson95=wilson_ci(hits, total), seconds=round(dt, 3),
    )


def c_eval_boom(lib, start, rounds, dp, dmk1, db, dmk2, valid_sets, n_per_key, m_keys=128, seed=0x2669):
    wk_c, wk_v = build_wk_tables(valid_sets)
    out = (C.c_uint64 * m_keys)()
    t0 = time.perf_counter()
    rc = lib.hight_path1_boomerang_wk(
        start, rounds, 0, to_u8(dp), to_u8(dmk1), to_u8(db), to_u8(dmk2),
        wk_c, wk_v, n_per_key, m_keys, THREADS_C, seed, out, None, 0, None,
    )
    dt = time.perf_counter() - t0
    assert rc == 0, f"boom rc={rc}"
    arr = [int(out[i]) for i in range(m_keys)]
    hits = sum(arr)
    total = n_per_key * m_keys
    prob = hits / total
    return dict(
        mode="boomerang", start=start, rounds=rounds, hits=hits, total=total,
        M_keys=m_keys, nz_keys=sum(1 for h in arr if h > 0),
        prob=prob, minus_log2=(-math.log2(prob) if hits > 0 else None),
        wilson95=wilson_ci(hits, total), seconds=round(dt, 3),
    )


def merge_and_verify_weak_sets(vs0, dmk1, vs1, dmk2):
    """Merge per-byte weak-key sets and verify non-emptiness and closure under both dMK1, dMK2."""
    merged = {}
    wk_bits = 0.0
    for idx in range(16):
        s0 = vs0.get(str(idx), vs0.get(idx))
        s1 = vs1.get(str(idx), vs1.get(idx))
        if s0 is None and s1 is None:
            continue
        if s0 is None:
            vals = list(s1)
        elif s1 is None:
            vals = list(s0)
        else:
            vals = sorted(set(s0) & set(s1))
        if not vals:
            return None, 999.0
        vset = set(vals)
        if {v ^ dmk1[idx] for v in vals} != vset:
            return None, 999.0
        if {v ^ dmk2[idx] for v in vals} != vset:
            return None, 999.0
        merged[str(idx)] = vals
        wk_bits += 8.0 - math.log2(len(vals))
    return merged, wk_bits


# ---------------------------------------------------------------------------
# Part 1: 4-Byte Disjoint Subset CP-SAT Search
# ---------------------------------------------------------------------------

def stage1_scan_window(job):
    """Truncated byte-activity CP-SAT scan for a single fixed (side, start, rounds, k_mode)."""
    side, start, rounds, k_mode, max_ops, max_sols = job
    m = cp_model.CpModel()
    act_mk = [m.new_bool_var(f"mk_{i}") for i in range(16)]
    if k_mode == "le3":
        m.add(sum(act_mk) >= 1)
        m.add(sum(act_mk) <= 3)
    else:
        m.add(sum(act_mk) == 4)

    act_sk = [act_mk[key_index(4 * start + t)] for t in range(4 * rounds)]
    x = [m.new_bool_var(f"x0_{j}") for j in range(8)]
    states = [x]
    active_ops = []
    triples = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
    for step in range(rounds):
        r = start + step
        y = x[:]
        for j in range(4):
            fx = x[2 * j]
            sk = act_sk[4 * step + j]
            t = m.new_bool_var("")
            m.add_allowed_assignments([fx, sk, t], triples)
            out = m.new_bool_var("")
            m.add_allowed_assignments([x[2 * j + 1], t, out], triples)
            op_act = m.new_bool_var("")
            m.add_max_equality(op_act, [x[2 * j + 1], t] if j % 2 == 0 else [fx, sk])
            active_ops.append(op_act)
            y[2 * j + 1] = out
        x = y[-1:] + y[:-1] if r != 31 else y
        states.append(x)

    m.add(sum(states[0]) <= 1)
    m.add(sum(states[-1]) <= 1)
    m.add(sum(active_ops) <= max_ops)
    if side == "E0":
        m.minimize(10 * sum(active_ops) + 3 * sum(states[0]) + sum(states[-1]))
    else:
        m.minimize(10 * sum(active_ops) + sum(states[0]) + 3 * sum(states[-1]))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 1.5
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = 18033

    found = []
    for _ in range(max_sols):
        st = solver.solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            break
        mk_tup = tuple(i for i in range(16) if solver.value(act_mk[i]))
        b0 = [int(solver.value(v)) for v in states[0]]
        bE = [int(solver.value(v)) for v in states[-1]]
        zv = [int(all(solver.value(b) == 0 for b in st2)) for st2 in states]
        ops = int(sum(solver.value(v) for v in active_ops))
        found.append(dict(
            side=side, start=start, stop=start + rounds, rounds=rounds,
            k_mode=k_mode, active_mk=list(mk_tup), ops=ops,
            beg_act=sum(b0), end_act=sum(bE),
            beg_mask=b0, end_mask=bE, zeros=zv,
        ))
        m.add(
            sum(act_mk[i] for i in mk_tup)
            + sum(1 - act_mk[i] for i in range(16) if i not in mk_tup)
            <= 15
        )
    return found


def solve_fixed_mk_geometry(side, start, rounds, active_mk):
    """Obtain optimal Stage-1 zero-pattern and boundary masks for an explicit active_mk tuple."""
    m = cp_model.CpModel()
    act_mk = [m.new_constant(1 if i in active_mk else 0) for i in range(16)]
    act_sk = [act_mk[key_index(4 * start + t)] for t in range(4 * rounds)]
    x = [m.new_bool_var("") for _ in range(8)]
    states = [x]
    active_ops = []
    triples = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
    for step in range(rounds):
        r = start + step
        y = x[:]
        for j in range(4):
            fx, sk = x[2 * j], act_sk[4 * step + j]
            t = m.new_bool_var("")
            m.add_allowed_assignments([fx, sk, t], triples)
            out = m.new_bool_var("")
            m.add_allowed_assignments([x[2 * j + 1], t, out], triples)
            op_act = m.new_bool_var("")
            m.add_max_equality(op_act, [x[2 * j + 1], t] if j % 2 == 0 else [fx, sk])
            active_ops.append(op_act)
            y[2 * j + 1] = out
        x = y[-1:] + y[:-1] if r != 31 else y
        states.append(x)
    m.add(sum(states[0]) <= 1)
    m.add(sum(states[-1]) <= 1)
    m.minimize(10 * sum(active_ops) + sum(states[0]) + sum(states[-1]))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 1.5
    solver.parameters.num_search_workers = 1
    st = solver.solve(m)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    b0 = [int(solver.value(v)) for v in states[0]]
    bE = [int(solver.value(v)) for v in states[-1]]
    zv = [int(all(solver.value(b) == 0 for b in st2)) for st2 in states]
    return dict(
        side=side, start=start, stop=start + rounds, rounds=rounds,
        k_mode=("k4" if len(active_mk) == 4 else "le3"),
        active_mk=list(active_mk), ops=int(sum(solver.value(v) for v in active_ops)),
        beg_act=sum(b0), end_act=sum(bE), beg_mask=b0, end_mask=bE, zeros=zv,
    )


def solve_concrete_trail(geom, max_lin=0, max_w=None, seconds=5.0, cpsat_workers=3):
    """Concrete-pair-enforced bit-exact CP-SAT search with strict boundary masks and optional F0 linearization."""
    start = geom["start"]
    rounds = geom["rounds"]
    active_mk = geom["active_mk"]
    z_pattern = geom["zeros"]
    beg_mask = geom["beg_mask"]
    end_mask = geom["end_mask"]

    m = cp_model.CpModel()

    def byte():
        return [m.new_bool_var("") for _ in range(8)]

    def const(val):
        return [m.new_constant((val >> i) & 1) for i in range(8)]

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
    used_idx = {key_index(t) for t in range(4 * start, 4 * (start + rounds))}
    k0 = [byte() if (i in Sset or i in used_idx) else const(0) for i in range(16)]
    k1 = [xor(a, b) if i in Sset else a for i, (a, b) in enumerate(zip(k0, dmk))]

    sk0, sk1, dsk, lin_flags = {}, {}, {}, {}
    lin_vars = []
    for step in range(rounds):
        r = start + step
        for lane in range(4):
            t = 4 * r + lane
            idx = key_index(t)
            s0 = actual_add(k0[idx], const(hc.DELTA[t]))
            s1 = actual_add(k1[idx], const(hc.DELTA[t])) if idx in Sset else s0
            ds = xor(s0, s1)
            sk0[t], sk1[t], dsk[t] = s0, s1, ds
            if lane % 2 == 1:
                can_act = not (z_pattern[step] and z_pattern[step + 1] and idx not in Sset)
                if max_lin > 0 and can_act:
                    lf = m.new_bool_var("")
                    for bit in range(7):
                        m.add(s0[bit] <= 1 - lf)
                        m.add(ds[bit] <= 1 - lf)
                    lin_flags[t] = lf
                    lin_vars.append(lf)
                else:
                    lin_flags[t] = m.new_constant(0)

    if max_lin > 0 and lin_vars:
        m.add(sum(lin_vars) <= max_lin)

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

    for j, flag in enumerate(beg_mask):
        if not flag:
            for v in states[0][j]:
                m.add(v == 0)
    for j, flag in enumerate(end_mask):
        if not flag:
            for v in states[-1][j]:
                m.add(v == 0)

    if max_w is not None:
        m.add(sum(weights) <= max_w)
    m.minimize(100 * sum(weights) + (sum(lin_vars) if lin_vars else 0))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.num_search_workers = cpsat_workers
    solver.parameters.random_seed = 18033
    st = solver.solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return dict(
            side=geom["side"], start=start, stop=start + rounds, rounds=rounds,
            active_mk=list(active_mk), k_len=len(active_mk),
            allow_lin=(max_lin > 0), status=solver.status_name(st),
            realizable=False, seconds=round(solver.wall_time, 2),
        )

    val = lambda b: sum(solver.value(v) << i for i, v in enumerate(b))
    dmk_arr = [val(dmk[i]) for i in range(16)]
    dsk_arr = [val(dsk[t]) for t in range(4 * start, 4 * (start + rounds))]
    st_arr = [[val(b) for b in st2] for st2 in states]
    lins = [t for t, lf in lin_flags.items() if max_lin > 0 and solver.value(lf)]
    w_data = int(sum(solver.value(w) for w in weights))

    # Independent step-by-step verification against hight_cipher.round_range
    k0_w = [val(k0[i]) for i in range(16)]
    x0_w = [val(v) for v in xa_init_vars]
    ka = bytes(reversed(k0_w))
    kb = bytes(reversed(xor_bytes(k0_w, dmk_arr)))
    pa, pb = bytes(x0_w), bytes(xor_bytes(x0_w, st_arr[0]))
    for step in range(rounds):
        r = start + step
        pa = hc.round_range(pa, ka, r, r + 1)
        pb = hc.round_range(pb, kb, r, r + 1)
        assert xor_bytes(list(pa), list(pb)) == st_arr[step + 1]

    valid_sets, wk_bits = compute_exact_weak_key_sets(start, rounds, dmk_arr, dsk_arr, lins)
    if not valid_sets:
        return dict(
            side=geom["side"], start=start, stop=start + rounds, rounds=rounds,
            active_mk=list(active_mk), k_len=len(active_mk),
            allow_lin=(max_lin > 0), status="EMPTY_WK", realizable=False,
            seconds=round(solver.wall_time, 2),
        )
    return dict(
        side=geom["side"], start=start, stop=start + rounds, rounds=rounds,
        active_mk=list(active_mk), k_len=len(active_mk),
        ops=geom["ops"], beg_act=geom["beg_act"], end_act=geom["end_act"],
        dmk=dmk_arr, dsk=dsk_arr, states=st_arr,
        weight=w_data, lower_bound=round(solver.best_objective_bound / 100.0, 2),
        status=solver.status_name(st), seconds=round(solver.wall_time, 2),
        allow_lin=(max_lin > 0), lins=lins, wk_bits=round(wk_bits, 4),
        valid_set_sizes={str(k): len(v) for k, v in valid_sets.items()},
        valid_sets={str(k): v for k, v in valid_sets.items()},
        realizable=True,
    )


def _stage2_worker(args):
    geom, max_lin, max_w, secs, cworkers = args
    return solve_concrete_trail(geom, max_lin=max_lin, max_w=max_w, seconds=secs, cpsat_workers=cworkers)


def run_part1(lib, t_start):
    print("\n=== PART 1: 4-BYTE DISJOINT SUBSET CP-SAT OPTIMIZATION ===", flush=True)
    # 1. Stage 1 scan across E0 (s0 in {2,3,4}) and E1 (s1 in {29,30,31})
    s1_jobs = []
    for s0 in (2, 3, 4):
        for r0 in range(10, 17):
            if s0 + r0 <= 20:
                s1_jobs.append(("E0", s0, r0, "le3", 10, 10))
                s1_jobs.append(("E0", s0, r0, "k4", 14, 8))
    for s1 in (29, 30, 31):
        for r1 in range(10, 17):
            if s1 - r1 >= 13:
                s1_jobs.append(("E1", s1 - r1, r1, "le3", 10, 10))
                s1_jobs.append(("E1", s1 - r1, r1, "k4", 14, 8))

    geoms = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for res_list in ex.map(stage1_scan_window, s1_jobs):
            geoms.extend(res_list)

    # Ensure key reference geometries are always included
    anchors = [
        ("E0", 2, 13, (0, 4, 12)),
        ("E0", 3, 12, (3, 7, 11)),
        ("E0", 4, 11, (3, 7, 11)),
        ("E0", 3, 13, (4, 7, 8)),
        ("E0", 2, 12, (1, 5, 13)),
        ("E0", 2, 14, (0, 4, 12)),
        ("E1", 19, 12, (3, 7, 15)),
        ("E1", 19, 10, (3, 7, 15)),
        ("E1", 18, 13, (3, 7, 15)),
        ("E1", 19, 12, (0, 4, 8)),
        ("E1", 19, 12, (0, 9, 13)),
        ("E1", 19, 12, (1, 5, 9)),
    ]
    uniq = {}
    for g in geoms:
        key = (g["side"], g["start"], g["rounds"], tuple(g["active_mk"]))
        if key not in uniq or g["ops"] < uniq[key]["ops"]:
            uniq[key] = g
    for side, st, r, mk in anchors:
        key = (side, st, r, mk)
        if key not in uniq:
            uniq[key] = solve_fixed_mk_geometry(side, st, r, mk)

    selected = []
    seen_sel = set()

    def add_geom(g, max_w_cap, secs):
        k = (g["side"], g["start"], g["rounds"], tuple(g["active_mk"]))
        if k not in seen_sel:
            seen_sel.add(k)
            selected.append((g, max_w_cap, secs))

    # Best le3 geometries prioritized by (rounds in 11..15, ops, boundary_act)
    by_bucket_le3 = {}
    for g in uniq.values():
        if len(g["active_mk"]) <= 3 and g["ops"] <= 9:
            anchor = g["start"] if g["side"] == "E0" else g["stop"]
            by_bucket_le3.setdefault((g["side"], anchor, g["rounds"]), []).append(g)
    le3_ranked = []
    for bkey, lst in sorted(by_bucket_le3.items()):
        lst.sort(key=lambda x: (x["ops"], x["beg_act"] + x["end_act"], len(x["active_mk"])))
        le3_ranked.extend(lst[:1])
    le3_ranked.sort(key=lambda x: (0 if 11 <= x["rounds"] <= 15 else 1, x["ops"], x["beg_act"] + x["end_act"], -x["rounds"]))
    for g in le3_ranked[:8]:
        add_geom(g, 24, 4.5)

    for side, st, r, mk in anchors:
        g = uniq[(side, st, r, mk)]
        add_geom(g, 22 if r <= 12 else 24, 4.5)

    # Best k4 geometries stratified across R in 10..14 so 12..14r 4-byte subsets are tested alongside 10..11r
    k4_by_r = {}
    for g in uniq.values():
        if len(g["active_mk"]) == 4 and g["ops"] <= 13:
            k4_by_r.setdefault((g["side"], g["rounds"]), []).append(g)
    k4_sel = []
    for key_r in sorted(k4_by_r.keys()):
        lst = sorted(k4_by_r[key_r], key=lambda x: (x["ops"], x["beg_act"] + x["end_act"]))
        k4_sel.extend(lst[:1])
    k4_sel.sort(key=lambda x: (0 if 11 <= x["rounds"] <= 13 else 1, x["ops"], x["beg_act"] + x["end_act"]))
    for g in k4_sel[:5]:
        add_geom(g, 36, 4.2)

    print(f"Stage 1 found {len(uniq)} unique geometries; running Stage 2 (no_lin) on {len(selected)} jobs (2 workers x 4 CP-SAT threads)...", flush=True)
    jobs_nolin = [(g, 0, mw, secs, 4) for g, mw, secs in selected]
    trails = []
    k4_outcomes = []
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_stage2_worker, jobs_nolin):
            if res.get("k_len") == 4:
                k4_outcomes.append(dict(
                    side=res["side"], window=f"[{res['start']},{res['stop']})",
                    active_mk=res["active_mk"], status=res["status"],
                    weight=res.get("weight"), wk_bits=res.get("wk_bits"),
                    realizable=res["realizable"], seconds=res["seconds"],
                ))
            if res.get("realizable") and res["wk_bits"] <= 26.0:
                trails.append(res)
                print(
                    f"  [S2] {res['side']} [{res['start']},{res['stop']}) mk={res['active_mk']} "
                    f"w={res['weight']} wk={res['wk_bits']:.2f} ({res['status']}, {res['seconds']}s)",
                    flush=True,
                )

    # Test F0 subkey constants {0x00, 0x80} on best realizable trails and top k4 geometries
    best_by_key = {}
    for tr in trails:
        k = (tr["side"], tr["start"], tr["rounds"], tuple(tr["active_mk"]))
        if k not in best_by_key or tr["weight"] < best_by_key[k]["weight"]:
            best_by_key[k] = tr

    lin_jobs = []
    for g, mw, _ in selected:
        k = (g["side"], g["start"], g["rounds"], tuple(g["active_mk"]))
        base = best_by_key.get(k)
        if base and base["weight"] <= 20:
            lin_jobs.append((g, 2, base["weight"] - 1, 4.0, 4))
        elif len(g["active_mk"]) == 4 and g["ops"] <= 11:
            cap = min(24, base["weight"] - 1) if base else 24
            lin_jobs.append((g, 2, cap, 4.0, 4))

    lin_jobs = lin_jobs[:5]
    print(f"Stage 2b running F0-linearization {{0x00, 0x80}} check on {len(lin_jobs)} candidates...", flush=True)
    if lin_jobs:
        with ProcessPoolExecutor(max_workers=2) as ex:
            for res in ex.map(_stage2_worker, lin_jobs):
                if res.get("realizable") and res["wk_bits"] <= 26.0:
                    trails.append(res)
                    print(
                        f"  [S2-lin] {res['side']} [{res['start']},{res['stop']}) mk={res['active_mk']} "
                        f"w={res['weight']} lins={res['lins']} wk={res['wk_bits']:.2f} ({res['status']}, {res['seconds']}s)",
                        flush=True,
                    )

    # Include exact flagship E0 [2,15) and E1 [19,31) (sliced from flagship E1 [19,32))
    flagship = json.loads(FLAGSHIP_JSON.read_text())
    e0_base = dict(flagship["E0"])
    e0_base["side"] = "E0"
    e0_base["k_len"] = len(e0_base["active_mk"])
    e0_base["tag"] = "flagship_baseline_E0"
    e1_full = flagship["E1"]
    vs1_12, wk1_12 = compute_exact_weak_key_sets(19, 12, e1_full["dmk"], e1_full["dsk"][:48], [])
    e1_base = dict(
        side="E1", start=19, stop=31, rounds=12, active_mk=e1_full["active_mk"],
        k_len=len(e1_full["active_mk"]), dmk=e1_full["dmk"], dsk=e1_full["dsk"][:48],
        states=e1_full["states"][:13], weight=14, status="FLAGSHIP", allow_lin=False,
        lins=[], wk_bits=round(wk1_12, 4),
        valid_set_sizes={str(k): len(v) for k, v in vs1_12.items()},
        valid_sets={str(k): v for k, v in vs1_12.items()},
        realizable=True, tag="flagship_baseline_E1",
    )
    e1_base_full_wk = dict(e1_base)
    e1_base_full_wk["valid_sets"] = e1_full["valid_sets"]
    e1_base_full_wk["wk_bits"] = e1_full["wk_bits"]
    e1_base_full_wk["tag"] = "flagship_baseline_E1_30r_wk"

    e0_list = [e0_base] + [t for t in trails if t["side"] == "E0"]
    e1_list = [e1_base_full_wk, e1_base] + [t for t in trails if t["side"] == "E1"]

    # Stage 3: Combine compatible disjoint pairs covering [2,31), [3,31), [2,30), and 27r
    target_windows = {(2, 31): 29, (3, 31): 28, (2, 30): 28, (4, 31): 27, (3, 30): 27, (2, 29): 27}
    combos = []
    seen_combo = set()
    for t0 in e0_list:
        s0, m0 = t0["start"], t0["stop"]
        S0 = set(t0["active_mk"])
        for t1 in e1_list:
            m1, s1 = t1["start"], t1["stop"]
            lm = m1 - m0
            if lm not in (2, 3, 4) or (s0, s1) not in target_windows:
                continue
            S1 = set(t1["active_mk"])
            if S0 & S1:
                continue
            merged_vs, wk_tot = merge_and_verify_weak_sets(t0["valid_sets"], t0["dmk"], t1["valid_sets"], t1["dmk"])
            if not merged_vs or wk_tot > 42.0:
                continue
            sig = (
                s0, s1, lm, tuple(t0["dmk"]), tuple(t1["dmk"]),
                tuple(t0["states"][0]), tuple(t0["states"][-1]),
                tuple(t1["states"][0]), tuple(t1["states"][-1]),
                round(wk_tot, 3),
            )
            if sig in seen_combo:
                continue
            seen_combo.add(sig)
            w_proxy = 2 * t0["weight"] + 2 * t1["weight"] + 0.5 * lm
            combos.append(dict(
                target_window=f"[{s0},{s1})",
                R_inner=s1 - s0,
                L_M=lm,
                S0=t0["active_mk"], S1=t1["active_mk"],
                has_4byte=(len(t0["active_mk"]) == 4 or len(t1["active_mk"]) == 4),
                both_4byte=(len(t0["active_mk"]) == 4 and len(t1["active_mk"]) == 4),
                w0=t0["weight"], w1=t1["weight"], w_proxy=w_proxy,
                wk_bits=round(wk_tot, 4),
                subset_bits=round(128.0 - wk_tot, 4),
                E0=t0, E1=t1, merged_vs=merged_vs,
            ))

    # Select top candidates per (R_inner) + flagship baseline + best 4-byte combo if present
    eval_list = []
    eval_keys = set()

    def add_combo(c):
        k = (c["target_window"], c["L_M"], tuple(c["E0"]["dmk"]), tuple(c["E1"]["dmk"]), round(c["wk_bits"], 2))
        if k not in eval_keys:
            eval_keys.add(k)
            eval_list.append(c)

    for c in combos:
        if c["E0"].get("tag") == "flagship_baseline_E0" and c["E1"].get("tag") == "flagship_baseline_E1_30r_wk":
            add_combo(c)
    for r_in in (29, 28, 27):
        sub = sorted([c for c in combos if c["R_inner"] == r_in], key=lambda c: (c["w_proxy"], c["wk_bits"]))
        for c in sub[:4]:
            add_combo(c)
        sub4 = sorted([c for c in combos if c["R_inner"] == r_in and c["has_4byte"]], key=lambda c: (c["w_proxy"], c["wk_bits"]))
        for c in sub4[:2]:
            add_combo(c)

    print(f"Found {len(combos)} valid disjoint combos (w_wk<=42); measuring {len(eval_list)} top combos in C (>=2^23 pairs, 128 keys)...", flush=True)
    measured = []
    for idx, c in enumerate(eval_list):
        t0, t1, vs = c["E0"], c["E1"], c["merged_vs"]
        n_diff = (1 << 17) if idx < 4 else (1 << 16)  # >= 2^23 pairs across 128 keys
        r_e0 = c_eval_diff(lib, t0["start"], t0["rounds"], t0["states"][0], t0["dmk"], t0["states"][-1], vs, n_diff, 128, seed=0x4000 + idx)
        r_em = c_eval_boom(lib, t0["stop"], c["L_M"], t0["states"][-1], t0["dmk"], t1["states"][0], t1["dmk"], vs, 1 << 16, 128, seed=0x5000 + idx)
        r_e1 = c_eval_diff(lib, t1["start"], t1["rounds"], t1["states"][0], t1["dmk"], t1["states"][-1], vs, n_diff, 128, seed=0x6000 + idx)
        p_ml = r_e0["minus_log2"]
        rm_ml = r_em["minus_log2"]
        q_ml = r_e1["minus_log2"]
        comb_ml = (2 * p_ml + rm_ml + 2 * q_ml) if (p_ml is not None and rm_ml is not None and q_ml is not None) else None
        measured.append(dict(
            target_window=c["target_window"], R_inner=c["R_inner"], L_M=c["L_M"],
            E0_window=f"[{t0['start']},{t0['stop']})", E_M_window=f"[{t0['stop']},{t1['start']})", E1_window=f"[{t1['start']},{t1['stop']})",
            S0=c["S0"], S1=c["S1"], has_4byte=c["has_4byte"],
            dmk1=[(i, hex(v)) for i, v in enumerate(t0["dmk"]) if v],
            dmk2=[(i, hex(v)) for i, v in enumerate(t1["dmk"]) if v],
            dmk1_full=t0["dmk"], dmk2_full=t1["dmk"],
            st_E0_beg=t0["states"][0], st_E0_end=t0["states"][-1],
            st_E1_beg=t1["states"][0], st_E1_end=t1["states"][-1],
            states_E0=t0["states"], states_E1=t1["states"],
            w0=c["w0"], w1=c["w1"], lins0=t0.get("lins", []), lins1=t1.get("lins", []),
            wk_bits=c["wk_bits"], subset_bits=c["subset_bits"],
            valid_sets=vs,
            emp_E0=r_e0, emp_EM=r_em, emp_E1=r_e1,
            combined_minus_log2=(round(comb_ml, 4) if comb_ml is not None else None),
            combined_prob=(2.0 ** (-comb_ml) if comb_ml is not None else None),
            is_flagship_baseline=(t0.get("tag") == "flagship_baseline_E0" and t1.get("tag") == "flagship_baseline_E1_30r_wk"),
        ))
        print(
            f"  [{c['target_window']} R={c['R_inner']} LM={c['L_M']}] S0={c['S0']} S1={c['S1']} "
            f"wk={c['wk_bits']:.2f}b | p=-{p_ml:.3f} rM=-{rm_ml:.3f} q=-{q_ml:.3f} => -log2={comb_ml:.4f}"
            if comb_ml is not None else
            f"  [{c['target_window']} R={c['R_inner']} LM={c['L_M']}] S0={c['S0']} S1={c['S1']} wk={c['wk_bits']:.2f}b => 0 hits",
            flush=True,
        )

    best_by_round = {}
    for r_in in (27, 28, 29):
        valid_r = [m for m in measured if m["R_inner"] == r_in and m["combined_minus_log2"] is not None]
        valid_r.sort(key=lambda x: x["combined_minus_log2"])
        valid_4b = [m for m in valid_r if m["has_4byte"]]
        best_by_round[str(r_in)] = dict(
            best_overall=valid_r[0] if valid_r else None,
            best_4byte=valid_4b[0] if valid_4b else None,
            reaches_48_to_56=(valid_r[0]["combined_minus_log2"] <= 56.0 if valid_r else False),
        )

    print(f"Part 1 completed in {time.perf_counter() - t_start:.1f}s", flush=True)
    return dict(
        stage1_unique_geoms=len(uniq),
        stage2_jobs_nolin=len(jobs_nolin),
        stage2_jobs_lin=len(lin_jobs),
        stage2_k4_outcomes=k4_outcomes,
        realizable_trails_count=len(trails),
        valid_disjoint_combos_count=len(combos),
        measured_combos=measured,
        best_by_round=best_by_round,
    )


# ---------------------------------------------------------------------------
# Part 2: Outer-Boundary Partition Tradeoff Analysis
# ---------------------------------------------------------------------------

KEY_INDICES = tuple(key_index(t) for t in range(128))


def fast_outer_eval_top(p, mk_sub, r_top):
    """Exact WK0 + r=[0..r_top-1] encryption from X0..X7 state."""
    x0, x1, x2, x3, x4, x5, x6, x7 = p
    x0 = (x0 + mk_sub[12]) & 255
    x2 ^= mk_sub[13]
    x4 = (x4 + mk_sub[14]) & 255
    x6 ^= mk_sub[15]
    x = [x0, x1, x2, x3, x4, x5, x6, x7]
    f0t, f1t, dlt, ki_tbl = hc.F0_TABLE, hc.F1_TABLE, hc.DELTA, KEY_INDICES
    for r in range(r_top):
        b = 4 * r
        s0 = (mk_sub[ki_tbl[b]] + dlt[b]) & 255
        s1 = (mk_sub[ki_tbl[b + 1]] + dlt[b + 1]) & 255
        s2 = (mk_sub[ki_tbl[b + 2]] + dlt[b + 2]) & 255
        s3 = (mk_sub[ki_tbl[b + 3]] + dlt[b + 3]) & 255
        x[1] = (x[1] + (f1t[x[0]] ^ s0)) & 255
        x[3] ^= (f0t[x[2]] + s1) & 255
        x[5] = (x[5] + (f1t[x[4]] ^ s2)) & 255
        x[7] ^= (f0t[x[6]] + s3) & 255
        if r != 31:
            x = [x[7], x[0], x[1], x[2], x[3], x[4], x[5], x[6]]
    return x


def fast_outer_eval_bot_inv(c, mk_sub, s1_stop):
    """Exact WK1^-1 + r=[31..s1_stop]^-1 decryption from ciphertext X0..X7."""
    x0, x1, x2, x3, x4, x5, x6, x7 = c
    x0 = (x0 - mk_sub[0]) & 255
    x2 ^= mk_sub[1]
    x4 = (x4 - mk_sub[2]) & 255
    x6 ^= mk_sub[3]
    x = [x0, x1, x2, x3, x4, x5, x6, x7]
    f0t, f1t, dlt, ki_tbl = hc.F0_TABLE, hc.F1_TABLE, hc.DELTA, KEY_INDICES
    for r in range(31, s1_stop - 1, -1):
        if r != 31:
            x = [x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[0]]
        b = 4 * r
        s0 = (mk_sub[ki_tbl[b]] + dlt[b]) & 255
        s1 = (mk_sub[ki_tbl[b + 1]] + dlt[b + 1]) & 255
        s2 = (mk_sub[ki_tbl[b + 2]] + dlt[b + 2]) & 255
        s3 = (mk_sub[ki_tbl[b + 3]] + dlt[b + 3]) & 255
        x[1] = (x[1] - (f1t[x[0]] ^ s0)) & 255
        x[3] ^= (f0t[x[2]] + s1) & 255
        x[5] = (x[5] - (f1t[x[4]] ^ s2)) & 255
        x[7] ^= (f0t[x[6]] + s3) & 255
    return x


def outer_boundary_pair_ref(rng, side, boundary_r, target_diff, dmk, domains, n_pairs=5000):
    """Generate 5,000 exact valid pairs at top or bottom outer boundary and verify minimal MK subsets."""
    # Generate 5,000 valid pairs via reference round_range + whiten
    pairs = []
    for _ in range(n_pairs):
        k0 = [rng.choice(domains[i]) for i in range(16)]
        k1 = [k0[i] ^ dmk[i] for i in range(16)]
        st = [rng.randrange(256) for _ in range(8)]
        stp = [st[j] ^ target_diff[j] for j in range(8)]
        ka, kb = bytes(reversed(k0)), bytes(reversed(k1))
        if side == "top":
            xa = list(hc.round_range(bytes(st), ka, 0, boundary_r, inverse=True))
            xb = list(hc.round_range(bytes(stp), kb, 0, boundary_r, inverse=True))
            hc.whiten(xa, k0[12:16], inverse=True)
            hc.whiten(xb, k1[12:16], inverse=True)
        else:
            xa = list(hc.round_range(bytes(st), ka, boundary_r, 32, inverse=False))
            xb = list(hc.round_range(bytes(stp), kb, boundary_r, 32, inverse=False))
            hc.whiten(xa, k0[0:4], inverse=False)
            hc.whiten(xb, k1[0:4], inverse=False)
        pairs.append((k0, xa, xb))

    # Cross-check fast evaluator on first 64 pairs
    for k0, xa, xb in pairs[:64]:
        k1 = [k0[i] ^ dmk[i] for i in range(16)]
        if side == "top":
            assert xor_bytes(fast_outer_eval_top(xa, k0, boundary_r), fast_outer_eval_top(xb, k1, boundary_r)) == target_diff
        else:
            assert xor_bytes(fast_outer_eval_bot_inv(xa, k0, boundary_r), fast_outer_eval_bot_inv(xb, k1, boundary_r)) == target_diff

    # Byte difference statistics
    diff_sets = [set() for _ in range(8)]
    full_diff_ctr = Counter()
    for _, xa, xb in pairs:
        df = tuple(xa[j] ^ xb[j] for j in range(8))
        full_diff_ctr[df] += 1
        for j in range(8):
            diff_sets[j].add(df[j])

    zero_bytes = [j for j in range(8) if diff_sets[j] == {0}]
    fixed_map = {j: next(iter(diff_sets[j])) for j in range(8) if len(diff_sets[j]) == 1}

    # Symbolic dependency support via Expressions (with fixed-diff input constraint substituted)
    e = Expressions()
    outs = []
    for branch in (0, 1):
        kv = [e.node("k", i) for i in range(16)]
        if branch:
            kv = [e.bxor(v, e.const(d)) for v, d in zip(kv, dmk)]
        xv = [e.node("p", i) for i in range(8)]
        if branch:
            xv = [
                e.bxor(xv[j], e.const(fixed_map[j])) if j in fixed_map else e.node("p", 8 + j)
                for j in range(8)
            ]
        inv = (side == "bottom")
        off = 0 if inv else 12
        for j in range(4):
            xv[2 * j] = (
                e.bxor(xv[2 * j], kv[off + j])
                if j % 2
                else e.node("sub" if inv else "add", xv[2 * j], kv[off + j])
            )
        seq = reversed(range(boundary_r, 32)) if inv else range(boundary_r)
        for r in seq:
            if inv and r != 31:
                xv = xv[1:] + xv[:1]
            for j in range(4):
                sk = e.node("add", kv[key_index(4 * r + j)], e.const(hc.DELTA[4 * r + j]))
                fv = e.node("f0" if j % 2 else "f1", xv[2 * j])
                if j % 2:
                    xv[2 * j + 1] = e.bxor(xv[2 * j + 1], e.node("add", fv, sk))
                else:
                    xv[2 * j + 1] = e.node("sub" if inv else "add", xv[2 * j + 1], e.bxor(fv, sk))
            if not inv and r != 31:
                xv = xv[-1:] + xv[:-1]
        outs.append(xv)
    roots = [e.bxor(a, b) for a, b in zip(*outs)]
    sym_support = sorted(set().union(*(e.support(n) for n in roots)))

    F0_NP = np.array(hc.F0_TABLE, dtype=np.uint16)
    F1_NP = np.array(hc.F1_TABLE, dtype=np.uint16)
    k0_np = np.array([p[0] for p in pairs], dtype=np.uint16)
    xa_np = np.array([p[1] for p in pairs], dtype=np.uint16)
    xb_np = np.array([p[2] for p in pairs], dtype=np.uint16)
    dmk_np = np.array(dmk, dtype=np.uint16)
    tdiff_np = np.array(target_diff, dtype=np.uint16)
    dom_np = [np.array(domains[i], dtype=np.uint16) for i in range(16)]

    def vec_eval_diff(q_arr):
        q1_arr = q_arr ^ dmk_np
        def run_half(st_init, mk_arr):
            x = st_init.copy()
            if side == "top":
                x[:, 0] = (x[:, 0] + mk_arr[:, 12]) & 255
                x[:, 2] ^= mk_arr[:, 13]
                x[:, 4] = (x[:, 4] + mk_arr[:, 14]) & 255
                x[:, 6] ^= mk_arr[:, 15]
                for r in range(boundary_r):
                    b = 4 * r
                    s0 = (mk_arr[:, KEY_INDICES[b]] + hc.DELTA[b]) & 255
                    s1 = (mk_arr[:, KEY_INDICES[b + 1]] + hc.DELTA[b + 1]) & 255
                    s2 = (mk_arr[:, KEY_INDICES[b + 2]] + hc.DELTA[b + 2]) & 255
                    s3 = (mk_arr[:, KEY_INDICES[b + 3]] + hc.DELTA[b + 3]) & 255
                    x[:, 1] = (x[:, 1] + (F1_NP[x[:, 0]] ^ s0)) & 255
                    x[:, 3] ^= (F0_NP[x[:, 2]] + s1) & 255
                    x[:, 5] = (x[:, 5] + (F1_NP[x[:, 4]] ^ s2)) & 255
                    x[:, 7] ^= (F0_NP[x[:, 6]] + s3) & 255
                    if r != 31:
                        x = np.roll(x, 1, axis=1)
            else:
                x[:, 0] = (x[:, 0] - mk_arr[:, 0]) & 255
                x[:, 2] ^= mk_arr[:, 1]
                x[:, 4] = (x[:, 4] - mk_arr[:, 2]) & 255
                x[:, 6] ^= mk_arr[:, 3]
                for r in range(31, boundary_r - 1, -1):
                    if r != 31:
                        x = np.roll(x, -1, axis=1)
                    b = 4 * r
                    s0 = (mk_arr[:, KEY_INDICES[b]] + hc.DELTA[b]) & 255
                    s1 = (mk_arr[:, KEY_INDICES[b + 1]] + hc.DELTA[b + 1]) & 255
                    s2 = (mk_arr[:, KEY_INDICES[b + 2]] + hc.DELTA[b + 2]) & 255
                    s3 = (mk_arr[:, KEY_INDICES[b + 3]] + hc.DELTA[b + 3]) & 255
                    x[:, 1] = (x[:, 1] - (F1_NP[x[:, 0]] ^ s0)) & 255
                    x[:, 3] ^= (F0_NP[x[:, 2]] + s1) & 255
                    x[:, 5] = (x[:, 5] - (F1_NP[x[:, 4]] ^ s2)) & 255
                    x[:, 7] ^= (F0_NP[x[:, 6]] + s3) & 255
            return x
        return int(np.any((run_half(xa_np, q_arr) ^ run_half(xb_np, q1_arr)) != tdiff_np, axis=1).sum())

    np_rng = np.random.default_rng(rng.randrange(1 << 30))

    def count_mismatches(kept_set, unrestricted=False):
        q_arr = k0_np.copy()
        for i in range(16):
            if i not in kept_set:
                if unrestricted:
                    q_arr[:, i] = np_rng.integers(0, 256, n_pairs, dtype=np.uint16)
                else:
                    q_arr[:, i] = dom_np[i][np_rng.integers(0, len(dom_np[i]), n_pairs)]
        return vec_eval_diff(q_arr)

    # Verify symbolic support sufficiency, then empirically minimize within weak-key class
    assert count_mismatches(set(sym_support), unrestricted=False) == 0
    minimal = list(sym_support)
    for j in list(sym_support):
        cand = [x for x in minimal if x != j]
        if count_mismatches(set(cand), unrestricted=False) == 0:
            minimal = cand

    wk_outside_mm = count_mismatches(set(minimal), unrestricted=False)
    unres_outside_mm = count_mismatches(set(minimal), unrestricted=True)
    assert wk_outside_mm == 0

    necessity_mm = {}
    ambiguous_msb = []
    for j in minimal:
        if len(domains[j]) <= 1:
            necessity_mm[str(j)] = 0
        else:
            q_arr = k0_np.copy()
            # Pick a random other domain element per row
            alt_idx = np_rng.integers(0, len(dom_np[j]) - 1, n_pairs)
            alts = dom_np[j][alt_idx]
            same = (alts == k0_np[:, j])
            if np.any(same):
                alts[same] = dom_np[j][-1]
            q_arr[:, j] = alts
            necessity_mm[str(j)] = vec_eval_diff(q_arr)
        # Check exact 1-bit MSB (^ 0x80) invariance
        if all((v ^ 0x80) in domains[j] for v in domains[j]):
            q_arr = k0_np.copy()
            q_arr[:, j] ^= 0x80
            if vec_eval_diff(q_arr) == 0:
                ambiguous_msb.append(j)

    g_raw = math.prod(len(domains[i]) for i in minimal)
    g_eff = g_raw // (2 ** len(ambiguous_msb))

    # Top-k shift coverage for online boomerang
    top_shifts = []
    if side == "bottom":
        cum = 0
        for k_cnt, (_, freq) in enumerate(full_diff_ctr.most_common(64), 1):
            cum += freq
            if k_cnt in (1, 3, 5, 9, 16, 32, 64) or k_cnt == len(full_diff_ctr):
                top_shifts.append(dict(k=k_cnt, coverage=round(cum / n_pairs, 4)))

    return dict(
        side=side, boundary_r=boundary_r, n_pairs=n_pairs,
        zero_bytes=zero_bytes, z_count=len(zero_bytes),
        fixed_bytes=sorted(fixed_map.keys()), fixed_count=len(fixed_map),
        fixed_diff_hex={str(k): hex(v) for k, v in fixed_map.items()},
        symbolic_support=sym_support,
        minimal_subset=minimal,
        wk_outside_mismatches=wk_outside_mm,
        unrestricted_outside_mismatches=unres_outside_mm,
        necessity_mismatches=necessity_mm,
        ambiguous_msb_bytes=ambiguous_msb,
        g_raw=g_raw, log2_g_raw=round(math.log2(g_raw), 4),
        g_eff=g_eff, log2_g_eff=round(math.log2(g_eff), 4),
        empirical_unique_diffs=len(full_diff_ctr),
        top_diff_coverage=top_shifts,
    )


def poisson_tail(lam, tau):
    if lam > 50.0:
        return 1.0
    s = 0.0
    term = math.exp(-lam)
    for k in range(tau):
        s += term
        term *= lam / (k + 1)
    return max(0.0, min(1.0, 1.0 - s))


def compute_partition_complexity(p_inner, r_top, r_bot, top_info, bot_info, domains, wk_bits):
    """Exact Offline Table Pairing (Rectangle) & Online Structure Evaluation (Adaptive Boomerang)."""
    fixed_T = top_info["fixed_count"]
    fixed_B = bot_info["fixed_count"]
    a_T = 8 - fixed_T
    S_max = 2.0 ** (8.0 * a_T)

    union_bytes = sorted(set(top_info["minimal_subset"]) | set(bot_info["minimal_subset"]))
    g_union_raw = math.prod(len(domains[i]) for i in union_bytes)
    ambig_all = set(top_info["ambiguous_msb_bytes"]) | set(bot_info["ambiguous_msb_bytes"])
    # Check only genuine joint MSB ambiguity: a byte ambiguous in one side only stays ambiguous if absent from the other side
    joint_ambig = [
        b for b in ambig_all
        if (b not in top_info["minimal_subset"] or b in top_info["ambiguous_msb_bytes"])
        and (b not in bot_info["minimal_subset"] or b in bot_info["ambiguous_msb_bytes"])
    ]
    g_union_eff = g_union_raw // (2 ** len(joint_ambig))
    gB_eff = bot_info["g_eff"]
    gT_eff = top_info["g_eff"]
    rem_wk_bits = 128.0 - wk_bits - math.log2(g_union_eff)

    offline_cases = {}
    for s in (2, 4, 8):
        n_full = math.sqrt(s * (2.0 ** 64) / p_inner)
        if n_full >= S_max:
            N = n_full
            S = S_max
            n_pairs = N
            partial_struct = False
        else:
            N = ((s * (2.0 ** 64) * (S_max ** 2) / p_inner) ** 0.25)
            S = N
            n_pairs = (N * N) / S_max
            partial_struct = True

        D_total = 4.0 * N
        feasible_codebook = (N < (2.0 ** 64))
        surv_bot_per_guess = ((N * S) ** 2) * (2.0 ** (-128))
        fp_per_outer = surv_bot_per_guess * (2.0 ** (-16.0 * a_T))
        snr = s / fp_per_outer

        # Offline Method 1: Bottom-First Join (with optimal free-byte pre-hash)
        e_free_bot = (N * N) * (2.0 ** (-8.0 * fixed_B))
        t2_direct = gB_eff * (4.0 * N) * max(r_bot, 0.25) / 32.0
        t2_prefilter = (4.0 * N / 32.0) + gB_eff * (4.0 * e_free_bot) * max(r_bot, 0.25) / 32.0
        t2_bot = min(t2_direct, t2_prefilter)
        t3_top = g_union_eff * surv_bot_per_guess * (1.0 + 2.0 ** (-8.0 * a_T)) * max(r_top, 0.25) / 32.0
        t_pair_bot_first = t2_bot + t3_top

        # Offline Method 2: Top-First Structure Join (with optimal free-byte ciphertext pre-hash)
        t2_top_struct = gT_eff * (4.0 * N) * max(r_top, 0.25) / 32.0
        q_free_bot = (n_pairs * n_pairs) * (2.0 ** (-16.0 * fixed_B))
        t3_bot_direct = g_union_eff * (4.0 * n_pairs) * max(r_bot, 0.25) / 32.0
        t3_bot_prefilt = (gT_eff * 2.0 * n_pairs / 32.0) + g_union_eff * (4.0 * q_free_bot) * max(r_bot, 0.25) / 32.0
        t_pair_top_first = t2_top_struct + min(t3_bot_direct, t3_bot_prefilt)

        t1_queries = D_total
        if t_pair_bot_first <= t_pair_top_first:
            pair_mode = "bottom_first"
            t_pair = t_pair_bot_first
        else:
            pair_mode = "top_first"
            t_pair = t_pair_top_first
        t_outer_only = t1_queries + t_pair

        # Optimal threshold tau with p_success >= 0.50 for full key recovery
        best_full = None
        for tau in range(1, 16):
            ps = poisson_tail(s, tau)
            if ps < 0.50:
                continue
            pfa = poisson_tail(fp_per_outer, tau)
            exp_false_outer = pfa * g_union_eff
            t4 = (1.0 + exp_false_outer) * (2.0 ** rem_wk_bits)
            t_tot = t_outer_only + t4
            if best_full is None or t_tot < best_full["T_full"]:
                best_full = dict(
                    tau=tau, p_success=round(ps, 4),
                    exp_false_outer=round(exp_false_outer, 4),
                    log2_T4=round(math.log2(t4), 4),
                    T_full=t_tot,
                    log2_T_full=round(math.log2(t_tot), 4),
                )

        offline_cases[f"s={s}"] = dict(
            s=s, partial_struct=partial_struct,
            log2_D_per_key=round(math.log2(N), 4),
            D_per_key_lt_2_64=feasible_codebook,
            log2_D_total=round(math.log2(D_total), 4),
            log2_M_blocks=round(math.log2(D_total), 4),
            pair_mode=pair_mode,
            log2_T1_queries=round(math.log2(t1_queries), 4),
            log2_T_pair_bot_first=round(math.log2(max(t_pair_bot_first, 1.0)), 4),
            log2_T_pair_top_first=round(math.log2(max(t_pair_top_first, 1.0)), 4),
            log2_T_outer_offline=round(math.log2(t_outer_only), 4),
            fp_per_outer=round(fp_per_outer, 6),
            SNR=round(snr, 4),
            full_kr_opt=best_full,
        )

    # Online Structure-by-Structure Evaluation (Adaptive Boomerang)
    online_cases = []
    if bot_info["empirical_unique_diffs"] < 2500:
        # Use measured top_diff_coverage points where k <= 64 (plus k_all if <= 512)
        cands = list(bot_info["top_diff_coverage"])
        for entry in cands:
            k_sh = entry["k"]
            cum = entry["coverage"]
            if cum <= 0:
                continue
            for s in (1.4, 1.6, 4.0):
                n_full = s / (p_inner * cum * cum)
                if n_full >= S_max:
                    N = n_full
                    S = S_max
                    n_pairs = N
                else:
                    N = math.sqrt(s * S_max / (p_inner * cum * cum))
                    S = N
                    n_pairs = (N * N) / S_max
                d_k2 = k_sh * N
                d_tot = (2.0 + 2.0 * k_sh) * N
                if d_k2 >= (2.0 ** 64):
                    continue
                m_blocks = 2.0 * k_sh * S
                n_structs = max(1.0, N / S)
                coll_per_struct = ((k_sh * S) ** 2) * (2.0 ** (-8.0 * fixed_T))
                total_coll = n_structs * coll_per_struct
                # Filter colliding quartets by bottom (gB_eff) & top (gT_given_B)
                p_bot_cond = cum / k_sh
                t_filt = total_coll * gB_eff * (p_bot_cond * (g_union_eff / gB_eff) * max(r_top, 0.25) / 32.0 + max(r_bot, 0.25) / 32.0)
                t_outer_on = d_tot + t_filt
                fp_on = total_coll * (p_bot_cond ** 2) * (2.0 ** (-16.0 * a_T))
                tau_on = 2 if s <= 2.0 else 4
                pfa_on = poisson_tail(fp_on, tau_on)
                t4_on = (1.0 + pfa_on * g_union_eff) * (2.0 ** rem_wk_bits)
                online_cases.append(dict(
                    k_shifts=k_sh, coverage=cum, s=s,
                    log2_D_K0_K1=round(math.log2(N), 4),
                    log2_D_K2_K3=round(math.log2(d_k2), 4),
                    log2_D_total=round(math.log2(d_tot), 4),
                    log2_M_blocks=round(math.log2(m_blocks), 4),
                    log2_T_outer_online=round(math.log2(t_outer_on), 4),
                    log2_T_full_online=round(math.log2(t_outer_on + t4_on), 4),
                    tau=tau_on, p_success=round(poisson_tail(s, tau_on), 4),
                ))

    return dict(
        r_top=r_top, R_inner=(32 - r_top - r_bot), r_bot=r_bot,
        a_T=a_T, log2_S_struct=round(math.log2(S_max), 2),
        union_bytes=union_bytes,
        g_union_raw=g_union_raw, log2_g_union_raw=round(math.log2(g_union_raw), 4),
        g_union_eff=g_union_eff, log2_g_union_eff=round(math.log2(g_union_eff), 4),
        rem_wk_bits=round(rem_wk_bits, 4),
        offline_cases=offline_cases,
        online_cases=online_cases,
    )


def run_part2(lib, part1_res, t_start):
    print("\n=== PART 2: OUTER-BOUNDARY PARTITION TRADEOFF ANALYSIS ===", flush=True)
    flagship = json.loads(FLAGSHIP_JSON.read_text())
    e0_f = flagship["E0"]
    e1_f = flagship["E1"]
    vs_flag = {**e0_f["valid_sets"], **e1_f["valid_sets"]}
    wk_flag = sum(8.0 - math.log2(len(v)) for v in vs_flag.values())

    def get_flagship_state(r):
        if r <= 15:
            return e0_f["states"][r - 2]
        return e1_f["states"][r - 19]

    partitions = []
    # 1. Existing [2, 31) sub-intervals covering 29r..17r
    flagship_intervals = [
        (2, 31), (3, 31), (4, 31), (6, 31),
        (2, 30), (2, 29), (2, 27), (4, 29),
        (6, 29), (6, 27), (10, 29), (10, 27),
    ]
    for s0, s1 in flagship_intervals:
        partitions.append(dict(
            trajectory="flagship_3B_[2,31)",
            s0=s0, m0=15, m1=19, s1=s1,
            dmk1=e0_f["dmk"], dmk2=e1_f["dmk"],
            dT=get_flagship_state(s0), dM0=get_flagship_state(15),
            dM1=get_flagship_state(19), dB=get_flagship_state(s1),
            valid_sets=vs_flag, wk_bits=round(wk_flag, 4),
        ))

    # 2. Best newly found trajectories from Part 1 (best 29r, 28r, 27r + best 4B if distinct)
    seen_traj = set()
    for r_in in ("29", "28", "27"):
        for key_tag in ("best_overall", "best_4byte"):
            m = part1_res["best_by_round"][r_in][key_tag]
            if not m or m["is_flagship_baseline"]:
                continue
            s0 = int(m["target_window"].split(",")[0][1:])
            s1 = int(m["target_window"].split(",")[1][:-1])
            m0 = int(m["E0_window"].split(",")[1][:-1])
            m1 = int(m["E1_window"].split(",")[0][1:])
            sig = (s0, m0, m1, s1, tuple(m["dmk1_full"]), tuple(m["dmk2_full"]))
            if sig in seen_traj:
                continue
            seen_traj.add(sig)
            partitions.append(dict(
                trajectory=f"opt_{r_in}r_{m['S0']}_{m['S1']}_{m['target_window']}",
                s0=s0, m0=m0, m1=m1, s1=s1,
                dmk1=m["dmk1_full"], dmk2=m["dmk2_full"],
                dT=m["st_E0_beg"], dM0=m["st_E0_end"],
                dM1=m["st_E1_beg"], dB=m["st_E1_end"],
                valid_sets=m["valid_sets"], wk_bits=m["wk_bits"],
            ))
            # Also add up to 2 shortened sub-intervals (preferring internal zero-diff boundaries)
            st0_all, st1_all = m["states_E0"], m["states_E1"]
            added_sub = 0
            for a_off in (2, 4):
                a_r = s0 + a_off
                if a_r < m0 and all(v == 0 for v in st0_all[a_off]):
                    partitions.append(dict(
                        trajectory=f"opt_{r_in}r_{m['S0']}_{m['S1']}_{m['target_window']}",
                        s0=a_r, m0=m0, m1=m1, s1=s1,
                        dmk1=m["dmk1_full"], dmk2=m["dmk2_full"],
                        dT=st0_all[a_off], dM0=m["st_E0_end"],
                        dM1=m["st_E1_beg"], dB=m["st_E1_end"],
                        valid_sets=m["valid_sets"], wk_bits=m["wk_bits"],
                    ))
                    added_sub += 1
                    if added_sub >= 2:
                        break
            for b_off in (2, 3, 4):
                b_r = s1 - b_off
                if b_r > m1 and all(v == 0 for v in st1_all[b_r - m1]):
                    partitions.append(dict(
                        trajectory=f"opt_{r_in}r_{m['S0']}_{m['S1']}_{m['target_window']}",
                        s0=s0, m0=m0, m1=m1, s1=b_r,
                        dmk1=m["dmk1_full"], dmk2=m["dmk2_full"],
                        dT=m["st_E0_beg"], dM0=m["st_E0_end"],
                        dM1=m["st_E1_beg"], dB=st1_all[b_r - m1],
                        valid_sets=m["valid_sets"], wk_bits=m["wk_bits"],
                    ))
                    break

    rng = random.Random(SEED)
    records = []
    for idx, p in enumerate(partitions):
        s0, m0, m1, s1 = p["s0"], p["m0"], p["m1"], p["s1"]
        r_top, r_in, r_bot = s0, s1 - s0, 32 - s1
        vs = p["valid_sets"]
        domains = [vs.get(str(i), list(range(256))) for i in range(16)]

        n_p2 = (1 << 18) if (p["trajectory"] == "flagship_3B_[2,31)" and (s0, s1) in ((2, 31), (2, 30))) else (1 << 16)
        r_e0 = c_eval_diff(lib, s0, m0 - s0, p["dT"], p["dmk1"], p["dM0"], vs, n_p2, 128, seed=0x7000 + idx)
        r_em = c_eval_boom(lib, m0, m1 - m0, p["dM0"], p["dmk1"], p["dM1"], p["dmk2"], vs, 1 << 16, 128, seed=0x8000 + idx)
        r_e1 = c_eval_diff(lib, m1, s1 - m1, p["dM1"], p["dmk2"], p["dB"], vs, n_p2, 128, seed=0x9000 + idx)

        if r_e0["minus_log2"] is None or r_em["minus_log2"] is None or r_e1["minus_log2"] is None:
            print(f"  Skipping [{s0},{s1}) due to 0 empirical hits", flush=True)
            continue

        p_ml = 2.0 * r_e0["minus_log2"] + r_em["minus_log2"] + 2.0 * r_e1["minus_log2"]
        p_in = 2.0 ** (-p_ml)

        top_info = outer_boundary_pair_ref(rng, "top", s0, p["dT"], p["dmk1"], domains, n_pairs=5000)
        bot_info = outer_boundary_pair_ref(rng, "bottom", s1, p["dB"], p["dmk2"], domains, n_pairs=5000)
        comp = compute_partition_complexity(p_in, r_top, r_bot, top_info, bot_info, domains, p["wk_bits"])

        rec = dict(
            trajectory=p["trajectory"],
            partition=f"{r_top}+{r_in}+{r_bot}",
            window=f"[{s0},{s1})",
            r_top=r_top, R_inner=r_in, r_bot=r_bot,
            wk_bits=p["wk_bits"],
            inner_minus_log2=round(p_ml, 4),
            emp_E0=r_e0, emp_EM=r_em, emp_E1=r_e1,
            top_audit=top_info,
            bot_audit=bot_info,
            complexity=comp,
        )
        records.append(rec)

        c4 = comp["offline_cases"]["s=4"]
        c2 = comp["offline_cases"]["s=2"]
        best_on = min(comp["online_cases"], key=lambda x: x["log2_T_outer_online"]) if comp["online_cases"] else None
        on_str = f"T_on={best_on['log2_T_outer_online']:.2f}(D={best_on['log2_D_total']:.2f},M={best_on['log2_M_blocks']:.1f})" if best_on else "online=N/A"
        print(
            f"  {p['trajectory']:22s} {r_top:2d}+{r_in:2d}+{r_bot:2d} | "
            f"-log2(p)={p_ml:5.2f} | zT={top_info['z_count']}(fix={top_info['fixed_count']}) gT={top_info['log2_g_eff']:5.2f} "
            f"zB={bot_info['z_count']}(fix={bot_info['fixed_count']}) gB={bot_info['log2_g_eff']:5.2f} | "
            f"s=4: D_k={c4['log2_D_per_key']:5.2f} D_tot={c4['log2_D_total']:5.2f} T_out={c4['log2_T_outer_offline']:5.2f} T_full={c4['full_kr_opt']['log2_T_full']:5.2f} | {on_str}",
            flush=True,
        )

    # Extract Pareto frontier over all valid (D_per_key < 2^64) operating points
    pts = []
    for rec in records:
        for s_lbl, c in rec["complexity"]["offline_cases"].items():
            if not c["D_per_key_lt_2_64"]:
                continue
            pts.append(dict(
                trajectory=rec["trajectory"], partition=rec["partition"], window=rec["window"],
                mode=f"offline_{s_lbl}",
                log2_D_per_key=c["log2_D_per_key"],
                log2_D_total=c["log2_D_total"],
                log2_M=c["log2_M_blocks"],
                log2_T_outer=c["log2_T_outer_offline"],
                log2_T_full=c["full_kr_opt"]["log2_T_full"],
                p_success=c["full_kr_opt"]["p_success"],
                both_D_and_T_outer_lt_60=(c["log2_D_total"] < 60.0 and c["log2_T_outer_offline"] < 60.0),
                both_D_and_T_full_lt_60=(c["log2_D_total"] < 60.0 and c["full_kr_opt"]["log2_T_full"] < 60.0),
            ))
        for oc in rec["complexity"]["online_cases"]:
            pts.append(dict(
                trajectory=rec["trajectory"], partition=rec["partition"], window=rec["window"],
                mode=f"online_k{oc['k_shifts']}_s{oc['s']}",
                log2_D_per_key=oc["log2_D_K2_K3"],
                log2_D_total=oc["log2_D_total"],
                log2_M=oc["log2_M_blocks"],
                log2_T_outer=oc["log2_T_outer_online"],
                log2_T_full=oc["log2_T_full_online"],
                p_success=oc["p_success"],
                both_D_and_T_outer_lt_60=(oc["log2_D_total"] < 60.0 and oc["log2_T_outer_online"] < 60.0),
                both_D_and_T_full_lt_60=(oc["log2_D_total"] < 60.0 and oc["log2_T_full_online"] < 60.0),
            ))

    # Pareto non-dominated on (log2_D_total, log2_T_outer) and (log2_D_total, log2_T_full)
    def pareto(points, t_key):
        spts = sorted(points, key=lambda x: (x["log2_D_total"], x[t_key]))
        front = []
        best_t = 1e9
        for pt in spts:
            if pt[t_key] < best_t - 1e-6:
                front.append(pt)
                best_t = pt[t_key]
        return front

    pareto_outer = pareto(pts, "log2_T_outer")
    pareto_full = pareto(pts, "log2_T_full")
    sub60_outer = [p for p in pts if p["both_D_and_T_outer_lt_60"]]
    sub60_full = [p for p in pts if p["both_D_and_T_full_lt_60"]]

    print(f"Part 2 completed in {time.perf_counter() - t_start:.1f}s (sub60_outer={len(sub60_outer)}, sub60_full={len(sub60_full)})", flush=True)
    return dict(
        partitions=records,
        pareto_frontier_D_vs_T_outer=pareto_outer,
        pareto_frontier_D_vs_T_full=pareto_full,
        any_D_and_T_outer_below_60=len(sub60_outer) > 0,
        any_D_and_T_full_below_60=len(sub60_full) > 0,
        sub60_outer_points=sorted(sub60_outer, key=lambda x: x["log2_T_outer"])[:10],
        sub60_full_points=sorted(sub60_full, key=lambda x: x["log2_T_full"])[:10],
    )


# ---------------------------------------------------------------------------
# Part 3: Multi-Cycle Hull Amplification Check (16r & 18r Live Quartets)
# ---------------------------------------------------------------------------

def run_part3(lib, part1_res, t_start, budget_sec=170.0):
    print("\n=== PART 3: MULTI-CYCLE HULL AMPLIFICATION CHECK (16r & 18r) ===", flush=True)
    flagship = json.loads(FLAGSHIP_JSON.read_text())
    e0_f, e1_f = flagship["E0"], flagship["E1"]
    vs_flag = {**e0_f["valid_sets"], **e1_f["valid_sets"]}

    def get_f_st(r):
        return e0_f["states"][r - 2] if r <= 15 else e1_f["states"][r - 19]

    # Intervals: optimal 16r and 18r sub-intervals on flagship [2,31) plus best 28r/27r non-flagship trajectory
    intervals = [
        ("flagship_16r_[5,21)", 5, 15, 19, 21, e0_f["dmk"], e1_f["dmk"], get_f_st(5), get_f_st(15), get_f_st(19), get_f_st(21), vs_flag, 21),
        ("flagship_16r_[8,24)", 8, 15, 19, 24, e0_f["dmk"], e1_f["dmk"], get_f_st(8), get_f_st(15), get_f_st(19), get_f_st(24), vs_flag, 21),
        ("flagship_16r_[6,22)", 6, 15, 19, 22, e0_f["dmk"], e1_f["dmk"], get_f_st(6), get_f_st(15), get_f_st(19), get_f_st(22), vs_flag, 20),
        ("flagship_18r_[5,23)", 5, 15, 19, 23, e0_f["dmk"], e1_f["dmk"], get_f_st(5), get_f_st(15), get_f_st(19), get_f_st(23), vs_flag, 22),
    ]

    # Also test 16r sub-interval on the best new-subset (28r [3,31) or 27r) winner
    best_new = None
    for r_in in ("28", "27", "29"):
        m = part1_res["best_by_round"][r_in]["best_overall"]
        if m and not m["is_flagship_baseline"]:
            best_new = m
            break
    if best_new is not None:
        m0 = int(best_new["E0_window"].split(",")[1][:-1])
        m1 = int(best_new["E1_window"].split(",")[0][1:])
        s0_new = int(best_new["target_window"].split(",")[0][1:])
        s1_new = int(best_new["target_window"].split(",")[1][:-1])
        st0_all = best_new["states_E0"]
        st1_all = best_new["states_E1"]
        for target_len in (16,):
            best_pair_ab = None
            for a in range(s0_new, m0 - 1):
                b = a + target_len
                if m1 + 2 <= b <= s1_new:
                    da = st0_all[a - s0_new]
                    db = st1_all[b - m1]
                    score = (0 if all(v == 0 for v in da) else 1) + (0 if all(v == 0 for v in db) else 1)
                    cand_ab = (score, -min(m0 - a, b - m1), a, b, da, db)
                    if best_pair_ab is None or cand_ab < best_pair_ab:
                        best_pair_ab = cand_ab
            if best_pair_ab is not None:
                _, _, a, b, da, db = best_pair_ab
                intervals.append((
                    f"opt_{target_len}r_[{a},{b})", a, m0, m1, b,
                    best_new["dmk1_full"], best_new["dmk2_full"],
                    da, best_new["st_E0_end"], best_new["st_E1_beg"], db,
                    best_new["valid_sets"], 20,
                ))

    results = []
    for idx, (name, a, m0, m1, b, dmk1, dmk2, d_a, d_m0, d_m1, d_b, vs, n_pow) in enumerate(intervals):
        rem_sec = budget_sec - (time.perf_counter() - t_start)
        if rem_sec < 10.0:
            break
        # Measure exact components on the same 128-key combined weak-key class (>= 2^23 pairs)
        r_e0 = c_eval_diff(lib, a, m0 - a, d_a, dmk1, d_m0, vs, 1 << 16, 128, seed=0xa000 + idx)
        r_em = c_eval_boom(lib, m0, m1 - m0, d_m0, dmk1, d_m1, dmk2, vs, 1 << 16, 128, seed=0xb000 + idx)
        r_e1 = c_eval_diff(lib, m1, b - m1, d_m1, dmk2, d_b, vs, 1 << 16, 128, seed=0xc000 + idx)

        if r_e0["minus_log2"] is None or r_em["minus_log2"] is None or r_e1["minus_log2"] is None:
            pred_ml = None
            pred_p = None
        else:
            pred_ml = 2.0 * r_e0["minus_log2"] + r_em["minus_log2"] + 2.0 * r_e1["minus_log2"]
            pred_p = 2.0 ** (-pred_ml)

        # Dynamically choose n_pow so each call stays within remaining budget
        if n_pow >= 22 and rem_sec > 36.0:
            use_pow = 22  # 2^29 quartets (~24s)
        elif n_pow >= 21 and rem_sec > 24.0:
            use_pow = 21  # 2^28 quartets (~11.5s)
        elif n_pow == 22 and rem_sec > 22.0:
            use_pow = 21
        else:
            use_pow = 20  # 2^27 quartets (~5.5s)
        r_live = c_eval_boom(lib, a, b - a, d_a, dmk1, d_b, dmk2, vs, 1 << use_pow, 128, seed=0xd000 + idx)
        ratio = (r_live["prob"] / pred_p) if (pred_p and r_live["hits"] > 0) else None
        lo, hi = r_live["wilson95"]
        ratio_ci = ([round(lo / pred_p, 4), round(hi / pred_p, 4)] if pred_p else None)
        results.append(dict(
            name=name, window=f"[{a},{b})", rounds=(b - a),
            split=f"{m0-a}+{m1-m0}+{b-m1}",
            comp_E0=r_e0, comp_EM=r_em, comp_E1=r_e1,
            pred_minus_log2=(round(pred_ml, 4) if pred_ml is not None else None),
            pred_prob=pred_p,
            live_boomerang=r_live,
            ratio_live_over_pred=(round(ratio, 4) if ratio is not None else None),
            ratio_wilson95=ratio_ci,
        ))
        print(
            f"  {name:22s} ({m0-a}+{m1-m0}+{b-m1}): pred=-{pred_ml:.2f} | "
            f"live={r_live['hits']}/{r_live['total']} (-{r_live['minus_log2']:.2f}) => ratio={ratio:.3f}x ({r_live['seconds']:.2f}s)"
            if ratio is not None else
            f"  {name:22s} ({m0-a}+{m1-m0}+{b-m1}): pred={pred_ml} | live=0/{r_live['total']} ({r_live['seconds']:.2f}s)",
            flush=True,
        )
    return results


def main():
    t0 = time.perf_counter()
    lib = load_c_lib()

    part1 = run_part1(lib, t0)
    part2 = run_part2(lib, part1, t0)
    part3 = run_part3(lib, part1, t0, budget_sec=175.0)

    total_sec = round(time.perf_counter() - t0, 2)
    report = dict(
        schema="hight_32r_sub60_relay_v1",
        elapsed_seconds=total_sec,
        under_3_minutes=(total_sec < 180.0),
        part1_4byte_cpsat=part1,
        part2_outer_tradeoff=part2,
        part3_hull_amplification=part3,
    )
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nSaved {OUT_JSON} in {total_sec:.2f}s (under 180s: {total_sec < 180.0})", flush=True)


if __name__ == "__main__":
    main()
