#!/usr/bin/env python3
"""28-core Fixed-Key Component Verification for HIGHT 29r/30r Relay Boomerang [2, 31) / [2, 32)."""
import ctypes
import json
import math
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LIB_PATH = Path("/tmp/hight_path1_relay_verify.so")
FLAGSHIP_JSON = (
    ROOT / "hight_30r_flagship.json"
    if (ROOT / "hight_30r_flagship.json").exists()
    else ROOT.parent / "results" / "hight_30r_flagship.json"
)
OUT_JSON = str((Path(__file__).resolve().parent.parent / "results" / "hight_29r_platinum_verify.json"))

_LIB = None


def _get_lib():
    global _LIB
    if _LIB is None:
        if not LIB_PATH.exists():
            subprocess.run(
                ["cc", "-O3", "-shared", "-fPIC", str(ROOT / "hight_path1_relay_verify.c"), "-o", str(LIB_PATH), "-lpthread"],
                check=True,
            )
        lib = ctypes.CDLL(str(LIB_PATH))
        u8p = ctypes.POINTER(ctypes.c_uint8)
        u16p = ctypes.POINTER(ctypes.c_uint16)
        u64p = ctypes.POINTER(ctypes.c_uint64)
        lib.hight_path1_diff_wk.argtypes = [
            ctypes.c_int, ctypes.c_int, u8p, u8p, u8p, u16p, u8p,
            ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64, u64p,
        ]
        lib.hight_path1_diff_wk.restype = ctypes.c_int
        lib.hight_path1_boomerang_wk.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, u8p, u8p, u8p, u8p, u16p, u8p,
            ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64, u64p,
            ctypes.c_void_p, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ]
        lib.hight_path1_boomerang_wk.restype = ctypes.c_int
        _LIB = lib
    return _LIB


def to_u8(arr):
    return (ctypes.c_uint8 * len(arr))(*arr)


def build_wk_tables(valid_sets):
    counts = (ctypes.c_uint16 * 16)()
    vals = (ctypes.c_uint8 * (16 * 256))()
    for j in range(16):
        vs = valid_sets.get(str(j), None)
        if vs is not None:
            counts[j] = len(vs)
            for idx, v in enumerate(vs):
                vals[j * 256 + idx] = v
        else:
            counts[j] = 0
    return counts, vals


def run_diff(name, start, n, dp, dmk, db, wk_counts, wk_vals, N_per_key, M_keys, threads=28, seed=0x1337):
    out = (ctypes.c_uint64 * M_keys)()
    t0 = time.time()
    rc = _get_lib().hight_path1_diff_wk(
        start, n, to_u8(dp), to_u8(dmk), to_u8(db),
        wk_counts, wk_vals, N_per_key, M_keys, threads, seed, out
    )
    dt = time.time() - t0
    assert rc == 0, f"{name} rc={rc}"
    arr = [int(out[i]) for i in range(M_keys)]
    hits = sum(arr)
    total = N_per_key * M_keys
    nz_keys = sum(1 for h in arr if h > 0)
    mlog2 = -math.log2(hits / total) if hits > 0 else None
    res = {
        "name": name, "mode": "diff", "start": start, "rounds": n,
        "hits": hits, "total": total, "M_keys": M_keys, "nz_keys": nz_keys,
        "prob": hits / total, "minus_log2": mlog2, "seconds": round(dt, 3),
    }
    print(f"[DIFF] {name}: hits={hits}/{total} (nz_keys={nz_keys}/{M_keys}) -log2={mlog2:.4f} ({dt:.2f}s)" if mlog2 else f"[DIFF] {name}: 0/{total}")
    return res


def run_boom(name, start, n, dp, dmk1, db, dmk2, wk_counts, wk_vals, N_per_key, M_keys, threads=28, seed=0x2669):
    out = (ctypes.c_uint64 * M_keys)()
    t0 = time.time()
    rc = _get_lib().hight_path1_boomerang_wk(
        start, n, 0, to_u8(dp), to_u8(dmk1), to_u8(db), to_u8(dmk2),
        wk_counts, wk_vals, N_per_key, M_keys, threads, seed, out, None, 0, None
    )
    dt = time.time() - t0
    assert rc == 0, f"{name} rc={rc}"
    arr = [int(out[i]) for i in range(M_keys)]
    hits = sum(arr)
    total = N_per_key * M_keys
    nz_keys = sum(1 for h in arr if h > 0)
    mlog2 = -math.log2(hits / total) if hits > 0 else None
    res = {
        "name": name, "mode": "boomerang", "start": start, "rounds": n,
        "hits": hits, "total": total, "M_keys": M_keys, "nz_keys": nz_keys,
        "prob": hits / total, "minus_log2": mlog2, "seconds": round(dt, 3),
    }
    print(f"[BOOM] {name}: hits={hits}/{total} (nz_keys={nz_keys}/{M_keys}) -log2={mlog2:.4f} ({dt:.2f}s)" if mlog2 else f"[BOOM] {name}: 0/{total}")
    return res


def main():
    data = json.loads(Path(FLAGSHIP_JSON).read_text())
    E0 = data["E0"]
    E1 = data["E1"]

    dmk1 = E0["dmk"]
    dmk2 = E1["dmk"]
    merged_vs = {}
    merged_vs.update(E0["valid_sets"])
    merged_vs.update(E1["valid_sets"])

    wk0_c, wk0_v = build_wk_tables(E0["valid_sets"])
    wk1_c, wk1_v = build_wk_tables(E1["valid_sets"])
    wk_both_c, wk_both_v = build_wk_tables(merged_vs)

    zero8 = [0] * 8
    st19 = [0, 0, 0, 0, 0, 0, 0, 152]  # 0x98
    st32 = [0, 0, 0, 0, 0, 168, 0, 0]  # 0xa8

    results = {}

    # 1. Exact components of 29r [2, 31) and 30r [2, 32)
    results["E0_13r_2_15"] = run_diff("E0 [2,15) 13r", 2, 13, zero8, dmk1, zero8, wk0_c, wk0_v, 1 << 20, 256, seed=0x1001)
    results["EM_4r_15_19"] = run_boom("E_M [15,19) 4r", 15, 4, zero8, dmk1, st19, dmk2, wk_both_c, wk_both_v, 1 << 18, 256, seed=0x1002)
    results["E1_12r_19_31"] = run_diff("E1 [19,31) 12r", 19, 12, st19, dmk2, zero8, wk1_c, wk1_v, 1 << 20, 256, seed=0x1003)
    results["E1_13r_19_32"] = run_diff("E1 [19,32) 13r", 19, 13, st19, dmk2, st32, wk1_c, wk1_v, 1 << 20, 256, seed=0x1004)

    # 2. Sub-components for 16r live end-to-end validation
    results["E0_9r_6_15"] = run_diff("E0 [6,15) 9r", 6, 9, zero8, dmk1, zero8, wk0_c, wk0_v, 1 << 18, 256, seed=0x2001)
    results["E0_5r_10_15"] = run_diff("E0 [10,15) 5r", 10, 5, zero8, dmk1, zero8, wk0_c, wk0_v, 1 << 16, 256, seed=0x2002)
    results["E1_3r_19_22"] = run_diff("E1 [19,22) 3r", 19, 3, st19, dmk2, zero8, wk1_c, wk1_v, 1 << 16, 256, seed=0x2003)
    results["E1_7r_19_26"] = run_diff("E1 [19,26) 7r", 19, 7, st19, dmk2, zero8, wk1_c, wk1_v, 1 << 18, 256, seed=0x2004)

    # 3. LIVE END-TO-END 16-ROUND MULTI-CYCLE RELAY BOOMERANGS!
    results["LIVE_16r_6_22"] = run_boom("LIVE 16r [6,22) (9+4+3)", 6, 16, zero8, dmk1, zero8, dmk2, wk_both_c, wk_both_v, 1 << 21, 256, seed=0x3001)
    results["LIVE_16r_10_26"] = run_boom("LIVE 16r [10,26) (5+4+7)", 10, 16, zero8, dmk1, zero8, dmk2, wk_both_c, wk_both_v, 1 << 21, 256, seed=0x3002)

    # Summaries
    p13 = results["E0_13r_2_15"]["minus_log2"]
    rM = results["EM_4r_15_19"]["minus_log2"]
    q12 = results["E1_12r_19_31"]["minus_log2"]
    q13 = results["E1_13r_19_32"]["minus_log2"]

    p_29r = 2 * p13 + rM + 2 * q12
    p_30r = 2 * p13 + rM + 2 * q13

    pred_6_22 = 2 * results["E0_9r_6_15"]["minus_log2"] + rM + 2 * results["E1_3r_19_22"]["minus_log2"]
    pred_10_26 = 2 * results["E0_5r_10_15"]["minus_log2"] + rM + 2 * results["E1_7r_19_26"]["minus_log2"]

    summary = {
        "p_29r_2_31_minus_log2": round(p_29r, 4),
        "p_30r_2_32_minus_log2": round(p_30r, 4),
        "live_16r_6_22_vs_pred": {
            "live_minus_log2": round(results["LIVE_16r_6_22"]["minus_log2"], 4) if results["LIVE_16r_6_22"]["minus_log2"] else None,
            "pred_minus_log2": round(pred_6_22, 4),
            "ratio_live_over_pred": round(results["LIVE_16r_6_22"]["prob"] / (2.0 ** (-pred_6_22)), 4),
        },
        "live_16r_10_26_vs_pred": {
            "live_minus_log2": round(results["LIVE_16r_10_26"]["minus_log2"], 4) if results["LIVE_16r_10_26"]["minus_log2"] else None,
            "pred_minus_log2": round(pred_10_26, 4),
            "ratio_live_over_pred": round(results["LIVE_16r_10_26"]["prob"] / (2.0 ** (-pred_10_26)), 4),
        },
    }
    print("\n=== SUMMARY ===")
    print(json.dumps(summary, indent=2))
    Path(OUT_JSON).write_text(json.dumps({"results": results, "summary": summary}, indent=2))


if __name__ == "__main__":
    main()
