#!/usr/bin/env python3
"""End-to-end live black-box 128-bit master-key recovery driver for 16- and 20-round
contiguous whitened HIGHT ([0, R)) on ARM64 NEON CPUs.

Automatically compiles `src/hight_live_cpu_16r_20r.c` if needed and executes
black-box 128-bit key-recovery trials where the solver receives only encryption
and decryption oracle function pointers.
"""
from __future__ import annotations

import argparse
import ctypes
import math
import os
import platform
import random
import subprocess
import tempfile
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent

VS0_LIST = [49, 73, 177, 201]
VS4_LIST = [
    87, 88, 89, 90, 91, 92, 93, 103, 104, 105, 106, 107, 108, 109,
    215, 216, 217, 218, 219, 220, 221, 231, 232, 233, 234, 235, 236, 237,
]
VS12_LIST = [
    6, 7, 8, 9, 22, 23, 24, 25, 38, 39, 40, 41, 54, 55, 56, 57,
    70, 71, 72, 73, 86, 87, 88, 89, 102, 103, 104, 105, 118, 119, 120, 121,
    134, 135, 136, 137, 150, 151, 152, 153, 166, 167, 168, 169, 182, 183, 184, 185,
    198, 199, 200, 201, 214, 215, 216, 217, 230, 231, 232, 233, 246, 247, 248, 249,
]
VS3_16_LIST = [
    0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 32, 33, 34, 35, 36, 37,
    40, 41, 42, 43, 44, 45, 64, 65, 66, 67, 68, 69, 72, 73, 74, 75, 76, 77,
    96, 97, 98, 99, 100, 101, 104, 105, 106, 107, 108, 109, 128, 129, 130, 131,
    132, 133, 136, 137, 138, 139, 140, 141, 160, 161, 162, 163, 164, 165, 168, 169,
    170, 171, 172, 173, 192, 193, 194, 195, 196, 197, 200, 201, 202, 203, 204, 205,
    224, 225, 226, 227, 228, 229, 232, 233, 234, 235, 236, 237,
]
VS7_16_LIST = [3, 8, 35, 40, 131, 136, 163, 168]
VS11_16_LIST = [3, 4, 5, 6, 7, 91, 92, 93, 94, 95, 131, 132, 133, 134, 135, 219, 220, 221, 222, 223]
VS7_20_LIST = [0, 122, 128, 250]

DMK1_LIST = [0xF8, 0, 0, 0, 0x30, 0, 0, 0, 0, 0, 0, 0, 0x10, 0, 0, 0]
DMK2_16_LIST = [0, 0, 0, 0xA8, 0, 0, 0, 0xAB, 0, 0, 0, 0x58, 0, 0, 0, 0]
DMK2_20_LIST = [0, 0, 0, 0x01, 0, 0, 0, 0x7A, 0, 0, 0, 0x01, 0, 0, 0, 0]


class LiveSolveStats(ctypes.Structure):
    _fields_ = [
        ("R", ctypes.c_int),
        ("threads", ctypes.c_int),
        ("num_groups", ctypes.c_int),
        ("threads_per_group", ctypes.c_int),
        ("k_shifts", ctypes.c_int),
        ("target_quartets", ctypes.c_int),
        ("quartets_collected", ctypes.c_int),
        ("structs_processed", ctypes.c_uint64),
        ("hash_buffer_bytes", ctypes.c_uint64),
        ("oracle_enc_calls", ctypes.c_uint64 * 4),
        ("oracle_dec_calls", ctypes.c_uint64 * 4),
        ("collect_seconds", ctypes.c_double),
        ("solve_seconds", ctypes.c_double),
        ("total_seconds", ctypes.c_double),
        ("solved", ctypes.c_int),
        ("candidate_tuples_checked", ctypes.c_int),
        ("peak_rss_bytes", ctypes.c_uint64),
    ]


def run_trials(lib_path: Path, rounds: int, trials: int, threads: int, seed: int) -> None:
    lib = ctypes.CDLL(str(lib_path.resolve()))
    u8p = ctypes.POINTER(ctypes.c_uint8)
    lib.run_blackbox_trial.argtypes = [
        u8p, ctypes.c_int, u8p, u8p,
        u8p, u8p, u8p, u8p, u8p, u8p, u8p,
        ctypes.c_int, ctypes.c_int, ctypes.c_uint64, ctypes.c_uint64,
        u8p, ctypes.POINTER(LiveSolveStats),
    ]
    lib.run_blackbox_trial.restype = ctypes.c_int

    dmk2 = DMK2_16_LIST if rounds == 16 else DMK2_20_LIST
    tau, max_structs = (31, 1600) if rounds == 16 else (7, 16000)
    rng = random.Random(seed)
    exact = 0
    for idx in range(trials):
        mk = [rng.randrange(256) for _ in range(16)]
        mk[0] = VS0_LIST[rng.randrange(4)]
        mk[4] = VS4_LIST[rng.randrange(28)]
        mk[12] = VS12_LIST[rng.randrange(64)]
        if rounds == 16:
            mk[3] = VS3_16_LIST[rng.randrange(96)]
            mk[7] = VS7_16_LIST[rng.randrange(8)]
            mk[11] = VS11_16_LIST[rng.randrange(20)]
        else:
            mk[7] = VS7_20_LIST[rng.randrange(4)]

        rec = (ctypes.c_uint8 * 16)()
        st = LiveSolveStats()
        rc = lib.run_blackbox_trial(
            (ctypes.c_uint8 * 16)(*mk), rounds,
            (ctypes.c_uint8 * 16)(*DMK1_LIST), (ctypes.c_uint8 * 16)(*dmk2),
            (ctypes.c_uint8 * 4)(*VS0_LIST), (ctypes.c_uint8 * 28)(*VS4_LIST), (ctypes.c_uint8 * 64)(*VS12_LIST),
            (ctypes.c_uint8 * 96)(*VS3_16_LIST), (ctypes.c_uint8 * 8)(*VS7_16_LIST), (ctypes.c_uint8 * 20)(*VS11_16_LIST),
            (ctypes.c_uint8 * 4)(*VS7_20_LIST),
            threads, tau, max_structs, 1000003 + idx * 10007,
            rec, ctypes.byref(st),
        )
        ok = (rc == 1 and list(rec) == mk)
        exact += int(ok)
        q_tot = sum(st.oracle_enc_calls) + sum(st.oracle_dec_calls)
        print(
            f"[Trial {idx}] R={rounds} exact_128bit_match={ok} time={st.total_seconds:.2f}s "
            f"quartets={st.quartets_collected} queries=2^{math.log2(max(1, q_tot)):.2f} "
            f"buffer={st.hash_buffer_bytes/(1024*1024):.2f} MiB recovered={bytes(rec).hex()}"
        )
        assert ok, f"Trial {idx} failed to recover exact 128-bit key"
    print(f"[PASS] {exact}/{trials} live black-box {rounds}-round 128-bit recoveries succeeded.")


def main() -> int:
    ap = argparse.ArgumentParser(description="Live black-box 16r/20r 128-bit HIGHT key recovery on ARM64 CPU.")
    ap.add_argument("--rounds", type=int, choices=(16, 20), default=16, help="Target round count R (16 or 20).")
    ap.add_argument("--trials", type=int, default=1, help="Number of random weak-key trials to run.")
    ap.add_argument("--threads", type=int, default=max(1, os.cpu_count() or 4), help="Worker threads.")
    ap.add_argument("--so", type=Path, default=None, help="Optional precompiled .so path.")
    ap.add_argument("--seed", type=int, default=20261202, help="PRNG seed for weak-key sampling.")
    args = ap.parse_args()

    if platform.machine().lower() not in ("arm64", "aarch64"):
        print(f"[SKIP] src/hight_live_cpu_16r_20r.c requires ARM64 NEON (detected {platform.machine()}).")
        return 0

    if args.so is not None and args.so.exists():
        run_trials(args.so, args.rounds, args.trials, args.threads, args.seed)
    else:
        with tempfile.TemporaryDirectory(prefix="hight_live_cpu_") as td:
            so_path = args.so if args.so is not None else (Path(td) / "hight_live_cpu_16r_20r.so")
            subprocess.run(
                ["cc", "-O3", "-shared", "-fPIC", str(SRC_DIR / "hight_live_cpu_16r_20r.c"), "-o", str(so_path), "-lpthread"],
                check=True,
            )
            run_trials(so_path, args.rounds, args.trials, args.threads, args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
