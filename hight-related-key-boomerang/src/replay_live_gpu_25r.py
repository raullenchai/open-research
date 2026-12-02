#!/usr/bin/env python3
"""GPU Live Benchmark Replay Harness for Contiguous 25-Round [0, 25)
(78.125% of Full 32 Rounds) Whitened ISO/IEC 18033-3 HIGHT Full 128-Bit Recovery.

Supports single-node local execution (`--nodes local`, default) or multi-node
distributed execution over SSH (`--nodes host1,host2`).

Usage:
    # Single local CUDA GPU:
    python3 src/replay_live_gpu_25r.py --nodes local

    # Two CUDA GPU nodes over SSH:
    python3 src/replay_live_gpu_25r.py --nodes gpu-node-1,gpu-node-2
"""
from __future__ import annotations

import argparse
import base64
import concurrent.futures
import ctypes
import json
import math
import random
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CU_SRC = ROOT / "hight_live_gpu_25r.cu"
RESULTS_PATH = ROOT.parent / "results" / "hight_live_gpu_25r_replay.json"
SO_LOCAL = Path("/tmp/hight_live_gpu_25r.so")
SSH_OPTS = ["-o", "ServerAliveInterval=10", "-o", "ServerAliveCountMax=3"]

VS0 = [49, 73, 177, 201]
VS4 = [
    87, 88, 89, 90, 91, 92, 93, 103, 104, 105, 106, 107, 108, 109,
    215, 216, 217, 218, 219, 220, 221, 231, 232, 233, 234, 235, 236, 237,
]
VS12 = [
    6, 7, 8, 9, 22, 23, 24, 25, 38, 39, 40, 41, 54, 55, 56, 57,
    70, 71, 72, 73, 86, 87, 88, 89, 102, 103, 104, 105, 118, 119, 120, 121,
    134, 135, 136, 137, 150, 151, 152, 153, 166, 167, 168, 169, 182, 183, 184, 185,
    198, 199, 200, 201, 214, 215, 216, 217, 230, 231, 232, 233, 246, 247, 248, 249,
]
DMK1 = [0xF8, 0, 0, 0, 0x30, 0, 0, 0, 0, 0, 0, 0, 0x10, 0, 0, 0]
DMK2 = [0, 0, 0, 0x90, 0, 0, 0, 0x02, 0, 0, 0, 0, 0, 0, 0, 0]


def make_delta() -> list[int]:
    d = 0x5A
    out = []
    for _ in range(128):
        out.append(d)
        d = (d >> 1) | (((d ^ (d >> 3)) & 1) << 6)
    return out


DELTA = make_delta()
VS3 = [
    m for m in range(256)
    if (((m + DELTA[80]) & 255) ^ (((m ^ 0x90) + DELTA[80]) & 255)) == 0xB0
    and sum(
        1 for u in range(256)
        if (((u + ((m + DELTA[97]) & 255)) & 255) ^ ((u + (((m ^ 0x90) + DELTA[97]) & 255)) & 255)) == 0x90
    ) == 128
]
VS7 = [m for m in range(256) if (((m + DELTA[84]) & 255) ^ (((m ^ 0x02) + DELTA[84]) & 255)) == 0x02]


class Quartet(ctypes.Structure):
    _fields_ = [
        ("p1", ctypes.c_uint8 * 8), ("p2", ctypes.c_uint8 * 8),
        ("p3", ctypes.c_uint8 * 8), ("p4", ctypes.c_uint8 * 8),
        ("c1", ctypes.c_uint8 * 8), ("c2", ctypes.c_uint8 * 8),
        ("c3", ctypes.c_uint8 * 8), ("c4", ctypes.c_uint8 * 8),
    ]


def bind_lib(so_path: str):
    lib = ctypes.CDLL(so_path)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    lib.hight_public_eval.argtypes = [u8p, u8p, u8p, ctypes.c_int, ctypes.c_int]
    lib.oracle_init_secret_key.argtypes = [u8p, u8p, u8p]
    lib.oracle_init_secret_key.restype = ctypes.c_int
    lib.oracle_get_test_pairs.argtypes = [ctypes.c_int, ctypes.c_uint64, u8p, u8p]
    lib.oracle_gpu_scan_range.argtypes = [
        ctypes.c_int, ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64,
        ctypes.c_int, ctypes.POINTER(Quartet), ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_size_t),
    ]
    lib.oracle_gpu_scan_range.restype = ctypes.c_int
    lib.solve_full128_from_quartets.argtypes = [
        ctypes.c_int, ctypes.POINTER(Quartet), ctypes.c_int, ctypes.c_int,
        u8p, u8p, u8p, u8p, u8p, u8p, ctypes.c_int, u8p, ctypes.c_int,
        u8p, u8p, u8p, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.solve_full128_from_quartets.restype = ctypes.c_int
    return lib


def worker_scan(args) -> None:
    lib = bind_lib(str(SO_LOCAL))
    mk = list(bytes.fromhex(args.mk_hex))
    rc = lib.oracle_init_secret_key(
        (ctypes.c_uint8 * 16)(*mk),
        (ctypes.c_uint8 * 16)(*DMK1),
        (ctypes.c_uint8 * 16)(*DMK2),
    )
    assert rc == 0, f"CUDA init rc={rc}"
    ver_p = (ctypes.c_uint8 * 16)()
    ver_c = (ctypes.c_uint8 * 16)()
    lib.oracle_get_test_pairs(args.R, args.seed, ver_p, ver_c)

    max_q = 2048
    qbuf = (Quartet * max_q)()
    evals = ctypes.c_uint64(0)
    ht_bytes = ctypes.c_size_t(0)
    t0 = time.monotonic()
    nq = lib.oracle_gpu_scan_range(
        args.R, 0x90, 0x90, args.start_struct, args.num_structs, args.seed,
        args.blocks, qbuf, max_q, ctypes.byref(evals), ctypes.byref(ht_bytes),
    )
    dt = time.monotonic() - t0
    assert nq >= 0, f"CUDA scan error nq={nq}"
    raw_q = ctypes.string_at(ctypes.addressof(qbuf), nq * ctypes.sizeof(Quartet))
    print(json.dumps({
        "nq": nq,
        "evals": int(evals.value),
        "ht_bytes": int(ht_bytes.value),
        "seconds": round(dt, 4),
        "g_evals_per_sec": round(evals.value / max(dt, 1e-9) / 1e9, 3),
        "ver_p_hex": bytes(ver_p).hex(),
        "ver_c_hex": bytes(ver_c).hex(),
        "qbuf_b64": base64.b64encode(raw_q).decode("ascii"),
    }))


def worker_solve(args) -> None:
    lib = bind_lib(str(SO_LOCAL))
    q_b64 = sys.stdin.read().strip() if args.qbuf_b64 == "-" else args.qbuf_b64
    raw_q = base64.b64decode(q_b64)
    nq = len(raw_q) // ctypes.sizeof(Quartet)
    qbuf = (Quartet * max(1, nq))()
    ctypes.memmove(qbuf, raw_q, nq * ctypes.sizeof(Quartet))
    ver_p = (ctypes.c_uint8 * 16)(*bytes.fromhex(args.ver_p_hex))
    ver_c = (ctypes.c_uint8 * 16)(*bytes.fromhex(args.ver_c_hex))
    found_mk = (ctypes.c_uint8 * 16)()
    out_rq = ctypes.c_int(0)
    out_tasks = ctypes.c_int(0)
    t0 = time.monotonic()
    solved = lib.solve_full128_from_quartets(
        args.R, qbuf, nq, args.cpu_threads,
        (ctypes.c_uint8 * 16)(*DMK1), (ctypes.c_uint8 * 16)(*DMK2),
        (ctypes.c_uint8 * len(VS0))(*VS0),
        (ctypes.c_uint8 * len(VS4))(*VS4),
        (ctypes.c_uint8 * len(VS12))(*VS12),
        (ctypes.c_uint8 * len(VS3))(*VS3), len(VS3),
        (ctypes.c_uint8 * len(VS7))(*VS7), len(VS7),
        ver_p, ver_c, found_mk, ctypes.byref(out_rq), ctypes.byref(out_tasks),
    )
    dt = time.monotonic() - t0
    print(json.dumps({
        "solved": int(solved),
        "recovered_hex": bytes(found_mk).hex() if solved else "",
        "right_quartets": out_rq.value,
        "t1_tasks": out_tasks.value,
        "solve_seconds": round(dt, 4),
    }))


def worker_kat_check() -> None:
    sys.path.insert(0, str(ROOT))
    sys.path.insert(0, "/tmp")
    from hight_cipher import HIGHT

    lib = bind_lib(str(SO_LOCAL))
    rng = random.Random(20261203)
    checked = 0
    for R in (22, 23, 24, 25, 32):
        for _ in range(300):
            mk = [rng.randrange(256) for _ in range(16)]
            p = [rng.randrange(256) for _ in range(8)]
            ref = HIGHT(bytes(reversed(mk)))
            c_ref = list(reversed(ref.encrypt(bytes(reversed(p)), rounds=R, final_swap=False, whitening=True)))
            out = (ctypes.c_uint8 * 8)()
            lib.hight_public_eval((ctypes.c_uint8 * 8)(*p), out, (ctypes.c_uint8 * 16)(*mk), R, 0)
            assert list(out) == c_ref, f"Mismatch at R={R}"
            back = (ctypes.c_uint8 * 8)()
            lib.hight_public_eval(out, back, (ctypes.c_uint8 * 16)(*mk), R, 1)
            assert list(back) == p, f"Inv mismatch at R={R}"
            checked += 1
    print(json.dumps({"rounds_checked": [22, 23, 24, 25, 32], "random_roundtrips_checked": checked, "status": "passed"}))


def verify_isolation(cu_path: Path) -> dict:
    txt = cu_path.read_text(encoding="utf-8")
    idx_oracle = txt.index("ISOLATED BLACK-BOX GPU ORACLE SECTION")
    solver_txt = txt[:idx_oracle]
    bad = any(sym in solver_txt for sym in ("c_secret_wk0", "c_secret_wk1", "c_secret_sk", "h_secret_mk0"))
    assert not bad, "Isolation check failed!"
    return {
        "oracle_section_offset": idx_oracle,
        "estimator_mentions_secret_arrays": bad,
        "status": "verified",
    }


def build_and_deploy(nodes: list[str], nvcc: str) -> None:
    for node in nodes:
        if node == "local":
            subprocess.run(
                [nvcc, "-O3", "-arch=native", "-shared", "-Xcompiler", "-fPIC",
                 str(CU_SRC), "-lpthread", "-o", str(SO_LOCAL)],
                check=True,
            )
        else:
            subprocess.run(["scp", "-q", *SSH_OPTS, str(CU_SRC), f"{node}:/tmp/hight_live_gpu_25r.cu"], check=True)
            subprocess.run(["scp", "-q", *SSH_OPTS, str(ROOT / "hight_cipher.py"), f"{node}:/tmp/hight_cipher.py"], check=True)
            subprocess.run(["scp", "-q", *SSH_OPTS, __file__, f"{node}:/tmp/replay_live_gpu_25r.py"], check=True)
            subprocess.run(
                ["ssh", *SSH_OPTS, node,
                 f"{nvcc} -O3 -arch=native -shared -Xcompiler -fPIC "
                 f"/tmp/hight_live_gpu_25r.cu -lpthread -o {SO_LOCAL}"],
                check=True,
            )


def run_node_cmd(node: str, argv: list[str], stdin_text: str | None = None) -> dict:
    if node == "local":
        cmd = [sys.executable, __file__, *argv]
    else:
        quoted = " ".join(argv)
        cmd = ["ssh", *SSH_OPTS, node, f"python3 /tmp/replay_live_gpu_25r.py {quoted}"]
    out = subprocess.check_output(cmd, input=stdin_text, text=True)
    return json.loads(out.strip().splitlines()[-1])


def run_gpu_trial(nodes: list[str], R: int, mk: list[int], seed: int, batch_per_gpu: int, blocks: int, cpu_threads: int) -> dict:
    mk_hex = bytes(mk).hex()
    all_raw = bytearray()
    total_evals = 0
    total_structs = 0
    ver_p_hex = ""
    ver_c_hex = ""
    gpu_sec = 0.0
    solve_sec = 0.0
    peak_g_evals = 0.0
    ht_bytes_per_gpu = 0
    t_wall0 = time.monotonic()

    for batch_idx in range(8):
        s0 = total_structs
        t_b0 = time.monotonic()
        with concurrent.futures.ThreadPoolExecutor(max_workers=len(nodes)) as ex:
            futs = [
                ex.submit(
                    run_node_cmd,
                    node,
                    [
                        "--worker-scan", "--R", str(R), "--mk-hex", mk_hex,
                        "--start-struct", str(s0 + i * batch_per_gpu),
                        "--num-structs", str(batch_per_gpu),
                        "--seed", str(seed), "--blocks", str(blocks),
                    ],
                )
                for i, node in enumerate(nodes)
            ]
            results = [f.result() for f in futs]
        gpu_sec += time.monotonic() - t_b0
        total_structs += len(nodes) * batch_per_gpu
        total_evals += sum(r["evals"] for r in results)
        peak_g_evals = max(peak_g_evals, sum(r["g_evals_per_sec"] for r in results))
        ht_bytes_per_gpu = results[0]["ht_bytes"]
        ver_p_hex = results[0]["ver_p_hex"]
        ver_c_hex = results[0]["ver_c_hex"]
        for r in results:
            all_raw.extend(base64.b64decode(r["qbuf_b64"]))

        nq_tot = len(all_raw) // ctypes.sizeof(Quartet)
        if nq_tot >= 14:
            q_b64 = base64.b64encode(bytes(all_raw)).decode("ascii")
            sres = run_node_cmd(
                nodes[0],
                [
                    "--worker-solve", "--R", str(R),
                    "--ver-p-hex", ver_p_hex, "--ver-c-hex", ver_c_hex,
                    "--cpu-threads", str(cpu_threads), "--qbuf-b64", "-",
                ],
                stdin_text=q_b64,
            )
            solve_sec += sres["solve_seconds"]
            if sres["solved"] == 1:
                wall_dt = time.monotonic() - t_wall0
                return {
                    "R": R,
                    "solved": True,
                    "exact_128bit_match": (sres["recovered_hex"] == mk_hex),
                    "secret_mk_hex": mk_hex,
                    "recovered_mk_hex": sres["recovered_hex"],
                    "batches": batch_idx + 1,
                    "structs_scanned": total_structs,
                    "total_oracle_evaluations": total_evals,
                    "log2_oracle_evaluations": round(math.log2(total_evals), 4),
                    "total_quartets_collected": nq_tot,
                    "isolated_right_quartets": sres["right_quartets"],
                    "t1_tasks_executed": sres["t1_tasks"],
                    "aggregate_gpu_g_evals_per_sec": round(peak_g_evals, 3),
                    "ht_buffer_mb_per_gpu": round(ht_bytes_per_gpu / (1024 * 1024), 2),
                    "gpu_scan_seconds": round(gpu_sec, 3),
                    "cpu_solve_seconds": round(solve_sec, 3),
                    "wall_total_seconds": round(wall_dt, 3),
                }
    return {"R": R, "solved": False, "exact_128bit_match": False, "secret_mk_hex": mk_hex}


def main() -> int:
    p = argparse.ArgumentParser(description="Replay 25r live CUDA HIGHT recovery.")
    p.add_argument("--nodes", default="local", help="Comma-separated node list ('local' or SSH hosts).")
    p.add_argument("--nvcc", default="nvcc", help="Path to nvcc compiler (default: nvcc).")
    p.add_argument("--cpu-threads", type=int, default=20, help="CPU threads for staged key solver.")
    p.add_argument("--worker-scan", action="store_true")
    p.add_argument("--worker-solve", action="store_true")
    p.add_argument("--worker-kat", action="store_true")
    p.add_argument("--R", type=int, default=25)
    p.add_argument("--mk-hex", default="")
    p.add_argument("--start-struct", type=int, default=0)
    p.add_argument("--num-structs", type=int, default=3800000)
    p.add_argument("--seed", type=int, default=12345)
    p.add_argument("--blocks", type=int, default=96)
    p.add_argument("--ver-p-hex", default="")
    p.add_argument("--ver-c-hex", default="")
    p.add_argument("--qbuf-b64", default="")
    args = p.parse_args()

    if args.worker_scan:
        worker_scan(args)
        return 0
    if args.worker_solve:
        worker_solve(args)
        return 0
    if args.worker_kat:
        worker_kat_check()
        return 0

    nodes = [n.strip() for n in args.nodes.split(",") if n.strip()]
    iso = verify_isolation(CU_SRC)
    build_and_deploy(nodes, args.nvcc)
    kat_out = run_node_cmd(nodes[0], ["--worker-kat"])
    wk_bits = round(math.log2(len(VS0) * len(VS4) * len(VS12) * len(VS3) * len(VS7)) + 88, 4)

    rng = random.Random(20261203)
    R, n_keys = 25, 3
    rows = []
    exact_cnt = 0
    for idx in range(n_keys):
        mk = [rng.randrange(256) for _ in range(16)]
        mk[0] = rng.choice(VS0)
        mk[4] = rng.choice(VS4)
        mk[12] = rng.choice(VS12)
        mk[3] = rng.choice(VS3)
        mk[7] = rng.choice(VS7)
        res = run_gpu_trial(nodes, R, mk, 0x20265000 + R * 1000 + idx * 137, 3800000, args.blocks, args.cpu_threads)
        rows.append(res)
        if res["exact_128bit_match"]:
            exact_cnt += 1
        assert res["exact_128bit_match"], f"Failed on R={R} key {idx + 1}"

    report = {
        "benchmark": f"CUDA Contiguous 25r Full 128-bit Reconstruction ({len(nodes)} GPU node(s))",
        "weak_key_class_log2": wk_bits,
        "isolation_audit": iso,
        "cipher_equivalence": kat_out,
        "results": {
            f"R={R}": {
                "R": R,
                "interval": f"[0, {R}) contiguous whitened HIGHT (78.125% of full 32 rounds)",
                "keys_tested": n_keys,
                "exact_128bit_matches": exact_cnt,
                "mean_wall_seconds": round(sum(r["wall_total_seconds"] for r in rows) / n_keys, 3),
                "trials": rows,
            }
        },
    }
    RESULTS_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Saved verified 25r replay results to {RESULTS_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
