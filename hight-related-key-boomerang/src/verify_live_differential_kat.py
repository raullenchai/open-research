#!/usr/bin/env python3
"""Differential-KAT & Isolation Verification Driver for Live Native HIGHT Solvers.

Compiles `src/hight_live_cpu_16r_20r.c` as a shared library (ARM64 NEON) and
verifies exact encryption/decryption equivalence against `src/hight_cipher.py`
across R in {16, 20, 22, 23, 24, 25, 32}, including all three ISO/IEC 18033-3
KAT vectors, plus static source-level isolation audits on both the CPU C11 and
GPU CUDA solvers.

Optionally accepts `--gpu-so <path>` to run the same differential-KAT suite on
a compiled `hight_live_gpu_23r_24r.so` or `hight_live_gpu_25r.so` library via
its exported `hight_public_eval` symbol.

Usage:
    python3 src/verify_live_differential_kat.py
    python3 src/verify_live_differential_kat.py --gpu-so ./hight_live_gpu_23r_24r.so
"""
from __future__ import annotations

import argparse
import ctypes
import platform
import random
import subprocess
import sys
import tempfile
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SRC_DIR))

from hight_cipher import HIGHT, DELTA  # noqa: E402

KATS = [
    ("00112233445566778899aabbccddeeff", "0000000000000000", "00f418aed94f03f2"),
    ("ffeeddccbbaa99887766554433221100", "0011223344556677", "23ce9f72e543e6d8"),
    ("8905d40a3794f3e9f17917088f4fe388", "62c57e32180d6dd7", "dde47722312ebce4"),
]
ROUNDS_LIST = (16, 20, 22, 23, 24, 25, 32)


def mk_to_sk(mk: list[int]) -> list[int]:
    sk = [0] * 128
    for i in range(8):
        for j in range(8):
            sk[16 * i + j] = (mk[(j - i) % 8] + DELTA[16 * i + j]) & 0xFF
            sk[16 * i + j + 8] = (mk[8 + ((j - i) % 8)] + DELTA[16 * i + j + 8]) & 0xFF
    return sk


def audit_isolation() -> None:
    cpu_txt = (SRC_DIR / "hight_live_cpu_16r_20r.c").read_text(encoding="utf-8")
    idx_cpu = cpu_txt.index(" * BLACK-BOX ORACLE MODULE (Secret key declared ONLY below solver!)")
    assert idx_cpu > cpu_txt.index("solve_hight_live_5mb"), "Oracle boundary must follow full solver"
    solver_cpu = cpu_txt[:idx_cpu]
    for sym in ("g_oracle_mk", "g_oracle_sk", "g_oracle_R"):
        assert sym not in solver_cpu, f"CPU solver references secret symbol {sym}"

    for cu_name in ("hight_live_gpu_23r_24r.cu", "hight_live_gpu_25r.cu"):
        cu_path = SRC_DIR / cu_name
        if not cu_path.exists():
            continue
        cu_txt = cu_path.read_text(encoding="utf-8")
        idx_cu = cu_txt.index("ISOLATED BLACK-BOX GPU ORACLE SECTION")
        solver_cu = cu_txt[:idx_cu]
        for sym in ("c_secret_wk0", "c_secret_wk1", "c_secret_sk", "h_secret_mk0"):
            assert sym not in solver_cu, f"{cu_name} solver references secret symbol {sym}"
    print("[PASS] Static oracle-isolation audit passed for CPU C11 and GPU CUDA solvers.")


def verify_cpu_so(n_rand: int = 50) -> None:
    arch = platform.machine().lower()
    if arch not in ("arm64", "aarch64"):
        print(f"[SKIP] CPU solver uses ARM64 NEON intrinsics (current host arch: {arch}).")
        return

    with tempfile.TemporaryDirectory(prefix="hight_kat_") as td:
        so_path = Path(td) / "hight_live_cpu_16r_20r.so"
        subprocess.run(
            ["cc", "-O3", "-shared", "-fPIC", str(SRC_DIR / "hight_live_cpu_16r_20r.c"), "-o", str(so_path), "-lpthread"],
            check=True,
        )
        lib = ctypes.CDLL(str(so_path))
        u8p = ctypes.POINTER(ctypes.c_uint8)
        lib.hight_encrypt_r.argtypes = [u8p, u8p, u8p, u8p, ctypes.c_int]
        lib.hight_decrypt_r.argtypes = [u8p, u8p, u8p, u8p, ctypes.c_int]
        lib.oracle_init.argtypes = [u8p, ctypes.c_int, u8p, u8p]
        # Trigger table initialization via oracle_init with zero key
        z16 = (ctypes.c_uint8 * 16)()
        lib.oracle_init(z16, 32, z16, z16)

        # 1. Official 32-round KATs
        for k_hex, p_hex, c_hex in KATS:
            mk = list(reversed(bytes.fromhex(k_hex)))
            pt = list(reversed(bytes.fromhex(p_hex)))
            sk = mk_to_sk(mk)
            out_c = (ctypes.c_uint8 * 8)()
            out_p = (ctypes.c_uint8 * 8)()
            lib.hight_encrypt_r((ctypes.c_uint8 * 8)(*pt), out_c, (ctypes.c_uint8 * 16)(*mk), (ctypes.c_uint8 * 128)(*sk), 32)
            assert bytes(reversed(list(out_c))).hex() == c_hex
            lib.hight_decrypt_r(out_c, out_p, (ctypes.c_uint8 * 16)(*mk), (ctypes.c_uint8 * 128)(*sk), 32)
            assert bytes(reversed(list(out_p))).hex() == p_hex

        # 2. Differential tests across R in {16, 20, 22, 23, 24, 25, 32}
        rng = random.Random(0x4849474854)
        checked = 0
        for R in ROUNDS_LIST:
            for _ in range(n_rand):
                mk = [rng.randrange(256) for _ in range(16)]
                pt = [rng.randrange(256) for _ in range(8)]
                sk = mk_to_sk(mk)
                ref = HIGHT(bytes(reversed(mk)))
                c_ref = list(reversed(ref.encrypt(bytes(reversed(pt)), rounds=R, final_swap=False, whitening=True)))
                out_c = (ctypes.c_uint8 * 8)()
                out_p = (ctypes.c_uint8 * 8)()
                lib.hight_encrypt_r((ctypes.c_uint8 * 8)(*pt), out_c, (ctypes.c_uint8 * 16)(*mk), (ctypes.c_uint8 * 128)(*sk), R)
                assert list(out_c) == c_ref, f"CPU encrypt mismatch at R={R}"
                lib.hight_decrypt_r(out_c, out_p, (ctypes.c_uint8 * 16)(*mk), (ctypes.c_uint8 * 128)(*sk), R)
                assert list(out_p) == pt, f"CPU decrypt mismatch at R={R}"
                checked += 1
        print(f"[PASS] CPU C11/NEON differential-KAT verified: 3 official KATs + {checked} random roundtrips across R={list(ROUNDS_LIST)}.")


def verify_gpu_so(gpu_so: Path, n_rand: int = 50) -> None:
    lib = ctypes.CDLL(str(gpu_so.resolve(strict=True)))
    u8p = ctypes.POINTER(ctypes.c_uint8)
    lib.hight_public_eval.argtypes = [u8p, u8p, u8p, ctypes.c_int, ctypes.c_int]

    for k_hex, p_hex, c_hex in KATS:
        mk = list(reversed(bytes.fromhex(k_hex)))
        pt = list(reversed(bytes.fromhex(p_hex)))
        out_c = (ctypes.c_uint8 * 8)()
        out_p = (ctypes.c_uint8 * 8)()
        lib.hight_public_eval((ctypes.c_uint8 * 8)(*pt), out_c, (ctypes.c_uint8 * 16)(*mk), 32, 0)
        assert bytes(reversed(list(out_c))).hex() == c_hex
        lib.hight_public_eval(out_c, out_p, (ctypes.c_uint8 * 16)(*mk), 32, 1)
        assert bytes(reversed(list(out_p))).hex() == p_hex

    rng = random.Random(0x4849474854)
    checked = 0
    for R in ROUNDS_LIST:
        for _ in range(n_rand):
            mk = [rng.randrange(256) for _ in range(16)]
            pt = [rng.randrange(256) for _ in range(8)]
            ref = HIGHT(bytes(reversed(mk)))
            c_ref = list(reversed(ref.encrypt(bytes(reversed(pt)), rounds=R, final_swap=False, whitening=True)))
            out_c = (ctypes.c_uint8 * 8)()
            out_p = (ctypes.c_uint8 * 8)()
            lib.hight_public_eval((ctypes.c_uint8 * 8)(*pt), out_c, (ctypes.c_uint8 * 16)(*mk), R, 0)
            assert list(out_c) == c_ref, f"GPU public_eval encrypt mismatch at R={R}"
            lib.hight_public_eval(out_c, out_p, (ctypes.c_uint8 * 16)(*mk), R, 1)
            assert list(out_p) == pt, f"GPU public_eval decrypt mismatch at R={R}"
            checked += 1
    print(f"[PASS] GPU shared library ({gpu_so.name}) differential-KAT verified: 3 official KATs + {checked} random roundtrips across R={list(ROUNDS_LIST)}.")


def main() -> int:
    p = argparse.ArgumentParser(description="Differential-KAT & isolation verification for native HIGHT solvers.")
    p.add_argument("--gpu-so", type=Path, default=None, help="Optional compiled GPU .so to test via hight_public_eval.")
    p.add_argument("--n-rand", type=int, default=50, help="Random roundtrips per round count (default: 50).")
    args = p.parse_args()

    audit_isolation()
    verify_cpu_so(n_rand=args.n_rand)
    if args.gpu_so is not None:
        verify_gpu_so(args.gpu_so, n_rand=args.n_rand)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
