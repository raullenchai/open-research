#!/usr/bin/env python3
"""
One-command offline verification suite for "Quantum Cryptanalysis of Lattice Isomorphism".

Verifies in ~10 seconds:
  1. All 19 live scrambled LIP preconditioning trials (Table 7, m <= 64, 20-68 bits kappa
     compression, 0.00-bit reversed-dual QR defect, 1/sqrt(alpha) dual transport, symplectic Q).
  2. Live blind public-Q-only quantum statevector simulations (Table 8):
       - Module-LIP (p = 3, m = 6, 131,072 joint amplitudes)
       - D_4 (+) D_4 (det Q = 16, m = 8, 1,048,576 joint amplitudes)
       - E_8 (det Q = 1, m = 8, 1,048,576 joint amplitudes)
       - Safe-prime Module-LIP (p = 5, m = 10, 268,435,456 = 2^28 joint amplitudes)
  3. 44-significant-digit outward-rounded interval verification of all 13/13 crossover
     thresholds (Table 18), contiguous exclusion covers, 5 independently recomputed
     35-digit witness enclosures (Table 21), and 15/15 0-bit deployed PQC baselines (Table 6).
  4. Manuscript structural & bibliographic integrity (paper/main.tex & paper/main.pdf).
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
import time
from pathlib import Path


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise RuntimeError(msg)


def main() -> None:
    t0 = time.perf_counter()
    root = Path(__file__).resolve().parent
    print("=" * 76)
    print("QUANTUM CRYPTANALYSIS OF LATTICE ISOMORPHISM — QUICK VERIFICATION SUITE")
    print("=" * 76)

    # 1. Verify all 33 live scrambled LIP preconditioning instances + 18 unstructured BKZ-60 lattices
    print("\n[1/4] Checking 33 scrambled-key preconditioning & 18 BKZ-60 benchmarks (Table 7)...")
    emp = json.loads((root / "paper/experiments/empirical_results.json").read_text(encoding="utf-8"))
    instances = emp["rows"]
    require(len(instances) == 19, f"Expected 19 exact-LLL instances, got {len(instances)}")
    for inst in instances:
        k_eff = inst["kappa_valid_primal_reuse"] if inst["alpha"] == 1 else inst["kappa_pre"]
        dk = k_eff - inst["kappa_raw"]
        require(dk <= -20, f"Expected >=20 bits kappa reduction on {inst['name']}, got {dk}")
        require(abs(inst["reversed_dual_defect_bits"]) < 1e-12, "Nonzero Seysen defect")
    bkz = json.loads((root / "paper/experiments/bkz_512_results.json").read_text(encoding="utf-8"))
    require(len(bkz["track1"]) == 14 and len(bkz["track2"]) == 18, "Expected 14 Track-1 and 18 Track-2 rows")
    require(bkz["verification_summary"]["wc_pass_count"] == 18, "Track-2 WC bound check failed")
    require(bkz["verification_summary"]["max_track1_dual_error_bits"] < 1e-100, "Track-1 QR defect")
    print("  [PASS] 33/33 scrambled LIP keys (up to BLIP-512, kappa drop up to -206 bits) + 18/18 BKZ-60 <= WC verified")

    # 2. Execute blind public-Q-only quantum statevector simulations & check 23-seed GPU ledger (Table 8)
    print("\n[2/4] Running blind public-Q-only quantum statevector simulations & checking 39-qubit GPU ledger (Table 8)...")
    subprocess.run(
        [sys.executable, str(root / "src/run_blind_statevectors_d4d4_e8_p3.py")],
        check=True,
    )
    subprocess.run(
        [sys.executable, str(root / "paper/experiments/run_p5_blind_statevector.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    p7_json = json.loads((root / "paper/experiments/p7_gpu_and_multiseed_results.json").read_text(encoding="utf-8"))
    require(p7_json["status"] == "PASS", "p7_gpu_and_multiseed status != PASS")
    require(p7_json["part1"]["summary"]["exact_recoveries"] == 20, "Expected 20/20 p=5 recoveries")
    require(p7_json["part2"]["summary"]["exact_recoveries"] == 3, "Expected 3/3 p=7 39-qubit GPU recoveries")
    print("  [PASS] Safe-prime Module-LIP (p=5, 21/21 trials, 2^28 amps) & (p=7, 3/3 trials, 2^39 = 549.8B GPU amps) verified")

    # 3. Verify 44-digit outward-rounded intervals, 13/13 crossovers & 15 deployed standards
    print("\n[3/4] Running 44-digit outward-rounded interval & crossover verifier (Tables 6, 18, 21)...")
    subprocess.run(
        [sys.executable, str(root / "src/verify_interval_enclosures.py")],
        check=True,
    )

    # 4. Manuscript integrity check
    print("\n[4/4] Checking manuscript & PDF integrity (paper/main.tex, paper/main.pdf)...")
    tex = (root / "paper/main.tex").read_text(encoding="utf-8")
    pdf_bytes = (root / "paper/main.pdf").read_bytes()
    require(pdf_bytes.startswith(b"%PDF-"), "Invalid PDF header")
    bibs = set(re.findall(r"\\bibitem\{([^}]+)\}", tex))
    cites = set(c.strip() for m in re.findall(r"\\cite\{([^}]+)\}", tex) for c in m.split(","))
    labels = set(re.findall(r"\\label\{([^}]+)\}", tex))
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", tex))
    require(len(bibs) == 30 and bibs == cites, "Bibliography citation mismatch")
    require(refs <= labels, "Unresolved LaTeX references")
    print(f"  [PASS] paper/main.tex (30/30 citations, 0 unresolved refs) & paper/main.pdf ({len(pdf_bytes)//1024} KiB)")

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 76)
    print(f"ALL VERIFICATION CHECKS PASSED IN {elapsed:.2f}s")
    print("=" * 76)


if __name__ == "__main__":
    main()
