# BN254 Below 68 Bits: Public Verification Suite

**Authors:** Raullen Chai and Xinxin Fan (*MachineFi Labs*) · [← Open Research Index](../README.md)

Public verification artifacts accompanying our paper ***BN254 Below 68 Bits***, uniting our machine-checked **CurveSmash** scalar ARM64 packages, our live $k=12$ **`BN-31`** ($u_0 = 78$) $K_{6,35}^+$ 12D CUDA sieve & `Ring-Schur` verification suite, and our **ASAP7 7nm** Verilog RTL synthesis & 3nm/4nm wafer BOM suite.

---

## Repository Contents

| Component | Path | What It Verifies |
| :--- | :--- | :--- |
| **1. CurveSmash Scalar-Only Packages (`v138-gt`, `v127-pi`)** | [`bn254-gt-dlp/`](bn254-gt-dlp/) · [`bn254-pairing-inversion/`](bn254-pairing-inversion/) · [`run_quick_verify.py`](run_quick_verify.py) | Machine-checked scalar ARMv8.7-A `+ls64` (`simd=0`) order-6 $C_6$ STNFS submissions (`74.74` / `74.75` CS20k units) using multiplication-free `TG-CSR` SpMV ([PR #6461](https://github.com/Layr-Labs/curvesma.sh/pull/6461), [PR #6452](https://github.com/Layr-Labs/curvesma.sh/pull/6452)). |
| **2. Live $k=12$ `BN-31` ($u_0=78$) $K_{6,35}^+$ 12D CUDA Sieve & `Ring-Schur` Suite** | [`bn31_k12_demo/`](bn31_k12_demo/) | Exact algebraic twin of BN254 over $K_{6,35}^+$ ($p \bmod 35 = 33$, $s_P = -1$, Grumpkin-31 2-cycle): 42 KB shared-memory 12D CUDA siever (`509.8M` lattice points in `1.89 s` on 1× RTX 4090), `Ring-Schur` solver, $K_{6,35}^+$ Optimal Ate pairing / Schirokauer verifier, and live unit-rank-5 deduplication telemetry. |
| **3. ASAP7 7nm Verilog RTL & Synthesis Suite** | [`asic_7nm_rtl/`](asic_7nm_rtl/) | Full-precision 254-bit BN254 Verilog RTL (`bn254_tgcsr_spmv_core.v`, `bn254_split_tgcsr_spmv_core.v`, `bn254_montmul_spmv_core.v`, `bn254_gfirst_sieve_tile.v`), bit-exact C++ Verilator testbenches, golden vectors, Yosys/ABC ASAP7 7nm gate-level synthesis reports (`16.78×` area / `21.76×` power win over 256-bit Montgomery), and 300-DPI placed die-shot figures. |
| **Companion Live Pairing-Curve Breaks** | [`../mnt4-126/`](../mnt4-126/) · [`../mnt6-124/`](../mnt6-124/) | End-to-end GPU coupled-tower ($\kappa = 2$) STNFS discrete-log tables and live [`ecdlp.live`](https://ecdlp.live) key recoveries for `MNT4-126` (`2.63M` ideals, First Blood `#2787`) and `MNT6-124` (`24.62M` ideals, Global Rank `#2` `#3362`). |

> **Responsible Disclosure Note (Ethereum EIP-197 Weak-Ceremony Suite):** The controlled local 254-bit Ethereum EIP-197 `ecPairing` weak-ceremony validation suite described in Section 6.4 of the paper (`snarkjs` Groth16 & KZG10 Solidity verifiers, 6/6 Foundry tests on intentionally weak 48-bit scalar / 32-bit KDF setups) is withheld from public release to avoid facilitating opportunistic scanning of legacy contracts. It is available to the Ethereum Foundation and authorized security reviewers upon request.

---

## 1. Quick Offline Verification

### A. CurveSmash Scalar Packages (`~30 s`, Pure Python 3 Stdlib)
```bash
python3 run_quick_verify.py
```
Or run individual replay checks directly inside either submission directory:
```bash
cd bn254-gt-dlp/bn254-c6-tgcsr-v138-gt
python3 audit_bn_cm.py                                     # Default 25-check audit
echo '{"part":"kernels"}' | python3 audit_bn_cm.py         # Live ARM64 emulation (_tgcsr_ext32_loop, +ls64, NTT)
echo '{"part":"desc_b2","which":"core"}' | python3 audit_bn_cm.py
echo '{"part":"diagnostics"}' | python3 audit_bn_cm.py
```

### B. Live $k=12$ `BN-31` ($u_0=78$) $K_{6,35}^+$ Algebra & Telemetry
See [`bn31_k12_demo/README.md`](bn31_k12_demo/README.md) for the RTX 4090 telemetry receipt (`results/bn31_k12_silicon_receipt.json`) and CUDA build commands, or verify the $K_{6,35}^+$ tower algebra locally:
```bash
cd bn31_k12_demo
python3 -B verify_bn43_tower.py
```

### C. ASAP7 7nm RTL & Gate-Level Synthesis Reports
See [`asic_7nm_rtl/README.md`](asic_7nm_rtl/README.md) for the four synthesizable 254-bit Verilog cores (`rtl/`), C++ Verilator testbenches (`tb/`), golden vectors (`vectors/`), and Yosys/ABC ASAP7 7nm synthesis logs (`reports/*_asap7_stat.txt`):
```bash
cd asic_7nm_rtl
head -n 20 reports/tgcsr_asap7_stat.txt reports/montmul_asap7_stat.txt
```

---

## 2. CurveSmash Submission Details (`74.74` / `74.75` CS20k Units)

| Track | Submission Package | Verified Bound (`E[W]`, `C = 20,000` scalar AArch64 insns/unit) | Status & Rank | Public Links |
| :--- | :--- | :--- | :--- | :--- |
| **`bn254-gt-dlp`** ($\mathbb{G}_T$ Discrete Log) | [`bn254-gt-dlp/bn254-c6-tgcsr-v138-gt/`](bn254-gt-dlp/bn254-c6-tgcsr-v138-gt/) | **`<= 2^74.741203441` units** (`exp_run <= 2^76.099654526`, `success >= 0.39`) | `AI validity: valid` (**#1**) | [Leaderboard](https://www.yukon.org/curvesmash?track=bn254-gt-dlp#curve-results) · [PR #6461](https://github.com/Layr-Labs/curvesma.sh/pull/6461) |
| **`bn254-pairing-inversion`** (Optimal Ate Pairing Inversion) | [`bn254-pairing-inversion/bn254-c6-tgcsr-v127-pi/`](bn254-pairing-inversion/bn254-c6-tgcsr-v127-pi/) | **`<= 2^74.754316795` units** (`exp_run <= 2^76.112767880`, `success >= 0.39`) | `AI validity: valid` (**#1**) | [Leaderboard](https://www.yukon.org/curvesmash?track=bn254-pairing-inversion#curve-results) · [PR #6452](https://github.com/Layr-Labs/curvesma.sh/pull/6452) |

### Cost-Model Relationship: CurveSmash (`74.74` CS20k Units) vs. Order-12 Precomputation (`67.8` Bits ECMUL)
1. **Unit Conversion (`~2.71` bits):** CurveSmash charges `20,000` scalar AArch64 integer instructions per unit (`1 u = 1 CS20k`, `simd=0`), whereas elliptic-curve security normalizes against `1 ECMUL ≈ 131,072` ARM64 instructions (`ECMUL = u - 2.71 b`).
2. **Tower Order & Threat Model:** The CurveSmash packages above solve a single cold-start discrete log in the order-6 (`C_6`) `MONIC_M1` scalar-only (`simd=0`) model (`74.74 u`). Our main paper (*BN254 Below 68 Bits*) unlocks the minimal BN254-inert order-12 sextic tower $K_{6,35}^+$ (`144×` quadratic linear-algebra compression), implicit `Ring-Schur` elimination, and hardware-accelerated (`NEON`/GPU/ASIC) execution, lowering one-time curve-wide Phase-A precomputation to **`67.8` bits ECMUL** (**`66.2` bits** benchmark-calibrated) and reusable Phase-B per-target queries to **`49.9–50.6` bits** from a `26.6 TiB` table.

---

## Attribution

The CurveSmash packages in `bn254-gt-dlp/` and `bn254-pairing-inversion/` build upon prior public submissions on [Layr-Labs/curvesma.sh](https://github.com/Layr-Labs/curvesma.sh) under the CurveSmash attribution protocol, specifically `bn254-c6-v112-gt` (`92317d89-412e-445f-aa6a-487a02634257`), `bn254-c6-v122-gt` (`7b63a712-bad9-4f1d-8e11-0d8168c21da8`, PR `#6445`), and `bn254-c6-v122-pi` (`d0936222-3d58-4a8e-ba1b-423920b9f681`, PR `#6446`).
