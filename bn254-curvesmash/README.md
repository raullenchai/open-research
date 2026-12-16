# BN254 on CurveSmash: Machine-Checked #1 Submissions (`74.74` / `74.75` Bits)

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · [← Open Research Index](../README.md)

Self-contained source packages, scalar ARMv8.7-A `+ls64` assembly kernels, machine-checked ledgers, and pure-stdlib offline verifiers for our two **#1** BN254 submissions on the public [CurveSmash](https://www.yukon.org/curvesmash) (`Layr-Labs/curvesma.sh`) cryptanalysis benchmark:

| Track | Submission Package | Verified Bound (`E[W]`, `C = 20,000` scalar AArch64 insns/unit) | Status & Rank | Public Links |
| :--- | :--- | :--- | :--- | :--- |
| **`bn254-gt-dlp`** ($\mathbb{G}_T$ Discrete Log) | [`bn254-gt-dlp/bn254-c6-tgcsr-v138-gt/`](bn254-gt-dlp/bn254-c6-tgcsr-v138-gt/) | **`<= 2^74.741203441` units** (`exp_run <= 2^76.099654526`, `success >= 0.39`) | `AI validity: valid` (**#1**) | [Leaderboard](https://www.yukon.org/curvesmash?track=bn254-gt-dlp#curve-results) · [PR #6461](https://github.com/Layr-Labs/curvesma.sh/pull/6461) |
| **`bn254-pairing-inversion`** (Optimal Ate Pairing Inversion) | [`bn254-pairing-inversion/bn254-c6-tgcsr-v127-pi/`](bn254-pairing-inversion/bn254-c6-tgcsr-v127-pi/) | **`<= 2^74.754316795` units** (`exp_run <= 2^76.112767880`, `success >= 0.39`) | `AI validity: valid` (**#1**) | [Leaderboard](https://www.yukon.org/curvesmash?track=bn254-pairing-inversion#curve-results) · [PR #6452](https://github.com/Layr-Labs/curvesma.sh/pull/6452) |

---

## 1. Cost-Model Calibration: CurveSmash (`74.74` Bits) vs. Hardware-Normalized Precomputation (`~68–69` Bits)

CurveSmash (`classical-group-work-v2` / `exploratory-single-review-v1`) and academic elliptic-curve cryptanalysis measure two distinct cost metrics and operational threat models:

1. **Base Unit & Vectorization (`~3.5–4` bits: `~68b ECMUL -> ~72.2b CS20k`):**
   - Academic elliptic-curve cryptanalysis normalizes work against elliptic-curve scalar multiplications (`1 ECMUL ≈ 2^17 ≈ 131,072` ARM64 instructions) and permits wide SIMD/NEON, GPU, or ASIC vectorization, where sieving and bit-sliced/cyclotomic sparse linear algebra achieve higher parallel throughput than sequential 254-bit curve arithmetic.
   - CurveSmash uses a smaller base unit of **`20,000` scalar AArch64 integer instructions** (`~2.71` bits from unit conversion alone) and enforces `simd = 0` (`-march=armv8.7-a+ls64 -mgeneral-regs-only`), explicitly charging every scalar distributed RAM movement and page-drain instruction. Expressed in CurveSmash's `20,000`-instruction unit, our `~68–69`-bit ECMUL precomputation (`B = 2^47.6`, **220 TB peak total RAM**) corresponds to **`~2^72.2` units**.
2. **Threat Model, Memory Regime & Machine-Checked Safety Envelopes (`~2.5` bits: `~72.2b -> 74.74b`):**
   - Our paper separates one-time curve-wide factor-base precomputation (sized to **220 TB total RAM** at `B = 2^47.6`, or `B* = 2^45.5` for commodity clusters) from reusable `~52–54`-bit online Groth16 forgery.
   - CurveSmash prices an **all-in cold-start solve** (recovering a single discrete logarithm from scratch with gated success probability `>= 0.39`) inside an idealized exabyte-RAM `(B_f, B_g) = (2^64.0, 2^64.0)` order-6 (`C_6` `MONIC_M1`) tower regime (`< 2^64` B per node, `<= 2^92.04` B machine-wide). In that cold-start setting, single-target individual-log descent (`two_logs <= 2^75.7588`) dominates total work, and passing the automated formal/statistical verifier requires conservative worst-case envelopes (`BA = 4.0` boot smoothness discount, zero-abort 2-stage Bareiss LLL, zero-`H-PT` Stage-4 Band-2 Fincke–Pohst DFS, and Boole/Wald restart bounds).

---

## 2. Deterministic Contributions Over Prior CurveSmash SOTA (`74.7768` Bits)

Building on the public CurveSmash `(6, 2)` `MONIC_M1` $C_6$ STNFS architecture (`bn254-c6-v112` / `bn254-c6-v122`, PRs `#6445` and `#6446`), our submissions keep every declared exploratory premise untouched while introducing three 100%-deterministic, machine-verified improvements:

1. **Tag-Grouped Cyclotomic Sparse Row (`TG-CSR`) Multiplication-Free 32-Vector `+ls64` $\mathbb{Z}[\omega_6]$ SpMV (`_tgcsr_ext32_loop` in `kernels_v32.s`):** Replaces generic 256-bit Montgomery multiplications on $|b| = 4$ and $|b| \in [5, 255]$ cyclotomic axis coefficients in Stage-3 Cauchy–Binet Gram Block Wiedemann (`bw = (256, 32)`) with shift-add (`18.46875 <= 18.50` Ir/vec) and scalar `mul`/`umulh` (`22.43750 <= 22.45` Ir/vec vs. `42.0`), lowering `K5_CAP` from `11.50` to `10.40` (`1.193x` headroom across the 48-run `2^25..2^33` zero-loss `H3` ladder) and reducing `la` to `<= 2^67.476421596`.
2. **13-Stage `9/32 -> 23/25` Flow-Exact Bareiss 12D LLL in Zero-`H-PT` Stage-4 Band-2 (`PAIR_SETUP = 25,950,000`):** Replaces the 14-stage `15/16` pulled-back special-`q` (`|q| <= 2^175`, `p <= 2^59`) Bareiss LLL schedule with a 13-stage `23/25` schedule (`15,370,406 <= 15,450,000` Ir deterministic worst-case) while increasing `DFS_FIXED` by `+5%` to `10,500,000` Ir/prime and preserving `SIEVE_HIT = 40.0` Ir/hit across all four `part="desc_b2"` regimes (`core`, `peak`, `hi`, `dense`).
3. **Monotone Lagrange-Balanced 92-Leaf `[54.4, 59.0]` Bottom-Subbin Schedule (`BOT_R_F/G in [58..69]` in `v138-gt`):** Rebalances the 92 `0.1`-bit bottom-leaf radii inside `cells[2..117]`, simultaneously strengthening `bot_mu_min` (`1649.84 -> 1822.12`) and tightening `Phi_tree` (`0.520433 -> 0.519643`, `E[runs/log] <= 2.081783`) while lowering `two_logs` to `<= 2^75.758836697` (`claim <= 2^74.741203441`) and adding unfiltered `log_reconstruct` back-substitution auditing (`227 -> 317` ideals, `500/500` `< 540` lower-band acceptance) to `verify_h5c_omitted_incidence()`.

---

## 3. Quick Offline Verification (Pure Python 3 Stdlib)

Run the bundled quick verifier across both `#1` packages (~30 seconds, zero third-party dependencies):

```bash
python3 run_quick_verify.py
```

Or run any individual replay part directly inside either submission directory:

```bash
cd bn254-gt-dlp/bn254-c6-tgcsr-v138-gt
python3 audit_bn_cm.py                                     # Default 25-check audit
echo '{"part":"kernels"}' | python3 audit_bn_cm.py         # Live ARM64 emulation (_tgcsr_ext32_loop, +ls64, NTT)
echo '{"part":"desc_b2","which":"core"}' | python3 audit_bn_cm.py
echo '{"part":"diagnostics"}' | python3 audit_bn_cm.py
clang -arch arm64 -march=armv8.7-a+ls64 -mgeneral-regs-only -Wall -Wextra -Werror -c kernels_v32.s kernels_pt.s
```

---

## Attribution

These packages build upon prior public submissions on [Layr-Labs/curvesma.sh](https://github.com/Layr-Labs/curvesma.sh) under the CurveSmash attribution protocol, specifically the foundational `(6, 2)` `MONIC_M1` $C_6$ STNFS packages `bn254-c6-v112-gt` (`92317d89-412e-445f-aa6a-487a02634257`), `bn254-c6-v122-gt` (`7b63a712-bad9-4f1d-8e11-0d8168c21da8`, PR `#6445`), and `bn254-c6-v122-pi` (`d0936222-3d58-4a8e-ba1b-423920b9f681`, PR `#6446`).
