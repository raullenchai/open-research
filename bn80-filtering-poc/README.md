# $C_{12}$-Folded STNFS & $\mathbb{Z}[\zeta_{12}]$ UP-SGE Verification PoC

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · **Upstream GPU Sieving Pool:** [`../bn80-pouw-pool/`](../bn80-pouw-pool/) · [← Open Research Index](../README.md)

A self-contained, **zero-dependency C++17 + Python 3** proof-of-concept verifying the core **cyclotomic unit-pivot filtering assumption** behind our $K_{6,35}^+$ coupled CM tower STNFS cryptanalysis of pairing-friendly BN curves ($k=12$):

> **Does restricting Structured Gaussian Elimination (SGE) pivots strictly to the 12 cyclotomic torsion units $\{\pm\zeta_{12}^j\} \subset \mathbb{Z}[\zeta_{12}]^\times$ (`UP-SGE`) preserve the exact matrix compression of unrestricted $\mathbb{F}_r$ SGE — with zero hidden column inflation — on 100% real sieved relations?**

---

## Important Naming & Scope Clarification (Read First!)

> **Directory / Binary Naming:** This directory is named `bn80-filtering-poc` (binary `build/bn80_stnfs`) for link stability from our initial design draft, **not** because `--preset target-bn80 --poly special48` can be sieved end-to-end on a laptop CPU.
>
> - **For a 100% real-sieved, laptop-reproducible end-to-end DLP attack**, run **`--preset conj-bn32`** (`32.12-bit` $p$, **`385.47-bit`** $\mathbb{F}_{p^{12}}^\times$, `--poly conj24`, default preset): `~0.9 GiB` RAM/thread, `91.1 min` on 28-core M3 Ultra (or ~3–6 hours on an 8-core laptop).
> - **Do NOT run CPU Stage 1 sieving on `--preset target-bn80 --poly special48`**: the degree-48 Special BN polynomial $f_{\text{BN}}(X)$ imposes an unconditional norm floor $|N_f(a_0, a_1)| \ge 2^{44.54}$ independent of $u$ (and hundreds of bits on BN80), so linear CPU sieving produces `0` relations in hours while consuming `~3–4 GB` RAM/thread. The CLI now guards against this automatically unless `--allow-infeasible-special48-sieve` is explicitly passed.
> - **Why Pollard's $\rho$ is faster at 32–80 bits:** On small BN curves (`32–80` bits), standard $G_1$ Pollard's $\rho$ is orders of magnitude faster than STNFS (the STNFS crossover over $G_1$ Pollard's $\rho$ occurs around `~140–150` bits). The purpose of this PoC is strictly to validate the **$C_{12}$-folded $\mathbb{Z}[\zeta_{12}]$ `UP-SGE` + `TG-CSR` Block Wiedemann + Phase-B descent** pipeline on genuine sieved relations.

---

## What This PoC Proves — and What It Does NOT Claim

### Proven (100% Real-Sieved End-to-End Run, Zero Synthetic Data, Zero Oracle)

On a single 28-core Apple M3 Ultra (`91.1 minutes` wall-clock), we executed a complete from-scratch discrete logarithm attack on **`conj-bn32`** ($u = -107$, $p = 4{,}675{,}038{,}223$, **$\mathbb{F}_{p^{12}}^\times = 385.47\text{ bits}$**, $E(\mathbb{F}_p): y^2 = x^3 + 10$) over the exact $K_{6,35}^+$ base field with $C_{12}$ Galois folding (`--poly conj24`):

1. **Stage 1 — Real MITM Sieving (`64.2 min`):** `29,750` special-$q$ boxes, `1.56T` candidates $\to$ **`200,097` unique real $C_{12}$-folded relations** (`0` invalid).
2. **Stage 2 — Real 2-Core & Side-by-Side 3-Regime SGE Ablation (`11.6 s`):** Real 2-core **`140,223 × 109,276`** (`+30,947` surplus), pruned `+4%` to `113,647 × 109,276`, then filtered side-by-side on the **exact same real matrix**:

| SGE Pivot Regime (Identical 100% Real 2-Core) | Post Rows × Cols | Compression | `Avg L_0` | `L_1 / L_0` | `TG-CSR` Slots | `Non-Cyc` | Col Delta vs. $\mathbb{F}_r$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **12-Unit $\mathbb{Z}[\zeta_{12}]$ `UP-SGE` ($\pm\zeta_{12}^j$)** | **`32,935 × 28,564`** | **`3.83×`** | `90.01` | **`1.112`** | `3,295,538` | **`0.000%`** | **`+0 (+0.000%)`** |
| **36-Unit $\mathbb{Z}[\zeta_{12}]$ `CUP-SGE`** | `32,935 × 28,564` | `3.83×` | `90.01` | `1.112` | `3,295,538` | `0.000%` | `+0 (+0.000%)` |
| **Unrestricted $\mathbb{F}_r$ SGE (Baseline)** | `32,935 × 28,564` | `3.83×` | `90.01` | `1.112*` | `3,295,191` | `0.016%` | — |

3. **Stage 3 — Addition-Only `TG-CSR` Block Wiedemann (`19.0 min`):** `0` modular multiplications in the SpMV inner loop; back-substituted all `109,276 / 109,276` virtual logs with **`0` contradictions** across all `140,223` unreduced real 2-core rows.
4. **Stage 4 — Hold-Out Audit & Phase-B Descent (`7.7 min`):** `100/100` hold-out $G_T$ checks **PASS**; recovered **`k = 4370664966`** for unknown-$k$ SHA-256 hash-to-curve challenge `"ZKNOX-BN-FILTERING-POC-u=-107"` ($Q_1 = (4489240759, 2968702561)$), independently verified **`[k]G_1 == Q_1` PASS**.

Full telemetry, independent Python verification, and raw logs are archived in [`REAL_E2E_RUN_REPORT.md`](REAL_E2E_RUN_REPORT.md).

### What This PoC Does NOT Claim (and Synthetic Benchmark Limitations)

- **Synthetic `--benchmark-filtering` is strictly a relative pivot-regime microbenchmark — NOT a predictor of real core width, density, or percolation thresholds.**
  - *Acknowledgment & Bugfix:* We thank **Renaud Dubois** for flagging that our earlier `--benchmark-filtering` generator hardcoded `n_lp = 3 * n_fb` (ignoring the preset's actual $(B, L]$ bounds), which produced a `5.5×` narrower synthetic core on `conj-bn32` (`~5,190` cols vs. the real `28,564` cols). We fixed `--benchmark-filtering` to size LP pools from the actual PNT $(B, L]$ orbit count (bringing the synthetic 2-core to `139.8k × 92.5k` vs. real `140.2k × 109.3k`), and also fixed an orphan-column cancellation guard in SGE (`seed 42` invariance regression) and `Conj24` 2-SM compatibility.
  - Even with PNT-matched LP pools, synthetic i.i.d. Zipf rows still have lower initial distinct-prime density (`avg_L0 = 7.72` vs. real `14.47`) and therefore yield `~2×` narrower post-SGE cores (`14.3k` vs. real `28.6k`). Accordingly, **we do not use synthetic matrices to predict absolute core widths or extrapolate to `BN80 Special48` or `BN254`** — only real sieved runs measure true matrix width.
- **Larger Real-Sieved End-to-End Data Points:** For much larger 100% real-sieved pairing-friendly STNFS runs (no synthetic data), see our companion GPU campaigns in this repository:
  - [`../mnt6-124/`](../mnt6-124/): **744-bit** $\mathbb{F}_{p^6}^\times$ (`MNT6-124`, **`29,847,890`** real GPU relations $\to$ `24.62M` real 2-core $\to$ **`4.60M × 4.60M`** real filtered core, broken & verified live on `ecdlp.live`).
  - [`../mnt4-126/`](../mnt4-126/): **503-bit** $\mathbb{F}_{p^4}^\times$ (`MNT4-126`, **`2,903,879`** real GPU relations $\to$ **`424k × 424k`** real filtered core, Global First Blood on `ecdlp.live`).

---

## Why `--poly conj24`?

Swapping **only** Stage 1's polynomial pair from degree-48 `special48` to our **Eisenstein degree-24 Conjugation tower** ($g(X) = c_1 X^2 - c_0 \tau_0$, $f(X) = X^4 + \tau_0 X^2 + \tau_0^2$) over the **exact same $K_{6,35}^+$ base field** preserves 100% of the $C_{12}$ Galois folding, $\mathbb{Z}[\zeta_{12}]$ ideal-orbit matrix, `UP-SGE` filtering, `TG-CSR` Block Wiedemann, and Phase-B descent backend — enabling a genuine laptop-reproducible end-to-end DLP proof.

---

## Quickstart (macOS Apple Silicon & Linux)

Requires only a C++17 compiler (`clang++` or `g++`, `-pthread`) and Python 3. Zero third-party libraries.

```bash
# 1. Build (0 warnings under -Wall -Wextra -Wpedantic)
make

# 2. Run the C++17 unit & integration test suite (Int320, Z[zeta_12], MITM, UP-SGE, TG-CSR BW, Pairing)
make test

# 3. Verify K_{6,35}^+ algebra, tower norms, Galois action, & mod-r^2 Schirokauer maps (incl. target-bn80)
make algebra
```

### Reproduce the Experiments

```bash
# 1) Full 100% real-sieved end-to-end DLP attack (~0.9 GiB RAM/thread; ~91 min on 28-core M3 Ultra):
#    Adjust --threads to fit your RAM (e.g., --threads 8 uses ~7.2 GiB RAM on a 32 GB laptop).
./build/bn80_stnfs --preset conj-bn32 --challenge-mode unknown --threads 8 --out-dir data/real_e2e_conj_bn32

# 2) Quick 6-second Stage 1 real-sieve sanity shard (4 special-q boxes -> ~840 real unique relations):
./build/bn80_stnfs --preset conj-bn32 --challenge-mode unknown --threads 4 --q-start 0 --q-end 4 --out-dir /tmp/conj_bn32_smoke

# 3) Algebra, pairing & mod-r^2 Schirokauer rank check on target-bn80 (deg-48 Special48):
./build/bn80_stnfs --preset target-bn80 --check-algebra-only

# 4) Synthetic UP-SGE vs Unrestricted F_r-SGE relative pivot-overhead microbenchmark (~2.5 s):
./build/bn80_stnfs --preset target-bn80 --benchmark-filtering
```

---

## Repository Layout

- `include/`, `src/`: Zero-dependency C++17 implementation (`Int320`, `Z[zeta_12]`, $K_{6,35}^+$ coupled CM tower, MITM special-$q$ siever, 2-core + 3-regime `UP-SGE`/`CUP-SGE`/$\mathbb{F}_r$-SGE, Dual-Eisenstein `TG-CSR` Block Wiedemann, $\mathbb{F}_{p^{12}}$ pairing & Phase-B descent).
- `tests/`: Automated C++17 unit & integration test suite (`make test`).
- `scripts/`: Independent Python 3 algebraic verifier (`verify_algebra.py`) and shard merger (`merge_shards.py`).
- `REAL_E2E_RUN_REPORT.md`: Complete telemetry and raw logs from the 91.1-minute M3 Ultra real-sieved `conj-bn32` run.
