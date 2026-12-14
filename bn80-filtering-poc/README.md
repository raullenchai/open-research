# $C_{12}$-Folded STNFS & $\mathbb{Z}[\zeta_{12}]$ UP-SGE Verification PoC

A self-contained, **zero-dependency C++17 + Python 3** proof-of-concept verifying the core filtering assumption behind our $K_{6,35}^+$ coupled CM tower STNFS cryptanalysis of pairing-friendly BN curves ($k=12$):

> **Does restricting Structured Gaussian Elimination (SGE) pivots strictly to the 12 cyclotomic torsion units $\{\pm\zeta_{12}^j\} \subset \mathbb{Z}[\zeta_{12}]^\times$ (`UP-SGE`) preserve the exact matrix compression of unrestricted $\mathbb{F}_r$ SGE — with zero hidden column inflation — on 100% real sieved relations?**

## Key Result (100% Real-Sieved End-to-End Attack, Zero Oracle)

On a single 28-core Apple M3 Ultra (`91.1 minutes` wall-clock), we executed a complete from-scratch discrete logarithm attack on **`conj-bn32`** ($u = -107$, $p = 4{,}675{,}038{,}223$, **$\mathbb{F}_{p^{12}}^\times = 385.47\text{ bits}$**, $E(\mathbb{F}_p): y^2 = x^3 + 10$) over the exact $K_{6,35}^+$ base field with $C_{12}$ Galois folding (`--poly conj24`), recovering the exact private key for a zero-oracle SHA-256 hash-to-curve challenge point:

1. **Stage 1 — Real MITM Sieving (`64.2 min`):** `29,750` special-$q$ boxes, `1.56T` candidates $\to$ **`200,097` unique real $C_{12}$-folded relations** (`0` invalid).
2. **Stage 2 — Real 2-Core & 3-Regime SGE Ablation (`11.6 s`):** Real 2-core **`140,223 × 109,276`** (`+30,947` surplus), pruned `+4%` to `113,647 × 109,276`, then filtered side-by-side:

| SGE Pivot Regime (Identical 100% Real 2-Core) | Post Rows × Cols | Compression | `Avg L_0` | `L_1 / L_0` | `TG-CSR` Slots | `Non-Cyc` | Col Delta vs. $\mathbb{F}_r$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **12-Unit $\mathbb{Z}[\zeta_{12}]$ `UP-SGE` ($\pm\zeta_{12}^j$)** | **`32,935 × 28,564`** | **`3.83×`** | `90.01` | **`1.112`** | `3,295,538` | **`0.000%`** | **`+0 (+0.000%)`** |
| **36-Unit $\mathbb{Z}[\zeta_{12}]$ `CUP-SGE`** | `32,935 × 28,564` | `3.83×` | `90.01` | `1.112` | `3,295,538` | `0.000%` | `+0 (+0.000%)` |
| **Unrestricted $\mathbb{F}_r$ SGE (Baseline)** | `32,935 × 28,564` | `3.83×` | `90.01` | `1.112*` | `3,295,191` | `0.016%` | — |

3. **Stage 3 — Addition-Only `TG-CSR` Block Wiedemann (`19.0 min`):** `0` modular multiplications in the SpMV inner loop; back-substituted all `109,276 / 109,276` virtual logs with **`0` contradictions** across all `140,223` unreduced real 2-core rows.
4. **Stage 4 — Hold-Out Audit & Phase-B Descent (`7.7 min`):** `100/100` hold-out $G_T$ checks **PASS**; recovered **`k = 4370664966`** for unknown-$k$ challenge `"ZKNOX-BN-FILTERING-POC-u=-107"` ($Q_1 = (4489240759, 2968702561)$), independently verified **`[k]G_1 == Q_1` PASS**.

Full telemetry, independent Python verification, and raw logs are archived in [`REAL_E2E_RUN_REPORT.md`](REAL_E2E_RUN_REPORT.md).

---

## Why `--poly conj24`?

The degree-48 Special BN polynomial $f_{\text{BN}}(X)$ imposes an unconditional norm floor $|N_f(a_0, a_1)| \ge 2^{44.54}$ independent of the seed $u$, making small-prime laptop sieving ($35\text{b}$–$80\text{b}$) infeasible with linear relations. Swapping **only** Stage 1's polynomial pair to our **Eisenstein degree-24 Conjugation tower** ($g(X) = c_1 X^2 - c_0 \tau_0$, $f(X) = X^4 + \tau_0 X^2 + \tau_0^2$) over the **exact same $K_{6,35}^+$ base field** preserves 100% of the $C_{12}$ Galois folding, $\mathbb{Z}[\zeta_{12}]$ ideal-orbit matrix, `UP-SGE` filtering, `TG-CSR` Block Wiedemann, and Phase-B descent backend — enabling a genuine laptop-reproducible end-to-end DLP proof. The binary also includes the full `target-bn80` (`789,012`-row) 3-regime filtering ablation (`--preset target-bn80 --benchmark-filtering`).

---

## Quickstart (macOS Apple Silicon & Linux)

Requires only a C++17 compiler (`clang++` or `g++`, `-pthread`) and Python 3. Zero third-party libraries.

```bash
# 1. Build (0 warnings under -Wall -Wextra -Wpedantic)
make

# 2. Verify K_{6,35}^+ algebra, tower norms, Galois action, & mod-r^2 Schirokauer maps
make algebra

# 3. Run the C++17 unit & integration test suite (Int320, Z[zeta_12], MITM, UP-SGE, TG-CSR BW, Pairing)
make test
```

### Reproduce the Experiments

```bash
# Full 100% real-sieved end-to-end DLP attack (~91 min on 28-core M3 Ultra; adjust --threads):
./build/bn80_stnfs --preset conj-bn32 --challenge-mode unknown --threads 16 --out-dir data/real_e2e_conj_bn32

# Fast 3-regime UP-SGE vs Unrestricted F_r SGE filtering ablation at full BN80 scale (~1.8 s):
./build/bn80_stnfs --preset target-bn80 --benchmark-filtering

# Algebra & pairing sanity check on any preset (conj-bn32, smoke-bn35, fast-bn48, laptop-bn64, target-bn80):
./build/bn80_stnfs --preset target-bn80 --check-algebra-only
```

---

## Repository Layout

- `include/`, `src/`: Zero-dependency C++17 implementation (`Int320`, `Z[zeta_12]`, $K_{6,35}^+$ coupled CM tower, MITM special-$q$ siever, 2-core + 3-regime `UP-SGE`/`CUP-SGE`/$\mathbb{F}_r$-SGE, Dual-Eisenstein `TG-CSR` Block Wiedemann, $\mathbb{F}_{p^{12}}$ pairing & Phase-B descent).
- `tests/`: Automated C++17 unit & integration test suite (`make test`).
- `scripts/`: Independent Python 3 algebraic verifier (`verify_algebra.py`) and shard merger (`merge_shards.py`).
- `REAL_E2E_RUN_REPORT.md`: Complete telemetry and raw logs from the 91.1-minute M3 Ultra real-sieved run.
