# Breaking MNT4-126 on Commodity GPUs via $C_4$-Folded STNFS

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · [← Open Research Index](../README.md)

Complete, reproducible GPU implementation and precomputed discrete logarithm table for the **MNT4-126** pairing-friendly elliptic curve ($p$ = 126-bit prime, $r$ = 126-bit prime subgroup order, embedding degree $k = 4$, target field $\mathbb{F}_{p^4}^\times$ of **503 bits**).

Using this codebase on rented NVIDIA B200 GPUs (Modal), we achieved **Global First Blood** and the **All-Time Record** on [`ecdlp.live`](https://ecdlp.live/api/curve/mnt4-126) for `mnt4-126`:
- **Handle**: `Raullen`
- **Submission ID**: `2787` (`round = 34657012`, `utcDate = 2026-12-09`)
- **Result**: `isFirstBlood = true`, `isAllTimeRecord = true`, `dailyRank = 1`
- **Verification**: `verifiedBy = "bigint-weierstrass"` (no private key is disclosed in this repository; see [`records/first_blood_r34657012.json`](records/first_blood_r34657012.json)).

---

## Quick Offline Verification (< 5 seconds, Zero GPU, Python 3 stdlib only)

```bash
python3 run_quick_verify.py
```

`run_quick_verify.py` independently verifies:
1. All MNT4-126 curve and STNFS tower algebraic identities ($P = X^2+X+1$, $R \mid X^2+1$, $[R]G = \mathcal{O}$).
2. Byte-exact SHA-256 reconstruction of the precomputed **2,631,061-ideal** discrete logarithm table (`table/mnt4_126_fb_logs.bin.gz.part*`).
3. **25/25 zero-oracle discrete logarithm checks** directly in $\mathbb{G}_T \le \mathbb{F}_{p^4}^\times$ on independent smooth elements using only the published log table.
4. Full offline **ECDSA-SHA256 (IEEE P1363 low-$s$)** verification of the `ecdlp.live` Global First Blood signature for `Raullen` on `round = 34657012`.

---

## Mathematical & Algorithmic Overview

### 1. Curve & STNFS Polynomial Selection
- **MNT4-126 parameters**:
  - $X = -8261653936315654576$
  - $p = X^2 + X + 1 = \texttt{0x33596ba8606bb014d1f9f66e65d97751}$ (126 bits)
  - $r = \texttt{0x33596ba8606bb01544a140ea0926d901}$ (126 bits, $r \mid X^2 + 1$)
- **Tower setup**:
  - Base quadratic field $K_2 = \mathbb{Q}(w)$ with $w^2 - w - 7 = 0$ ($\Delta = 29$), fundamental unit $\varepsilon = 2 + w$, and $\tau = 17 - 5w$.
  - $g$-side: $g(x) = x^2 - X\tau$ (degree 2 over $K_2$, degree 4 over $\mathbb{Q}$, totally complex).
  - $f$-side: $f(x) = x^4 + \tau x^2 + \tau^2$ (degree 4 over $K_2$, degree 8 over $\mathbb{Q}$).
  - $C_4$ Frobenius folding ($S_P = -1$, $\omega_4 = p \bmod r$, $\omega_4^2 \equiv -1 \pmod r$) reduces factor-base column count by **$4\times$** and yields **2 Schirokauer maps** (`sm2`, `sm6`) on the $f$-side (with 0 SM terms required on the totally-complex $g$-side modulo $K_2$-units killed by $\chi_{\omega_4}$).

### 2. Pipeline & Measured Performance (NVIDIA B200)
| Stage | Description | Result / Measured Time |
| :--- | :--- | :--- |
| **Phase A — 4D Lattice Sieving** | CUDA 4D special-$q$ sieving (`B_FB = 2^23`, 281,903 folded FB orbits) across `g`-sq, `g`-FB boost, `f`-sq turbo, and 64M outer-shell waves | `6,949,300` raw hits $\to$ **`2,903,882` unique $C_4$-projective relations** |
| **Stage 4A — GPU FB Replay & Hensel Lift** | Exact GPU Barrett FB replay + 128-bit Hensel multi-hit valuation + $K_2$-content stripping | **`2,903,879 / 2,903,882` (99.9999%)** exact verified rows in **28.7s**; 2-core excess **`+50,983`** at $f_{\text{cut}} \le 2^{27}$ |
| **Stage 4B — 252-bit GPU SM** | Exact $\pmod{r^2}$ Schirokauer maps (`sm2`, `sm6`) on all 2.90M rows | **10.6s** on 1× B200 |
| **Stage 4C — Exact 126-bit Cavallar-SGE** | Exact $\mathbb{F}_r$ structured Gaussian elimination with reversible back-substitution stack (`dropped_entries=0`, `col_w<=1: 0`) | **`424,210 × 424,178`** core (`nnz = 40,283,680`, `avg_W = 95.0`) in **37.1s** |
| **Stage 4D — B200 Dual Wiedemann + FLINT HGCD** | 126-bit Montgomery CUDA Dual Scalar Wiedemann (`848,388` iters) + 2× FLINT `fmpz_mod_poly_minpoly_hgcd` | BW-1 **1801.5s** (`2123.5 us/iter`), 2× HGCD **106.0s**, BW-3 **881.0s** — **50.6 min total** on 1× B200 |
| **Stage 4E/4F — Back-Substitution & Zero-Oracle Verify** | Exact back-substitution + 25/25 real $\mathbb{G}_T \le \mathbb{F}_{p^4}^\times$ verification | **`2,631,061` solved ideals** (`281,879` FB $\le 2^{23}$), **25/25 PASS** |
| **Phase B — Online Descent (`round=34657012`)** | 4D-LLL initial split (`43.6b` / `40.3b` max primes) + per-step zero-oracle-verified GPU recursive descent | **14.8 min** on 1× B200 $\to$ exact `[d]G == Q` & HTTP 201 submission |

---

## Reconstructing & Using the Precomputed Log Table

The complete solved discrete logarithm table (`2,631,061` ideals + exact SM weights `sm_w2`, `sm_w6`) is stored in `table/` as two GitHub-friendly compressed chunks (`< 40 MB` each):

```bash
cat table/mnt4_126_fb_logs.bin.gz.part* | gunzip > mnt4_126_fb_logs.bin
shasum -a 256 mnt4_126_fb_logs.bin
# 68d0f6671cda36ba6babc04f38223b0aad44992bb434b0636517521e09e3c9e8  mnt4_126_fb_logs.bin
```

### Binary Format (`mnt4_126_fb_logs.bin`)
- **Header** (`36 bytes`, little-endian `<I4Q`):
  - `uint32 n_solved` (`2,631,061`)
  - `uint64 sm_w2_lo, sm_w2_hi` (`sm_w2 = sm_w2_lo | (sm_w2_hi << 64)`)
  - `uint64 sm_w6_lo, sm_w6_hi` (`sm_w6 = sm_w6_lo | (sm_w6_hi << 64)`)
- **Records** (`n_solved × 32 bytes`, little-endian `<4B3I2Q`):
  - `uint8 side` (`0` = $g$-side, `1` = $f$-side), 3 padding bytes
  - `uint32 ell, rep_w, rep_r` (canonical $C_4$-orbit representative ideal $(\ell, w - \text{rep}_w, x - \text{rep}_r)$)
  - `uint64 log_lo, log_hi` (126-bit discrete logarithm modulo $r$)

With this table uploaded to a Modal Volume (`mnt4-126-vol`), any new `mnt4-126` discrete logarithm target can be solved directly in minutes without repeating Phase A or Stage 4:

```bash
modal run src/mnt4_126_modal_phase_b_split.py --max-p-bits 48
modal run src/mnt4_126_modal_phase_b_descend.py --handle <YOUR_HANDLE>
```

---

## Directory Layout

- [`run_quick_verify.py`](run_quick_verify.py) — Zero-dependency offline verifier (algebra + SHA-256 + 25/25 $\mathbb{G}_T$ zero-oracle DL check + ECDSA receipt verification).
- [`table/`](table/) — Precomputed 2,631,061-ideal discrete logarithm table (`mnt4_126_fb_logs.bin.gz.part00..01`, `SHA256SUMS`).
- [`records/first_blood_r34657012.json`](records/first_blood_r34657012.json) — Public `ecdlp.live` Global First Blood verification record.
- [`src/`](src/) — Full end-to-end CUDA / C++ / Python implementation:
  - `verify_mnt4_126_algebra.py` — Tower, Frobenius, and norm algebra checks.
  - `toy_mnt4_e2e_zero_oracle.py` — Self-contained miniature MNT4 end-to-end zero-oracle test.
  - `mnt4_126_modal_sieve_v5.py`, `mnt4_126_modal_sieve_boost.py`, `mnt4_126_modal_sieve_fsq_turbo.py`, `mnt4_126_modal_sieve_wide64m.py` — Phase-A GPU 4D lattice sievers.
  - `mnt4_126_modal_sge_bw.py`, `mnt4_126_modal_stage4_complete.py`, `mnt4_126_modal_stage4_solve.py` — Stage 4 FB replay, 252-bit GPU SM, 126-bit Cavallar-SGE, B200 Dual Scalar Wiedemann + FLINT HGCD, back-substitution, and zero-oracle verification.
  - `mnt4_126_modal_phase_b_split.py`, `mnt4_126_modal_phase_b_descend.py`, `mnt4_126_ecdlp_signer.py` — Phase-B initial splitting, zero-oracle-verified recursive descent, and RFC 6979 P1363 low-$s$ signer.

## License

Released under the [Apache License 2.0](../LICENSE).
