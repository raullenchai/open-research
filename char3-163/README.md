# Breaking `char3-163` on a Single Mac Mini via $q_0 = 27$ QPT Descent

**Authors:** Raullen Chai · [← Open Research Index](../README.md)

Complete, self-contained C++20/Python quasi-polynomial discrete logarithm solver and precomputed 44,336-orbit virtual logarithm table for the **`char3-163`** supersingular elliptic curve ($y^2 = x^3 - x - 1$ over $\mathbb{F}_{3^{163}}$, prime order $n = 3^{163} + 3^{82} + 1$ of **259 bits**, embedding degree $k = 6$, target field $\mathbb{F}_{3^{978}}^\times$).

Running 100% locally on a single 10-core Apple Silicon Mac Mini (**$0 cloud/GPU cost**), this codebase achieved **Global First Blood** on [`ecdlp.live`](https://ecdlp.live/curve/char3-163) for `char3-163` (labeled 65-bit effective security, 0 prior solves worldwide):
- **Handle**: `Raullen`
- **Round**: `34973812` (`utcDate = 2026-12-20`)
- **Server Verification**: `HTTP 202` accepted and signature verified (`verifiedBy = "bigint-char3"`, `receipt.id = 4`, `computeMs = 545360`; no private key is disclosed in this public repository — see [`records/first_blood_r34973812.json`](records/first_blood_r34973812.json)).

---

## Quick Offline Verification (< 5 seconds, Zero Dependencies, Python 3 stdlib only)

```bash
python3 run_quick_verify.py
```

`run_quick_verify.py` independently verifies:
1. Exact `char3-163` curve & $\mathbb{F}_{3^{163}}$ / pentanomial $I(x)$ algebraic identities ($n = 3^{163} + 3^{82} + 1$, $[n]G = \mathcal{O}$, $[n]Q_{\mathrm{pub}} = \mathcal{O}$, $I(x) = x^{163} + 2x^{136} + 2x^{109} + 2x^{27} + 1$ irreducible and isomorphic to $\mathbb{F}_3[t]/(t^{163}+2t^{59}+1)$).
2. Byte-exact SHA-256 integrity of the precomputed **44,336-orbit** 259-bit virtual logarithm table (`table/vlogs_char3_163_q27.bin`) and cached base-point logarithm (`table/vlog_gT_q27.bin`).
3. **25/25 zero-oracle degree-7 relation checks** over $\mathbb{F}_{3^{12}}[x]/(I(x))$: builds $\mathbb{F}_{3^{12}}$ arithmetic and Galois orbits directly from the table header, factors 25 independent smooth RHS polynomials from scratch via Berlekamp trace, and checks $\sum_{\text{LHS}} \log(x+r) - 27 \sum_{\text{RHS}} \log(x+s) \equiv 0 \pmod n$.
4. Full offline **ECDSA-SHA256 (66-byte canonical low-$s$)** verification of the `ecdlp.live` Global First Blood signature for `Raullen` on `round = 34973812` against `Q_pub`, together with the server receipt metadata.

---

## Mathematical & Algorithmic Overview

### 1. Escaping the $k = 3$ Bluher Obstruction via Champion Q27 ($q_0 = 27, k = 4$)
- The Duursma–Lee pairing lifts `char3-163` into $\mu_n \subset \mathbb{F}_{3^{6 \cdot 163}}^\times \subset \mathbb{F}_{(3^{12})^{163}}^\times$.
- Writing $\mathbb{F}_{3^{12}} = \mathbb{F}_{q_0^k}$ with the naive choice $q_0 = 81, k = 3$ hits **Bluher's theorem** (`|B_3| = 1`): 50% of irreducible quadratics over $\mathbb{F}_{3^{12}}$ have zero degree-1 bilinear elimination solutions.
- Switching to **$q_0 = 27, k = 4$** raises the Bluher parameter count to $|B_4| = (27^3 - 27)/(27^2 - 1) = \mathbf{27}$, giving **100% quadratic solvability** with a sparse irreducible degree-163 pentanomial:
  $$h_1(Y) = Y^6 + 2Y^5 + 2Y^4 = Y^4(Y^2+2Y+2), \qquad h_0(Y) = Y + 2,$$
  $$I(x) = h_1(x^{27})x - h_0(x^{27}) = x^{163} + 2x^{136} + 2x^{109} + 2x^{27} + 1.$$
- 12-fold Galois folding under $\tau: a \mapsto a^{3^{163}} = a^{3^7}$ ($\omega_6 = 3^{163} \bmod n$, $\omega_6^2 - \omega_6 + 1 \equiv 0 \pmod n$) collapses the linear factor base from $3^{12} = 531{,}441$ elements down to **44,336** orbit unknowns over $\mathbb{F}_n$.

### 2. Measured End-to-End Performance (Single Apple Silicon Mac Mini, 8 P-Cores)
| Stage | Source | Wall-Clock Time | Key Result |
| :--- | :--- | :--- | :--- |
| **Phase 0 — Isomorphism & Pairing Lift** | `src/find_iso_q27.cpp`, `src/map_targets_q27.py` | **~1.5 min** | Exact root $\alpha(x) \in \mathbb{F}_3[x]/(I(x))$ & verified Duursma–Lee targets $g_T, z_T \in \mu_n$ |
| **Phase 1 — One-Time Precomputation** | `src/solve_relations_q27.cpp` | **16m 03s** | 46,836 Galois-deduplicated degree-7 relations $\to$ 44,336-dim L2-resident `TG-CSR` Wiedemann + parallel BM (`deg(P) = 44336`, `r_zero = 1`); **1,500/1,500 (100.00%)** held-out verification |
| **Phase 2A — Base-Point Descent (`g_T`, One-Time)** | `src/descent_q27.cpp` | **6m 36s** | Cached permanently in `table/vlog_gT_q27.bin` (`45` $x^{27}$ + `299` $d=3$ + `19,701` $d=2$; denominator `B` = 100% Galois cache hit) |
| **Phase 2B — Live Target Descent (`z_T`, Per Key)** | `src/descent_q27.cpp` | **9m 05s** | Bellman Best-of-$K$ $x^{27}$ special-$Q$ over $\mathbb{F}_{729}[x]$ (zero cubing) + 5-DOF $\deg B=2$ cubic descent + 2-level BFS quadratic walk (`108` $x^{27}$ + `727` $d=3$ + `47,747` $d=2$) |
| **Phase 3 — Curve Check & Low-$s$ Signing** | `src/verify_and_sign.py` | **< 1s** | Exact `[d]G == Q_pub` & offline-verified 66-byte ECDSA-SHA256 proof |

---

## Using the Precomputed Table on Any New Round (~9 min per key)

Because `table/vlogs_char3_163_q27.bin` (1.7 MB) and `table/vlog_gT_q27.bin` (40 B) are reusable across all rounds of `char3-163`, solving any new public key skips the 16-minute precomputation and 6.5-minute base-point descent:

```bash
curl -sS https://ecdlp.live/api/curve/char3-163 -o char3_163_live.json
python3 src/map_targets_q27.py
clang++ -O3 -std=c++20 -mcpu=native -pthread src/descent_q27.cpp -o descent_q27
./descent_q27 8 15.0
python3 src/verify_and_sign.py <YOUR_HANDLE>
```

### Binary Format (`table/vlogs_char3_163_q27.bin`)
- **Header** (`185 bytes`):
  - `uint32 magic = 0xC3163027`, `uint32 count = 44336` (little-endian `<II`)
  - `uint8 PRIM[13]` (degree-12 primitive polynomial over $\mathbb{F}_3$ defining $\mathbb{F}_{3^{12}}$)
  - `uint8 I_POLY[164]` (degree-163 pentanomial $x^{163} + 2x^{136} + 2x^{109} + 2x^{27} + 1$)
- **Payload** (`44,336 × 40 bytes`):
  - Each entry is a 259-bit standard-form integer modulo $n = 3^{163} + 3^{82} + 1$ stored as 5 little-endian `uint64` limbs (`<5Q`), normalized so `vlog[0] = 1`.

---

## Directory Layout

- [`run_quick_verify.py`](run_quick_verify.py) — Zero-dependency offline verifier (algebra + SHA-256 + 25/25 zero-oracle degree-7 relations + ECDSA receipt verification).
- [`table/`](table/) — Precomputed 44,336-orbit virtual log table (`vlogs_char3_163_q27.bin`), cached `vlog_gT_q27.bin`, `iso_data_q27.json`, and `SHA256SUMS`.
- [`records/first_blood_r34973812.json`](records/first_blood_r34973812.json) — Public `ecdlp.live` Global First Blood verification record and server receipt.
- [`src/`](src/) — Complete C++20/Python implementation (`f3_12_q27.hpp`, `mod_n.hpp`, `find_iso_q27.cpp`, `map_targets_q27.py`, `solve_relations_q27.cpp`, `descent_q27.cpp`, `verify_curve_and_pairing.py`, `verify_and_sign.py`).

## License

Released under the [Apache License 2.0](../LICENSE).
