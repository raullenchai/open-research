# BN-STNFS PoUW Pool: Real-Sieved Special48 STNFS on BN-80, BN-96 and BN-128

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · **Downstream Filtering & LA:** [`../bn80-filtering-poc/`](../bn80-filtering-poc/) · [← Open Research Index](../README.md)

A zero-trust, multi-contributor **proof-of-useful-work (PoUW) relation pool** for the sieving stage of the
**Special Tower Number Field Sieve (STNFS)** against pairing-friendly Barreto–Naehrig (BN) curves with embedding degree $k = 12$.
Contributors donate GPU time; the coordinator hands out disjoint special-$q$ ranges, **re-verifies every submitted relation with exact
arbitrary-precision arithmetic**, de-duplicates modulo the $C_{12}$ Galois action and the unit group, and exports a relation file that
feeds the downstream filtering, linear-algebra and descent pipeline in [`../bn80-filtering-poc/`](../bn80-filtering-poc/).

| Season | Curve | Parameter $u$ | Base field | $\mathbb{F}_{p^{12}}^\*$ | Status |
| :---: | :--- | :--- | :---: | :---: | :--- |
| 0 | BN-80  | `360387`      | $K_{6,35}^+$ | 948 bit   | RTX 4090 verified (compile, `--sieve-check`, pool E2E); isotropic geometry tuning open |
| 1 | BN-96  | `0x57e4b3`    | $K_{6,13}^+$ | 1,140 bit | RTX 4090 `--sieve-check` verified (`max_err=0`); pool ready |
| 2 | BN-128 | `0x57e22f91`  | $K_{6,13}^+$ | 1,524 bit | open pool, 0 solves to date |

> **Scope.** This repository is public research code. It contains the verifier, coordinator and CUDA worker needed to *collect* and verify relations.
> It makes **no claim** that any of the three targets has been broken yet. The per-season cost figures in §3 are planning estimates; actual live RTX 4090 measurements and open engineering findings are documented in [Real-Silicon GPU Verification](#6-real-silicon-gpu-verification-nvidia-rtx-4090).

---

## 1. Motivation: from synthetic filtering benchmarks to 100 % real-sieved special48

The companion [`bn80-filtering-poc`](../bn80-filtering-poc/) validated the $C_{12}$-folded $\mathbb{Z}[\zeta_{12}]$ `UP-SGE` + `TG-CSR`
Block-Wiedemann + Phase-B descent backend on a **100 % real-sieved** end-to-end run, but only on the small `conj-bn32` preset
(385-bit $\mathbb{F}_{p^{12}}^\times$, `--poly conj24`). For the `target-bn80 --poly special48` preset, that PoC could only offer a
**synthetic** `--benchmark-filtering` generator.

We gratefully acknowledge the feedback of **Renaud Dubois** on that PoC: its synthetic generator sized the large-prime pool as
`n_lp = 3 * n_fb` independently of the preset's real $(B, L]$ bounds, producing a ~5.5× narrower 2-core than the real run
(~5,190 vs. 28,564 columns on `conj-bn32`). We fixed that generator (PNT-sized LP pools), but the lesson stands:

> *Synthetic matrices cannot predict real core width, density or percolation behaviour.* Only genuinely sieved relations can.

This pool is the next step: **replace every synthetic input with real relations** produced by an end-to-end special48 GPU sieve on

* **BN-80**  — 948-bit $\mathbb{F}_{p^{12}}^\*$ (the exact parameter set of `bn80-filtering-poc --preset target-bn80 --poly special48`),
* **BN-96**  — 1,140-bit $\mathbb{F}_{p^{12}}^\*$,
* **BN-128** — 1,524-bit $\mathbb{F}_{p^{12}}^\*$.

The degree-48 special BN polynomial imposes a large unconditional norm floor, which is why `bn80-filtering-poc` explicitly refuses to run
CPU Stage 1 on `special48`. A GPU fleet with a 12-dimensional lattice sieve, and a pool to aggregate it, is the realistic path.

## 2. Why STNFS and a *reusable* virtual-log table? (and why not Pollard $\rho$ on small curves)

| | Pollard $\rho$ on $G_1$ | STNFS in $\mathbb{F}_{p^{12}}^\*$ |
| :--- | :--- | :--- |
| Cost model | $\approx \sqrt{\pi r / 2}$ group operations, **per target key** | one-time sieve + linear algebra, then **per-key descent** |
| Reuse | none: every new key restarts from scratch | **virtual logarithm table is reusable by every future target on the same curve** |
| Per-key marginal cost after setup | full $\rho$ run | descent only: minutes |
| Preferred regime | **single key below the ~140–150-bit crossover** | many keys, or any curve above the crossover |

* For **one** key on a curve of 80–128 bits, Pollard $\rho$ is far cheaper than STNFS; **we do not claim STNFS wins there**.
  The crossover for a single target is around **~140–150 bits**, consistent with the note in `bn80-filtering-poc`.
* What STNFS buys on these curves is a **precomputed table of virtual logarithms** of the factor-base ideals. Once built it is
  *curve-wide, not key-wide*: any number of future $\mathbb{F}_{p^{12}}^\*$ discrete logs on the same curve reduce to a short
  descent (minutes per key), while $\rho$ pays its full price again for every key.
* The purpose of BN-80 / BN-96 / BN-128 is therefore (i) to measure the *real* sieve, filtering and linear-algebra costs of special48
  at three scales, and (ii) to produce permanent reusable tables, with BN-96 and BN-128 crossing the **>1,000-bit $\mathbb{F}_{p^{12}}^\*$** mark.

## 3. Season roadmap

| Season | Curve | $u$ | Base field | $\mathbb{F}_{p^{12}}^\*$ | Target | Realistic GPU cost (planning estimate) | Downstream |
| :---: | :--- | :--- | :---: | :---: | :--- | :---: | :--- |
| **0** | **BN-80** | `u = 360387` | `K6_35` | **948-bit** | local / community benchmark, 789 k unique relations (curve default) | **~$250–$500** | exports **directly** into [`../bn80-filtering-poc/`](../bn80-filtering-poc/): UP-SGE + TG-CSR Block Wiedemann + Phase-B Descent |
| **1** | **BN-96** | `u = 0x57e4b3` | `K6_13` | **1,140-bit** | [ecdlp.live/curve/bn-96](https://ecdlp.live/curve/bn-96) | **~$3.6K** | the **>1,000-bit $\mathbb{F}_{p^{12}}^\*$ STNFS milestone** |
| **2** | **BN-128** | `u = 0x57e22f91` | `K6_13` | **1,524-bit** | [ecdlp.live/curve/bn-128](https://ecdlp.live/curve/bn-128) (**0 solves to date**) | **~$25K–$30K** | same pipeline, largest instance |

All three use `poly_mode = special48`. Curve-specific sieve parameters (bounds $B_g, B_f, L_g, L_f$, large primes, skew, special-$q$ range,
lease width, target relation count) live in [`curves/`](curves/):

```
curves/bn80_k635.json    curves/bn96_k613.json    curves/bn128_k613.json
```

BN parameters follow the standard family

$$p(u) = 36u^4 + 36u^3 + 24u^2 + 6u + 1,\qquad r(u) = 36u^4 + 36u^3 + 18u^2 + 6u + 1 .$$

**Base fields.** $K_{6,35}^+ = \mathbb{Q}(\varphi,\eta)$ with $\varphi^2 = \varphi + 1$, $\eta^3 = -\eta^2 + 2\eta + 1$, and
$K_{6,13}^+ = \mathbb{Q}(\zeta_{13} + \zeta_{13}^{-1})$. In each season the field is totally real of degree 6 and **inert modulo $p$**, so
$\mathcal{O}_K/(p) \cong \mathbb{F}_{p^6}$.

**Common-root tower homomorphism.** Writing a relation as $a_0 + a_1 X$ with $A = a_0^2$, $B = \tau_0 a_1^2 \in \mathcal{O}_K$,

$$N_g = N_K(A - uB),\qquad N_f = N_K\!\big(36A^4 + 36A^3B + 24A^2B^2 + 6AB^3 + B^4\big).$$

The two sides share the root $A/B \equiv u \pmod p$, because $f_K(uB, B) = B^4\big((6u^2+3u+1)^2 + 3u^2\big) = p \cdot B^4$.
`run_quick_verify.py` checks this identity exactly in $\mathcal{O}_K/(p)$ for all three curves.

## 4. Architecture

```
 contributors (GPUs)                       coordinator                              consumers
┌──────────────────────┐   lease     ┌─────────────────────────┐
│ worker/sieve_client  │───────────▶ │ pool/pool_server.py     │   JSONL    ┌───────────────────────────┐
│  + bn_12d_sieve.cu   │◀─────────── │  SQLite, lease + TTL    │──────────▶ │ ../bn80-filtering-poc/     │
│  12D [-8,8)^4 sieve  │  q-range    │  verifier/verify_share  │            │  Stage 2-4                 │
└──────────┬───────────┘             │   (zero-trust check)    │            └───────────────────────────┘
           │ submit relations        │  pool/dashboard.html    │   credit   ┌───────────────────────────┐
           └───────────────────────▶ └─────────────────────────┘──────────▶ │ ecdlp.live attribution     │
                                                                            └───────────────────────────┘
```

### 4.1 Zero-trust relation verifier — [`verifier/verify_share.py`](verifier/verify_share.py)

A miner is never trusted. For every submitted pair $(a_0, a_1) \in \mathcal{O}_K^2$ (12 integer coordinates) the verifier, in pure Python
with **no floating point**:

1. rejects wrong dimension, **zero sides**, and **non-primitive $\mathbb{Z}$-multiples** (content $> 1$);
2. rejects pairs sharing a **prime ideal of $\mathcal{O}_K$** (exact rank test of $[M_{a_0} \mid M_{a_1}]$ modulo every prime dividing $\gcd(N(a_0), N(a_1))$);
3. computes the exact integers $N_g, N_f$ (closed-form norm on $K_{6,35}^+$; Bareiss determinant on $K_{6,13}^+$);
4. checks $(B, L, \text{max\_lp})$-smoothness of both norms by deterministic trial division, Pollard–Brent $\rho$ and Miller–Rabin. Miner-supplied prime hints are re-tested and can only speed the check up, never forge it;
5. computes a **canonical twisted $C_{12}$ + projective-unit key**: the ratio $r = a_0 a_1^{-1}$ in $\mathcal{O}_K/(q)$ for a fixed 61-bit inert prime $q$, minimised over the exact twisted Galois action $\pm c_\sigma^{-1}\sigma(r)$ ($\phi^{-1}\sigma_2$ on $K_{6,35}^+$; $c_6^{-1}\sigma$ on $K_{6,13}^+$) and rejecting subfield-degenerate orbits of size $< 12$. True Galois conjugates, sign flips and unit-scaled copies of an already credited relation collapse to the same key and cannot be farmed.

### 4.2 Lease-based coordinator — [`pool/pool_server.py`](pool/pool_server.py), [`pool/dashboard.html`](pool/dashboard.html)

Zero-dependency Python 3 (`http.server` + `sqlite3`, WAL mode).

* **Leases:** `POST /api/lease` returns a disjoint half-open special-$q$ index range `[q_start, q_end)` with a TTL (default 1,800 s).
* **Liveness:** `POST /api/heartbeat` renews a lease. Expired leases are reclaimed automatically and **re-issued first**, so no special-$q$ hole accumulates.
* **Submission:** `POST /api/submit` verifies each relation (outside the DB write lock), then stores it under `UNIQUE(curve_id, canonical_key)`. The response reports `accepted`, `duplicates` and `rejected`.
* **Observability:** `GET /api/status`, `GET /api/leaderboard`, and the live dashboard at `/`.
* **Export:** `GET /api/export-jsonl` streams `{"a0":[6 ints],"a1":[6 ints],"q":N}` lines, in the `--rels-in` format of `bn80-filtering-poc`.

### 4.3 Unified GPU worker — `worker/bn_12d_sieve.cu` + `worker/sieve_client.py`

A single CUDA kernel for all seasons: a **12-dimensional $[-8, 8)^4$-per-block** lattice sieve in a **< 6 GB VRAM** footprint, so it runs on consumer
cards (RTX 30/40-class, e.g. `sm_89`) as well as data-center GPUs. `sieve_client.py` leases a range, runs the kernel, and submits the relations in batches with heartbeats.

### 4.4 ecdlp.live multi-contributor attribution

`GET /api/ecdlp-credit` emits the exact fields that ecdlp.live accepts for a pooled result, with every length constraint enforced and reported:

| Field | Constraint | Content |
| :--- | :--- | :--- |
| `handle` | **≤ 15** chars, `[A-Za-z0-9_]` | the pool's handle (default `OpenSTNFS_Pool`) |
| `client_meta` | **≤ 120** chars, printable ASCII | `Pool: handleA, handleB, … (+N more)`, as many top contributors as fit |
| `binding` | **≤ 256** chars | `SHA-256` (64 hex) of the canonical JSON manifest |

The `binding` commits to a manifest (`schema`, `curve_id`, per-contributor `accepted_rels` and `share_pct`, totals) serialised with
`json.dumps(sort_keys=True, separators=(",", ":"))`. Because the manifest is public via the same endpoint, **anyone can recompute the SHA-256
and check it**, and each contributor can independently audit their own share. `run_quick_verify.py` performs exactly this recomputation. Per-contributor independent round proofs are the exported relations themselves: each one can be re-verified offline with `verifier/verify_share.py`,
so a contributor's credit never depends on trusting the pool operator's word alone.

## 5. Quickstart

Requirements: Python ≥ 3.8 for the verifier / coordinator / suite (standard library only). A CUDA toolkit and an NVIDIA GPU are needed for the worker only.

```bash
# 0. Offline, zero-GPU, zero-dependency end-to-end self-test (a few seconds)
python3 run_quick_verify.py

# 1. Run the coordinator (Season 0 default; pick another season with --curve)
python3 pool/pool_server.py --curve curves/bn80_k635.json  --port 18780 --pool-handle OpenSTNFS_Pool
#    python3 pool/pool_server.py --curve curves/bn96_k613.json  --port 18781
#    python3 pool/pool_server.py --curve curves/bn128_k613.json --port 18782
#    dashboard:  http://HOST:18780/

# 2. Compile the CUDA worker (set ARCH to your GPU: sm_80 A100, sm_86 RTX 30xx, sm_89 RTX 40xx, sm_121 GB10 ...)
make -C worker cuda ARCH=sm_89

# 3. Join the pool
python3 worker/sieve_client.py --pool http://HOST:18780 --handle YOUR_HANDLE --device 0

# 4. Export relations and feed ../bn80-filtering-poc/ (Season 0)
curl -s http://HOST:18780/api/export-jsonl -o bn80_relations.jsonl
python3 verifier/verify_share.py --curve curves/bn80_k635.json --jsonl bn80_relations.jsonl   # independent re-verification
cd ../bn80-filtering-poc && make
./build/bn80_stnfs --preset target-bn80 --poly special48 --rels-in ../bn80-pouw-pool/bn80_relations.jsonl --out-dir data/pool_bn80
#   Stage 2: 2-core + UP-SGE   Stage 3: TG-CSR Block Wiedemann   Stage 4: Phase-B Descent
```

`YOUR_HANDLE` must match `[A-Za-z0-9_]{1,15}`. Check `./build/bn80_stnfs --help` in `bn80-filtering-poc` for the exact flags of your checkout.

### What `run_quick_verify.py` checks

| § | Check |
| :--- | :--- |
| (a) | For **bn80 / bn96 / bn128**: JSON `p_dec`, `r_dec` equal exact $P_{BN}(u)$, $R_{BN}(u)$; $p, r$ prime; trace $6u^2 + 1$; $\mathrm{ord}_r(p) = 12$; bit sizes (80 / 96 / 128, and 948 / 1,140 / 1,524); inertness of $K_{6,35}^+$ / $K_{6,13}^+$ mod $p$ (Rabin irreducibility over $\mathbb{F}_p$); the verifier's ring realises the defining relations |
| (b) | Exact norms: $N(x) = \prod_\sigma \sigma(x)$, multiplicativity, $\sigma$ are ring automorphisms; the **homomorphism** $A \equiv uB \pmod p \Rightarrow f_K(A,B) \equiv 0$ in $\mathcal{O}_K/(p)$ (plus a negative control) |
| (c) | **All 12** Galois × sign conjugates and unit-scaled $(e a_0, e a_1)$ of random relations yield the *identical* `canonical_key`, for $K_{6,35}^+$ and $K_{6,13}^+$ |
| (d) | `verify_share.py` rejects non-primitive multiples, zero sides, non-coprime $\mathcal{O}_K$ ideals, non-smooth norms (real bounds); accepts genuine relations under a relaxed-bound test configuration |
| (e) | Live `PoolState` + HTTP server on `127.0.0.1:<ephemeral>`: disjoint leases; 1-s-TTL expiry and reclaim; heartbeat; submit → accepted / $C_{12}$-duplicate / rejected; leaderboard, status, JSONL round-trip; ecdlp.live constraints and SHA-256 binding |
| (f) | Per-section PASS/FAIL summary, exit code `0` only if everything passed |

> **Why a "relaxed-bound test configuration"?** At special48 sizes, $N_g$ and $N_f$ are hundreds of bits, so a randomly chosen small vector is essentially never $(B, L)$-smooth
> under the real bounds. Genuine smooth relations only appear after a GPU sieve. To test the *acceptance* path offline, the suite temporarily raises the verifier's
> bounds so that every nonzero, coprime, primitive vector is smooth; every other check (primitivity, coprimality, exact norms, canonical key) is unchanged. The
> *rejection* path is tested with the **real** bounds.

## 6. Real-Silicon GPU Verification (NVIDIA RTX 4090)

We validated the full software stack end-to-end on a live consumer **NVIDIA GeForce RTX 4090** (`24 GiB`, CUDA 12.8, driver `580.178.04`). Raw execution output is archived in [`records/vast_4090_bn80_demo.log`](records/vast_4090_bn80_demo.log).

| Item | Measured Result (RTX 4090, `sm_89`) |
| :--- | :--- |
| Compiler & warnings | `nvcc 12.8 -std=c++17 -O3 -arch=sm_89` — **0 errors, 0 warnings** |
| Offline verification (`run_quick_verify.py`) | **247/247 PASS** on Linux (4.9 s; 248/248 on macOS host) |
| Host C++17 unit tests (`make -C worker host-test`) | **100% PASS** (0 warnings; 72/72 norms bit-exact vs `verify_share.py`; 798 Babai slices 0 missed / 0 false) |
| Active GPU VRAM (`K_BATCH=8, N_SLICES=256`) | **4.91 GiB / 23.52 GiB** (fits comfortably on 8 GB–24 GB consumer GPUs) |
| Live GPU `--sieve-check` (`BN-80`, $K_{6,35}^+$) | **`max_err_g = 0, max_err_f = 0`** (80 unmasked cells/side vs exact CPU divisibility) — **PASS** |
| Live GPU `--sieve-check` (`BN-96`, $K_{6,13}^+$) | **`max_err_g = 0, max_err_f = 0`** (80 unmasked cells/side vs exact CPU divisibility) — **PASS** |
| Raw GPU sieve throughput (`[-8,8)^4` 64 KB slice) | **`0.522 Gcand/s`** (`17.18B` 12D candidates in `32.91 s` GPU time; `0.296 Gcand/s` incl. CPU cofactoring) |
| Live Pool E2E (`pool_server.py` + `sieve_client.py --once`) | **PASS** — leased `[0, 64)`, sieved `8.59B` cells, reported live telemetry, completed lease |

### Honest Empirical Finding & Open Engineering Next Step (Isotropic 12D Geometry)

In the 58-second `17.18B`-candidate smoke run on `BN-80 special48`, the v1 `[-8, 8)^4` inner-slab geometry produced `132,885` GPU survivors and `3,188` cofactored candidates, but **`0` smooth relations**. Diagnosing the exact norm distribution reveals why:

- Because `special48` has degree **48** on the $f$-side, stretching 4 lattice coordinates to `[-8, 8)` inflates $N_f$ to **`~214–247` bits** (vs. `~130–155` bits after dividing by $q$ inside an isotropic 12D ball $\|c\|_2^2 \le 6\text{–}12$, where every $|c_i| \le 2$).
- That `~60–90`-bit norm-inflation penalty on $N_f$ reduces joint smoothness probability by orders of magnitude, while a flat per-box threshold tuned to the slab rejects the smaller-norm inner cells near the origin.

**Next optimization (open for community collaboration):** pack the 64 KB shared-memory slice into an **isotropic 12D / 8D hypercube** (e.g., `[-2, 2)^8` = $4^8 = 65{,}536$ B, or radius-tiered `[-2, 2)^6` sub-blocks with radius-dependent thresholds `tf(r^2)`) so 100% of GPU throughput concentrates in the low-norm ball where smooth `special48` relations actually live.

## 7. Repository layout

```
bn80-pouw-pool/
├── run_quick_verify.py        offline verification suite (248 checks, stdlib only)
├── curves/                    bn80_k635.json  bn96_k613.json  bn128_k613.json
├── verifier/verify_share.py   zero-trust relation verifier + twisted C12/unit canonical key
├── pool/pool_server.py        lease-based SQLite coordinator + ecdlp.live attribution
├── pool/dashboard.html        live pool dashboard UI
├── worker/bn_12d_sieve.cu     unified multi-curve 12D CUDA siever (K6_35 + K6_13, < 5 GiB VRAM)
├── worker/sieve_client.py     1-command community GPU client
├── worker/Makefile            host-test (C++17) & cuda (nvcc) build targets
└── records/                   vast_4090_bn80_demo.log (raw RTX 4090 verification log)
```

## 8. Limitations and honest caveats

* No season has been completed. Costs are planning estimates, and measured numbers will replace them (§6).
* A single BN-80 key is cheaper by Pollard $\rho$; this pool exists to measure real STNFS behaviour and to build reusable tables (§2).
* The suite proves the *verification and bookkeeping* are exact. It does **not** prove that the relation targets will be reached, since that depends on real sieve yield.
* Pool operators are trusted only for availability and for publishing an honest manifest; relation validity never depends on a miner or on the operator, because every relation is re-checkable offline with `verifier/verify_share.py`.
