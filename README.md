# Open Research

> *Expanding the frontier of human knowledge through open, verifiable, AI-accelerated research.*

🌐 **Live Portal:** [`https://raullenchai.github.io/open-research/`](https://raullenchai.github.io/open-research/)

This is **Raullen Chai’s** personal open-research repository, developed in collaboration with distinguished researchers and engineers around the world.

We believe that pairing **human mathematical intuition** with **AI-accelerated exploration** and **uncompromising verification** can accelerate scientific discovery in ways never before possible. Every paper, short note, and artifact in this repository is published openly with reproducible code, datasets, or offline verification scripts so that anyone—anywhere in the world—can independently audit, falsify, reproduce, and build upon our work. We share our findings in the belief that open, verifiable science makes cryptography more resilient and the world a better place.

Interested in any of these research directions or papers? Feel free to DM me on X ([**@Raullen**](https://x.com/Raullen))—always excited to exchange ideas, collaborate, and push toward stronger papers and breakthroughs together. For my previous publications, see [**Google Scholar**](https://scholar.google.com/citations?user=x9JirvIAAAAJ&hl=en).

---

## At a Glance (2026)

- **15** research papers, short notes, and artifact packages across **14** self-contained directories
- **5** published preprints on IACR ePrint / arXiv: [2026/3341](https://eprint.iacr.org/2026/3341) · [2026/3111](https://eprint.iacr.org/2026/3111) · [2026/2993](https://eprint.iacr.org/2026/2993) ([arXiv:2611.29958](https://arxiv.org/abs/2611.29958)) · [2026/861](https://eprint.iacr.org/2026/861) · [2026/858](https://eprint.iacr.org/2026/858)
- **3** additional draft papers with reproducible verification suites
- **4** live public cryptanalytic leaderboard **#1** records (`CurveSmash BN254 GT-DLP`, `CurveSmash BN254 Pairing Inversion`, `ecdlp.live char3-163`, `ecdlp.live MNT4-126`) and **#2** worldwide on `ecdlp.live MNT6-124`

---

## Research Tracks

### 1. Elliptic-Curve & Pairing Cryptanalysis

| Project | Venue / Status | Links | Key Result |
| :--- | :--- | :--- | :--- |
| **[Galactic Algorithms Are Formalized Rube Goldberg Machines](galactic-algorithms/)** | Draft Paper | [PDF](galactic-algorithms/paper/main.pdf) · [Discriminant CLI](galactic-algorithms/scripts/galactic_discriminant.py) · [19-Benchmark Chart](galactic-algorithms/figures/fig_pipeline2_18_benchmark_dual_audit.png) | Dissects 2026's AI-assisted Lean 4 galactic wave (`secp256k1` floor `>= 2^{377.90}`, GLV `>= 2^{227.97}`), mass-produces $L[1/2]$ algorithms across 8 classic problems (incl. genus-2/3 curves), and introduces the zero-dependency `<1 s` **Galactic Discriminant** (`16/16` Red, `3/3` Green). |
| **[Elliptic Curve Discrete Logarithms in $L[1/2, \sqrt{6}]$ Time — and Why Bitcoin Is Still 100% Safe](secp256k1-lhalf/)** | Open Research Short Note | [PDF](secp256k1-lhalf/paper/secp256k1_lhalf_short_note.pdf) · [Chart](secp256k1-lhalf/charts/secp256k1_lhalf_sqrt6_roadmap.png) · [Verifier](secp256k1-lhalf/run_quick_verify.py) | Pushes deterministic classical subexponential ECDLP from $c=\sqrt{12}$ to **$c=\sqrt{6}$** (`2^{107.1}` bare 256-bit term) and cuts `-6,481.6` bits off concrete cost (`~2^{7,971} → ~2^{1,490}`), while proving a hard **Seesaw Barrier** (`> 2^{570.7}` bare; `> 2^{234.7}` even with an idealized oracle) showing why Bitcoin remains 100% safe. |
| **[BN254 Below 68 Bits: CurveSmash, $k=12$ `BN-31` GPU Demo & 7nm ASIC RTL](bn254-curvesmash/)** | Paper & [CurveSmash](https://www.yukon.org/curvesmash?track=bn254-gt-dlp#curve-results) | [CurveSmash Verifier](bn254-curvesmash/run_quick_verify.py) · [BN-31 $k=12$ CUDA](bn254-curvesmash/bn31_k12_demo/) · [7nm ASIC RTL](bn254-curvesmash/asic_7nm_rtl/) | Public artifact suite for *BN254 Below 68 Bits*: scalar ARMv8.7-A `+ls64` CurveSmash submissions (`74.74`/`74.75` u, [PR #6461](https://github.com/Layr-Labs/curvesma.sh/pull/6461), [PR #6452](https://github.com/Layr-Labs/curvesma.sh/pull/6452)), live $k=12$ `BN-31` $K_{6,35}^+$ 12D CUDA sieve + `Ring-Schur` demo, and ASAP7 7nm Verilog RTL + gate-level synthesis reports (`16.78×` area / `21.76×` power win over 256-bit Montgomery). |
| **[Breaking `char3-163` on a Single Mac Mini via $q_0 = 27$ QPT Descent](char3-163/)** | [ecdlp.live](https://ecdlp.live/curve/char3-163) (**Global First Blood #1**) | [Verifier](char3-163/run_quick_verify.py) · [Log Table](char3-163/table/) · [Receipt](char3-163/records/first_blood_r34973812.json) | Complete C++20/Python $q_0=27$ QPT discrete-log solver for 259-bit supersingular $\mathbb{F}_{3^{163}}$ (`1,550`-bit $\mathbb{F}_{3^{978}}^\times$): `44,336`-orbit Galois-folded table (`16m` precomp, `1,500/1,500` verified) + `~9m` per-key descent on a single Mac Mini (`$0` cloud cost), achieving Global First Blood (`id=4`). |
| **[MNT6-124 Precomputed Virtual Log Table (24.62M Ideals, 744-bit $\mathbb{F}_{p^6}^\times$)](mnt6-124/)** | [ecdlp.live](https://ecdlp.live/curve/mnt6-124) (**#2** Worldwide) | [Verifier](mnt6-124/run_quick_verify.py) · [Table Release](https://github.com/raullenchai/open-research/releases/tag/mnt6-124-vlogs-v1) · [Receipt](mnt6-124/records/submission_r34829812.json) | Public **24,623,467-ideal** $C_6$-folded SexTNFS log table built with decentralized RTX 4090s (`29.85M` relations, `4.60M × 4.60M` CUDA Block Wiedemann, `1000/1000` verified relations); enables ~6 min per-key descent. |
| **[Breaking MNT4-126 on Commodity GPUs via $C_4$-Folded STNFS](mnt4-126/)** | [ecdlp.live](https://ecdlp.live/api/curve/mnt4-126) (**Global First Blood #1**) | [Verifier](mnt4-126/run_quick_verify.py) · [Log Table](mnt4-126/table/) · [Receipt](mnt4-126/records/first_blood_r34657012.json) | End-to-end CUDA/C++ $C_4$-folded STNFS solver for 503-bit $\mathbb{F}_{p^4}^\times$ (`2.90M` relations, `2,631,061-ideal` precomputed table, `25/25` zero-oracle $\mathbb{G}_T$ verified) achieving Global First Blood (`id=2787`). |
| **[BN-STNFS Community PoUW Pool (`BN-80` / `BN-96` / `BN-128`)](bn80-pouw-pool/)** | PoC | [Verifier](bn80-pouw-pool/run_quick_verify.py) · [CUDA Siever](bn80-pouw-pool/worker/bn_12d_sieve.cu) · [4090 Log](bn80-pouw-pool/records/vast_4090_bn80_demo.log) | Zero-trust community Proof-of-Useful-Work GPU relation pool & unified `< 5 GiB` VRAM 12D CUDA special-$q$ siever (`0.522 Gcand/s` live RTX 4090 telemetry, `max_err=0`) feeding downstream BN filtering. |
| **[$C_{12}$-Folded STNFS & $\mathbb{Z}[\zeta_{12}]$ UP-SGE Filtering PoC (`conj-bn32`)](bn80-filtering-poc/)** | PoC | [E2E Report](bn80-filtering-poc/REAL_E2E_RUN_REPORT.md) · [Algebra Verifier](bn80-filtering-poc/scripts/verify_algebra.py) | Zero-dependency C++17 verification of cyclotomic unit-pivot `UP-SGE` + `TG-CSR` Block Wiedemann + descent on `200,097` real-sieved `conj-bn32` (`385-bit` $\mathbb{F}_{p^{12}}^\times$) relations (`+0` cols vs. unrestricted SGE). |

---

### 2. Quantum & Post-Quantum Cryptanalysis

| Project | Venue / Status | Links | Key Result |
| :--- | :--- | :--- | :--- |
| **[Quantum Cryptanalysis of Lattice Isomorphism](quantum-lattice-isomorphism/)** | Draft Paper | [PDF](quantum-lattice-isomorphism/paper/main.pdf) · [Verifier](quantum-lattice-isomorphism/run_quick_verify.py) | Unified concrete quantum cryptanalysis across five lattice-isomorphism families, with 39-qubit GPU recoveries and zero practical loss on deployed PQC standards. |
| **[Packing Stern into L2: GPU-Accelerated Primal-Shortened ISD for Binary Goppa Key Recovery](tii-mceliece-gpu/)** | [IACR ePrint 2026/2993](https://eprint.iacr.org/2026/2993) · [arXiv:2611.29958](https://arxiv.org/abs/2611.29958) | [PDF](tii-mceliece-gpu/paper/main.pdf) · [Explainer](https://raullenchai.github.io/tii-mceliece-gpu/explainer.html) · [Mirror](https://github.com/raullenchai/tii-mceliece-gpu) | L2-cached GPU Stern-style ISD solving all 5/5 TII McEliece Track-2 key-recovery challenges with 174K verified codewords. |
| **[Breaking the Fukuoka MQ Challenge Type III Record on Commodity GPUs](mq-type3-gpu/)** | [IACR ePrint 2026/3111](https://eprint.iacr.org/2026/3111) · [Fukuoka MQ](https://www.mqchallenge.org/) | [PDF](mq-type3-gpu/paper/paper.pdf) · [Verifier](mq-type3-gpu/scripts/verify_solution.py) | Matrix-free GPU XL solver with INT8 Tensor Core Block Wiedemann recovering an independently verified 78/78 root for `challenge-3-39-0`. |

---

### 3. Symmetric Cryptanalysis & Circuit Minimization

| Project | Venue / Status | Links | Key Result |
| :--- | :--- | :--- | :--- |
| **[Related-Key Boomerang Attacks on Full HIGHT](hight-related-key-boomerang/)** | [IACR ePrint 2026/3341](https://eprint.iacr.org/2026/3341) | [PDF](hight-related-key-boomerang/paper/main.pdf) · [Verifier](hight-related-key-boomerang/run_quick_verify.py) | Full 32-round related-key boomerang attacks on HIGHT plus live 25-round dual-GPU key recovery (3/3 exact 128-bit keys). |
| **[Algebraic SHA-256 Circuit Minimization: Carry-Save Fusion and Certified Local Bounds](crypto-circuit-minimization/)** | Draft Paper | [PDF](crypto-circuit-minimization/paper/main.pdf) · [Verifier](crypto-circuit-minimization/verify_all_records.py) | Certified SHA-256 Boolean circuits (21,776 / 22,246 AND gates) with SAT/DRAT and ROBDD equivalence proofs plus EMP protocol benchmarks. |

---

### 4. Zero-Knowledge & Coding Theory (FRI Proximity Gaps)

| Project | Venue / Status | Links | Key Result |
| :--- | :--- | :--- | :--- |
| **[FRI Soundness Above the Johnson Bound via Threshold Halving](rs-proximity-gaps/paper1/)** | [IACR ePrint 2026/858](https://eprint.iacr.org/2026/858) | [PDF](rs-proximity-gaps/paper1/paper.pdf) · [Scope](rs-proximity-gaps/README.md#scope--honest-status) · [Lean Status](rs-proximity-gaps/paper1/lean/STATUS.md) · [Mirror](https://github.com/iotexproject/rs-proximity-gaps) | Unconditional above-Johnson FRI bound via RVW13 threshold halving (~2× query overhead vs. conjectured zero-loss baseline), accompanied by partial Lean 4 formalization (`0 sorry`). |
| **[Action-Orbit FRI Soundness above Johnson: Universal $K$-Bounds at Ethereum-Deployed Reed–Solomon Parameters](rs-proximity-gaps/paper2/)** | [IACR ePrint 2026/861](https://eprint.iacr.org/2026/861) | [PDF](rs-proximity-gaps/paper2/paper.pdf) · [Scope](rs-proximity-gaps/README.md#scope--honest-status) · [Mirror](https://github.com/iotexproject/rs-proximity-gaps) | Unconditional rate-$1/4$ sparse-pencil bounds ($K \le 10$, $K_4 \le 12$, $K_3 \le 9$) universal in $n_0$, with explicit honest separation of conditional Layer 2–3 conjectures. |

---

## Repository Conventions & Verification

- **Self-contained, offline-verifiable packages**: Every project directory carries its own `README.md`, compiled manuscript PDF (`paper/` where applicable), source code, execution records, and offline verification script. LaTeX sources are kept private; only compiled PDFs and runnable artifacts are published here.
- **Stable URLs & permanent mirrors**: Top-level directory names are kept stable so links in published papers, ePrint entries, leaderboard submissions, and public posts never break. Earlier standalone mirrors (such as [`raullenchai/tii-mceliece-gpu`](https://github.com/raullenchai/tii-mceliece-gpu) and [`iotexproject/rs-proximity-gaps`](https://github.com/iotexproject/rs-proximity-gaps)) remain intact.
- **Open collaboration**: Found an error, a tighter bound, or a faster implementation? Issues, pull requests, and independent reproductions from researchers worldwide are always welcome.

## License & Citation

Unless otherwise noted inside a specific project subdirectory, code in this repository is released under the [Apache License 2.0](LICENSE). Please check each project's `LICENSE` and `NOTICE` files for third-party attributions, and see [`CITATION.cff`](CITATION.cff) or each project README for citation metadata.
