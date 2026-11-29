# Open Research

Open research papers, reproducible artifacts, formal verification suites, and cryptographic/systems implementations by **Raullen Chai** and collaborators.

Each subdirectory is a publication package with manuscripts, code, and supporting artifacts as available; project READMEs state the scope and verification status.

## Publications & Artifacts

| Year | Project | Preprint / Venue | Artifact & Links | Summary |
| :--- | :--- | :--- | :--- | :--- |
| **2026** | **[Algebraic SHA-256 Circuit Minimization: Carry-Save Fusion and Certified Local Bounds](crypto-circuit-minimization/)** | IACR ePrint (forthcoming) | [PDF](crypto-circuit-minimization/paper/main.pdf) · [Directory](crypto-circuit-minimization/) · [Verifier](crypto-circuit-minimization/verify_all_records.py) | Certified SHA-256 Boolean circuits (**21,776** AND Fixed-IV / **22,246** AND Variable-IV) with SAT/DRAT local bounds, dual-machine hybrid SAT + clean-room C++17 ROBDD equivalence, and 180-session `emp-zk` (QuickSilver) & `emp-sh2pc` (Half-Gates) protocol benchmarks (`-2.72%`/`-1.70%`/`-1.45%` GC bytes; `-7.14%` GC runtime vs Bristol at $N=256$). |
| **2026** | **[Breaking the Fukuoka MQ Challenge Type III ($n=39$, $m=78$) Record on Commodity GPUs](mq-type3-gpu/)** | IACR ePrint (forthcoming) · [Fukuoka MQ Challenge](https://www.mqchallenge.org/) (submitted) | [PDF](mq-type3-gpu/paper/paper.pdf) · [Directory](mq-type3-gpu/) · [Verifier](mq-type3-gpu/scripts/verify_solution.py) | Hybrid $k=1$ matrix-free XL ($D=7$, $N=45.38\text{M}$) with packed INT8 Tensor Core BW1 and host-memory-tiled GPU BW2, recovering an independently verified **78/78** root for `challenge-3-39-0` ($\mathbb{F}_{31}$) alongside a six-GPU hardware-economics study. |
| **2026** | **[Packing Stern into L2: GPU-Accelerated Primal-Shortened ISD for High-Codimension Binary Goppa Key Recovery](tii-mceliece-gpu/)** | [IACR ePrint 2026/2993](https://eprint.iacr.org/2026/2993) | [PDF](tii-mceliece-gpu/paper/main.pdf) · [Directory](tii-mceliece-gpu/) · [Visual Explainer](https://raullenchai.github.io/tii-mceliece-gpu/explainer.html) · [Standalone Repo](https://github.com/raullenchai/tii-mceliece-gpu) | Cooperative L2-sized GPU Stern-style ISD (`v4`/`v5`), solving **5/5** TII McEliece Track-2 key-recovery challenges up to $mt=153$ (`TII-245`, `TII-228`, `TII-237`, `TII-235`, `TII-185`) with 174,796 verified codewords and zero-dependency witness verification. |
| **2026** | **[FRI Soundness Above the Johnson Bound via Threshold Halving](rs-proximity-gaps/paper1/)** | [IACR ePrint 2026/858](https://eprint.iacr.org/2026/858) | [PDF](rs-proximity-gaps/paper1/paper.pdf) · [Directory](rs-proximity-gaps/paper1/) · [Scope & Status](rs-proximity-gaps/README.md#scope--honest-status) · [Lean Status](rs-proximity-gaps/paper1/lean/STATUS.md) · [Standalone Repo](https://github.com/iotexproject/rs-proximity-gaps) | Unconditional above-Johnson FRI bound via RVW13 threshold halving, with ~2× query overhead versus the conjectured zero-loss baseline. Partial Lean 4 formalization (`0 sorry`, `0` project axioms; 2/~22 paper labels proved via generalization, helpers for ~12/~22). |
| **2026** | **[Action-Orbit FRI Soundness above Johnson: Universal $K$-Bounds at Ethereum-Deployed Reed–Solomon Parameters](rs-proximity-gaps/paper2/)** | [IACR ePrint 2026/861](https://eprint.iacr.org/2026/861) | [PDF](rs-proximity-gaps/paper2/paper.pdf) · [Directory](rs-proximity-gaps/paper2/) · [Scope & Status](rs-proximity-gaps/README.md#scope--honest-status) · [Standalone Repo](https://github.com/iotexproject/rs-proximity-gaps) | At rate $1/4$, unconditional sparse-pencil bounds $K \le 10$, $K_4 \le 12$, $K_3 \le 9$ universal in $n_0$. Layer 2 depends on Conjecture Q1 (rigorous $d \in \{4, 8, 12\}$; empirical $d \in \{16, 32, 64\}$); general-$f$ Layer 3 remains open, so the ABF §6.3 80.4 KiB / $2\times$ projection is conditional on closing Layers 2–3. |

## Repository Conventions

- **Self-contained artifacts**: Every project directory carries its own `README.md`, `paper/`, `src/`, verification scripts, and `LICENSE` / `NOTICE` files where applicable.
- **Permanent standalone mirrors**: Where a published paper cites an earlier standalone repository URL (e.g., [`raullenchai/tii-mceliece-gpu`](https://github.com/raullenchai/tii-mceliece-gpu)), that standalone repository is preserved intact so published links never break.

## License

Unless otherwise noted inside a specific project subdirectory, code in this repository is released under the [Apache License 2.0](LICENSE). Please check each project's `LICENSE` and `NOTICE` files for third-party attributions.
