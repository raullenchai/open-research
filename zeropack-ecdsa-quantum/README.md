# ZeroPack: Phase-Audited Quantum Point Addition and Resource Scenarios for 256-Bit Elliptic Curves

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs)  
**Manuscript:** [paper/main.pdf](paper/main.pdf)

ZeroPack is a 1,342-qubit secp256k1 point adder. Across ten million sampled inputs it produced 355 failures, including 78 detected only by the phase check. Removing one phase correction preserved the classical failure count and Toffoli numerator while raising the phase failure count from 181 to 1,250,705.

---

## Quick Verification

From this directory run

```sh
python3 run_quick_verify.py
```

The offline verifier checks the manuscript and archive hashes, recomputes one-sided 99% Clopper–Pearson upper limits at 90 significant digits, and encloses the binomial CDF on both sides of each passing cutoff. It replays wrapper CCX gates and wire lifetimes, emits the field primitives, and checks the hardware transfers against Table 6. The bundled 21 integration tests use NumPy, PyTorch, a C++17 compiler and zstd support. They exercise the CPU evaluator and small statevectors. The 24-qubit results come from the pinned T4 archive.

## Headline Resource & Phase-Audit Summary

Each distance is the conditional 32-window bound rounded to the displayed precision. A bound above 0.50 misses the chosen allowance. All three wrapped costs are modeled.

| Stream | Adder Q | Union failures / shots | Sparse distance | General distance | 28 / 32 windows (million CCX) |
|---|---:|---:|---:|---:|---:|
| #708 | 1,227 | 22,822 / 10M | 0.545 | 1.000 | — |
| ZeroPack | 1,342 | 355 / 10M | 0.072 | 0.406 | 25.90 / 29.60 |
| Omitted CZ | 1,342 | 1,250,866 / 10M | 1.000 | 1.000 | — |
| sky20 | 1,174 | 23,230 / 10M | 0.550 | 1.000 | — |
| q1150 | 1,150 | 27,121 / 10M | 0.593 | 1.000 | — |
| ZeroPack-994 | 994 | 5 / 10M | 0.0130 | 0.0733 | 135.15 / 154.46 |
| ZeroPack-843 | 843 | 1 / 1M | 0.0291 | 0.1649 | 870.69 / 995.08 |

The principal panels comprise 30M Tesla T4 shots and 31M DGX Spark GB10 shots. Two additional 100k-shot Gu–Lukin reference runs appear separately in the DGX ledger. The T4 statevector archive contains 63 verified toy-curve recoveries at 12–24 qubits, 15 fault runs and 54 unitary checks.

---

## Directory Layout

```text
zeropack-ecdsa-quantum/
├── run_quick_verify.py
├── paper/main.pdf
├── gpu_audit/       CUDA evaluator, CPU reference checks, notebook and pinned build patches
├── src/             Reversible arithmetic, confidence intervals and hardware transfer equations
└── results/         T4 archive and digest, DGX aggregates, arithmetic and paired ablation ledger
```

The full emitters replay 1,199,995 instructions for the dense wrapper and 2,828,780 for the low-width wrapper. Run either wrapper module directly for its complete instruction histogram and stream digest. The dense wrapper charges 101,466 gross CCX and credits 1,472 for its baseline seams. The low-width wrapper charges 143,345 gross and credits 2,560. The secp256k1 fold emits 1,003 clean or 753 dirty CCX.

## Reproducing the 10M-Shot CUDA Sweeps

The GPU guide covers building three streams from the pinned benchmark revision, matching the 9,024-shot Rust reference, and replaying the archived seed and batch schedule. [GPU audit instructions](gpu_audit/README.md)

## Scope & Honest Qualifications

- **Arithmetic composition.** The 28- and 32-window scenarios add a measured point-addition cost to a separately emitted lookup wrapper. The wrapper uses word-arithmetic seams. Continuous reversible stitching modulo the prime remains open.
- **Coherent error.** The 61M-shot audit estimates sampled failure mass under the IID model. The general dilation bound assumes ideal-prefix bad-mass estimates. The sparse bound additionally assumes norm-preserving trajectory maps. A worst-case diamond-norm proof remains open.
- **Curve coverage.** The audited point-addition streams are native to secp256k1. Native P-256 and Curve25519 evidence covers field primitives, with packed-EEA block counts under the declared register-width convention. Fast cross-curve scenarios transfer kernel costs.
- **Hardware.** The manuscript surveys demonstrations spanning 1–48 logical qubits. Its addressed scenarios require 859–1,358 qubits. Planar, cat, trapped-ion and Pinnacle times are per-attempt projections. The yoked estimate gives an illustrative storage footprint.
