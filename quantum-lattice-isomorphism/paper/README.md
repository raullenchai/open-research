# Quantum Cryptanalysis of Lattice Isomorphism — Paper Package

This directory contains the self-contained **IACR Cryptology ePrint Archive** manuscript, compiled PDF, submission metadata, and reproducible empirical scripts for our unified quantum cryptanalysis of the Lattice Isomorphism Problem (LIP) cryptography family.

- **Public Open Research Artifact Repository**: <https://github.com/raullenchai/open-research/tree/main/quantum-lattice-isomorphism>

## Files

- [`main.tex`](main.tex): Self-contained `11pt` US Letter article (`36` pages) with eight main sections, explicit `Appendices` (`A`–`C`), eight theorems, three TikZ figures (`fig:pareto`, `fig:pipeline`, `fig:roadmap`), twenty-one tables (`Tables 1–8` in the main body, `Tables 9–21` in Appendices A–B), and thirty verified bibliography entries.
- [`main.pdf`](main.pdf): Compiled 36-page PDF (`0` LaTeX warnings, `0` overfull/underfull boxes).
- [`eprint_submission_metadata.md`](eprint_submission_metadata.md): Ready-to-paste Title, Categories, Keywords, Public Artifact URL, and macro-free MathJax Abstract for <https://eprint.iacr.org/submit>.
- [`experiments/run_bkz_512_benchmarks.py`](experiments/run_bkz_512_benchmarks.py), [`experiments/bkz_exact_helper.cpp`](experiments/bkz_exact_helper.cpp), & [`experiments/bkz_512_results.json`](experiments/bkz_512_results.json): Cryptographic-scale `fplll 5.5.0` blind preconditioning on 14 scrambled LIP public keys up to `BLIP-512` ($m=512$) and safe-prime $p=227$ ($m=454$) plus 18 unstructured Goldstein–Mayer unit-covolume lattices ($72$ LLL/BKZ-20/40/60 stages up to $m=512$ verified against GSA and Theorem 3 WC bounds; Section 7.1, Table 7).
- [`experiments/run_empirical_benchmarks.py`](experiments/run_empirical_benchmarks.py) & [`experiments/empirical_results.json`](experiments/empirical_results.json): Exact-integer Gram-LLL preconditioning controls on 19 scrambled LIP public keys at $m\le 64$ across all four preconditioned LIP families (Section 7.1).
- [`experiments/run_p5_blind_statevector.py`](experiments/run_p5_blind_statevector.py) & [`experiments/p5_blind_statevector_results.json`](experiments/p5_blind_statevector_results.json): Baseline $2^{28}$-amplitude (`268,435,456` joint `float64` amplitudes) blind public-$Q$-only quantum statevector recovery simulation for the first safe prime $p=5$ ($q_0=2$, $m=10$).
- [`experiments/run_p7_gpu_and_multiseed.py`](experiments/run_p7_gpu_and_multiseed.py) & [`experiments/p7_gpu_and_multiseed_results.json`](experiments/p7_gpu_and_multiseed_results.json): 20-seed statistical blind recovery at $p=5$ (`20/20`, $2^{28}$ amplitudes) plus 3-seed **39-qubit (`549,755,813,888` = $2^{39}$ joint amplitudes, 4.40 TB virtual Hilbert space)** fused Metal/CUDA SRAM GPU blind statevector recovery for the second safe prime $p=7$ ($q_0=3$, $m=14$, `3/3` exact recovery; Section 7.2, Table 8).

## Reproducible Offline Build & Experiments

```sh
tectonic -C main.tex
python3 experiments/run_empirical_benchmarks.py
python3 experiments/run_p5_blind_statevector.py
```

All numerical costs in tables are base-two logarithms ($\log_2$) of modeled operation or $\mathrm{Clifford}+T$ gate counts unless explicitly noted otherwise.

## Structure & Precision Hierarchy

- **Sections 1–2 (`Introduction`, `Technical Overview`)**: Story-first synthesis, executive scorecard (`Table 1`), worst-case Pareto chart with off-scale literal-FHE marker (`Figure 1`), decoupled pipeline (`Figure 2`), and 4-tier theorem dependency map (`Figure 3`). Headline exponents are rounded to clean integers.
- **Sections 3–6 (`Preliminaries`, `Universal Preconditioning`, `LIP Family Cryptanalysis`, `Barriers & Deployed Immunity`)**: Theorems 1–8 and main-body comparison `Tables 2–6` (one decimal place).
- **Section 7 (`Empirical Validation and Experiments`)**: Live scrambled-key preconditioning (`Table 7`), reduced-dimension blind quantum statevector simulations (`Table 8`), 44-digit interval certification summary, and open netlist/alias-bias/affine-height obligations.
- **Section 8 (`Conclusion`)**: Design guidelines for LIP schemes and CIRG Statement 1 migration recommendation (`0`-bit demonstrated practical loss across 15 deployed standards).
- **Appendices `A`–`C`**: Supporting parameter sweeps and storage ledgers (`Tables 9–17`), four-decimal reference ledgers and 35-significant-digit outward-rounded interval enclosures (`Tables 18–21`), and complete deferred proofs of Theorems 1–4 and 6–7 (while Theorems 5 and 8 are proved in the main text), interval-engine formulas, and upstream Lean SHA-256 pins.

## AI Assistance Disclosure

Large language model assistants (including Google Gemini 4 Neon and OpenAI Codex) were used for algebraic exploration, literature cross-checking, verification scripting, and manuscript drafting. All mathematical proofs, exact rational and interval certificates, empirical benchmarks, and claims were independently verified by the authors, who bear full responsibility for the contents.
