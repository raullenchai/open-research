# Quantum Cryptanalysis of Lattice Isomorphism

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs)  
**Manuscript:** [`paper/main.pdf`](paper/main.pdf) · [`paper/main.tex`](paper/main.tex) · [`paper/eprint_submission_metadata.md`](paper/eprint_submission_metadata.md)

Self-contained publication package, live empirical benchmarks, blind public-$Q$-only quantum statevector simulations, and 44-significant-digit outward-rounded interval certificates for **"Quantum Cryptanalysis of Lattice Isomorphism."**

---

## Quick Verification (~8 seconds)

Run the top-level offline verifier (requires Python 3.10+ and `numpy`):

```bash
python3 run_quick_verify.py
```

This single command verifies:
1. **19/19 live scrambled LIP preconditioning instances** (`paper/experiments/empirical_results.json`, Table 7; `20`–`68` bits of $c=8$ modulus $\kappa$ compression up to $m=64$, `0.00`-bit reversed-dual QR defect, exact $1/\sqrt\alpha$ dual transport, and exact safe-prime symplectic identity $Q J_{\mathrm{sym}} Q^T = J_{\mathrm{sym}}$). To regenerate all 19 LLL trials from scratch (~39s):
   ```bash
   python3 paper/experiments/run_empirical_benchmarks.py
   ```
2. **4/4 blind public-$Q$-only quantum statevector simulations** (Table 8, AST-audited zero secret-key access):
   - `Module-LIP (p=3, toy)` ($m=6$, `131,072` joint amplitudes)
   - `D_4 (+) D_4` ($\det Q=16$, $m=8$, `1,048,576` joint amplitudes)
   - `E_8` ($\det Q=1$, $m=8$, `1,048,576` joint amplitudes)
   - **`Module-LIP (p=5, smallest true safe prime)`** ($q_0=2$ prime, $m=10$, **`268,435,456` ($2^{28}$) joint `float64` amplitudes**, `276,713,505` lattice vectors up to $\|v\|^2 \le 40$, squared-tail bound `2.07e-18`, bipartite 8-qubit FWHT error `1.88e-15`, recovering $B \in \mathrm{SL}_2(\widetilde R_5)$ in ~2.4s).
3. **13/13 certified first-crossover thresholds & 35-digit outward-rounded enclosures** (`src/verify_interval_enclosures.py`, Tables 6, 18, and 21), verifying $\mathrm{hi}(F) < \mathrm{lo}(C)$ at every threshold, $\mathrm{lo}(F) > \mathrm{hi}(C)$ across every contiguous exclusion-cover segment below $m^*$ / $p^*$, and **`0`-bit demonstrated practical security loss** across all 15 standardized or deployed LWE, SIS, NTRU, and IND-CPA FHE baselines.
4. **Manuscript & bibliography integrity** (`30/30` verified citations, `8` theorems, `21` tables, `3` figures, `0` unresolved references).

---

## Directory Layout

```text
quantum-lattice-isomorphism/
├── README.md
├── run_quick_verify.py                          # One-command offline verification suite (~8s)
├── paper/
│   ├── main.tex                                 # 36-page 11pt US Letter manuscript source
│   ├── main.pdf                                 # Compiled PDF (0 LaTeX warnings / bad boxes)
│   ├── README.md                                # Build & precision-hierarchy guide
│   ├── eprint_submission_metadata.md            # Ready-to-paste IACR ePrint metadata
│   └── experiments/
│       ├── run_empirical_benchmarks.py          # Live Gram-LLL preconditioning on 19 scrambled keys
│       ├── empirical_results.json               # Full 19-trial execution ledger (Table 7)
│       ├── run_p5_blind_statevector.py          # Full 2^28-amplitude p=5 safe-prime blind simulation
│       └── p5_blind_statevector_results.json    # p=5 execution & AST blindness audit ledger (Table 8)
├── src/
│   ├── run_blind_statevectors_d4d4_e8_p3.py     # Standalone blind statevectors for D4+D4, E8, and p=3
│   └── verify_interval_enclosures.py            # Standalone 44-digit outward-rounded interval verifier
└── results/
    ├── blind_statevectors_d4d4_e8_p3.json       # Archived D4+D4, E8, and p=3 statevector certificates
    ├── two_decimal_synthesis_grids.json         # Native two-decimal synthesis & zero-QRAM ledgers
    ├── alpha_transport_and_bw_ledgers.json      # Exact alpha-transport, 253 contraction systems & BW grids
    ├── interval_crossovers_13of13.json          # Complete 13/13 crossover witnesses & exclusion covers
    └── witness_enclosures_35digit.json          # Independently audited outward-rounded witness enclosures
```

---

## Scope & Honest Qualifications

- **Oracle & reversible-circuit models**: Concrete gate exponents are evaluated in explicit SVP-oracle (`AGPS20`, `CL21`, `BDGL16`, `GNR10+ANS18`) and reversible arithmetic (`Karatsuba`, `Strassen`) models, cleanly separating formal $c=8$ (inherited from Anthropic's compiled Lean 4 artifact) from conditional $c^* \in (2+\sqrt{2}, 8)$ calibrations, `Core-SVP` from `Full-Tour` multiplicities, and the out-of-domain `BW_16` recovery-only $\beta=60$ extrapolation.
- **Open obligations**: Synthesizing coherent Gaussian state preparation into a complete reversible netlist, proving $<1/8$ alias-bias reversal for $c \in (2+\sqrt{2}, 8)$, fault-tolerant surface-code routing, and closing the clipped-row affine-height step noted in Theorem 4 remain open obligations explicitly isolated in Section 7.3.
- **Deployed post-quantum standards**: All 15 evaluated LWE, SIS, NTRU, and IND-CPA FHE parameter sets record **`0` bits of demonstrated practical security loss**. Post-quantum migration to ML-KEM, ML-DSA, FN-DSA, and SLH-DSA should proceed without delay.
