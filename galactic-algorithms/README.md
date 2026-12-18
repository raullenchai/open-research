# Galactic Algorithms Are Formalized Rube Goldberg Machines

**Authors:** Raullen Chai and Xinxin Fan · [← Open Research Index](../README.md)  
**Draft Paper & Reproducible Verification Package** (`December 2026`)
- **Paper PDF (15 pages):** [`paper/main.pdf`](paper/main.pdf)
- **Standalone Zero-Dependency Auditor (`<1 s`, Python 3 stdlib only):** [`scripts/galactic_discriminant.py`](scripts/galactic_discriminant.py)
- **Live End-to-End Subexponential $L[1/2]$ Generator (`R1–R8`):** [`scripts/verify_universal_galactic_compiler.py`](scripts/verify_universal_galactic_compiler.py)

![Putting All 19 Benchmarks on Trial With galactic_discriminant.py](figures/fig_pipeline2_18_benchmark_dual_audit.png)

---

## Four Core Results

1. **Why Constant Optimization Cannot Rescue Galactic Proofs (Section 2 & Appendix A)**:
   - Dissects subexponential $L_\ell[1/2, 2]$ discrete logarithms on Bitcoin's 256-bit curve `secp256k1` into **Layer 1 (Lazy Verifier Proof Fat, $\sim 6,000+$ bits)** and **Layer 2 (The Unrolled-Clock Water Balloon, $+396.83$ bits of solid granite)**.
   - Unrolling a 256-bit modular clock ($\bmod\, p$) into carry-free million-digit integers and 14D complex waves locks five irreducible translation bills (`242.22 + 150.12 + 75.85 + 56.00 + 16.64 = 540.83` bits, crossing Pollard's $\rho$ only at `4,493` bits).

2. **Mass-Producing Subexponential $L[1/2]$ "Breakthroughs" Across 8 Iconic Classic Problems (Section 3 & Appendix B)**:
   - One standalone Python generator (`scripts/verify_universal_galactic_compiler.py`) compiles **8 famous textbook exponential problems** into deterministic subexponential $L[1/2]$ algorithms (unconditional on bounded-conductor `R1–R5` and $g=1$ `R6`, and modulo generic Kummer resultant non-vanishing on $g \in \{2,3\}$ `R7–R8`; `R1–R4` executed **100% live bit-exact** over $\mathbb{C} \to \mathbb{Z} \to \mathbb{F}_p$):
     - **`R1`**: $2^n$-Node Circulant Graph Shortest Path & Diffie–Hellman (`2^400.8` vs. Det. Bidir. BFS `2^144.0`, $n_* = 3,197$b) `[Live]`
     - **`R2`**: Inverting the Modular Fibonacci Sequence & Pell's Equation (`2^402.8`, $n_* = 3,260$b) `[Live]`
     - **`R3`**: Reversing Arnold's Chaotic Cat Map & Chebyshev Chaos (`2^402.9`, $n_* = 3,260$b) `[Live]`
     - **`R4`**: Clock-Jumping Bounded-Conductor 3-Tap LFSR Generators (`2^402.1`, $n_* = 3,258$b) `[Live]`
     - **`R5`**: 6D Symplectic / Cyclotomic Matrix Rotations (`2^404.2`, $n_* = 3,264$b)
     - **`R6`**: Bitcoin, Ethereum & HTTPS Elliptic Curves (`secp256k1`, `P-256`, `2^540.8`, $n_* = 4,493$b)
     - **`R7`**: Genus-2 Hyperelliptic Riemann Surfaces ($y^2 = x^5 + ax + b$, `2^738.4`, $n_* = 6,873$b — *new asymptotic complexity separation modulo generic Kummer resultant non-vanishing, yet physically dead on arrival*)
     - **`R8`**: Genus-3 Smooth Plane Quartic Curves (Klein $\deg 4$, `2^946.0` vs. Diem `2^101.3`, $n_* = 22,006$b — *new $L[1/2, 2]$ separation modulo generic Kummer resultant non-vanishing, yet physically dead on arrival*)
   - Proves the **Three-Tier Boundary** explaining why raw $2^n$ truth tables / hypercubes (`H1`, Shannon's $2^n$ wall), NP-hard knapsacks (`H2`), and post-quantum CSIDH-512 walks (`H3`) shatter the generator.

3. **The Galactic Discriminant $\mathcal{D}(n_0)$ — Extensible `<1 s` Paradigm Lower-Bound Registry (Section 4 & Appendix C)**:
   - Distributed as a pure Python-stdlib CLI/JSON registry (`scripts/galactic_discriminant.py`, **zero** third-party packages) anchored by our unrolled-clock $\mathbb{Z}$-lift conservation floor alongside modular plugins (`G1` $CW_5$ border rank, `G2` bare leading-term diagnostic, `G3` Banaszczyk premise gate), emitting a **4-field Triage Card** (`Discriminant D(n_0)`, `RED / AMBER / GREEN Verdict`, `Blocking Law`, `Minimum 0%-Fat Crossover n_*^min`) plus an optional `--max-ram-log2` physical memory-cap check ($T S^2 = \widetilde{\Omega}(r)$).
   - Tested across **19 benchmarks** (`scripts/verify_pipeline2_universal_dual_certifier.py`): flags **`16/16`** galactic or infeasible routes (`G1–G3`, all three Dec. 2026 ECDLP milestones `G4a` Zhang $L[1/2,\sqrt{12}]$, `G4b` Eike Kiltz $L[1/2,2]$, and `G4c` Paul Miller $j=0$ GLV $L[1/2,\sqrt{6}]$ $2^{619}$, all fabricated classics `R1–R8`, and hard walls `H1–H3`) as **Red ($\mathcal{D} > 0$)** while passing **`3/3`** genuine non-galactic advances as **Green**:
     - **`C1`**: AlphaEvolve fixed $4\times 4$ complex matrix multiply ($48 < 49$, $\mathcal{D} = -0.03\text{b}$ per $4\times 4$ level, compounding to $-0.18\text{b}$ at GPU scale $N = 4,096$);
     - **`C2`**: Native char-$p$ smooth index calculus on 256-bit Diffie–Hellman ($2^{82.35} \ll 2^{144.0}$, $\mathcal{D} = -61.65\text{b}$ inside the exact same $L_p[1/2]$ class as `R1`);
     - **`C3`**: Gautam Botrel's Dec 2026 native-$\mathbb{F}_p$ $\widetilde{O}(r^{1/3})$ `orbit-batch` DLP ($2^{117.69} \ll 2^{147.71}$ bit-ops in RAM on 253-bit `BLS24-315`, $\mathcal{D}_{\text{RAM}} = -30.02\text{b}$, real C++17 crossover at **`39 bits`**; under `--max-ram-log2 60` [$1\text{ EiB}$], cleanly switches to `GREEN-RAM / MEMORY-LOCKED (+37.68b)`).

4. **A Century-Long Relay: From Hilbert, Brouwer, and Gödel to Von Neumann and Landauer (Section 5 & Figure 5)**:
   - Traces the unbroken 100-year relay: **Hilbert's 1925 Münster wager** $\to$ **Brouwer's 1928 Vienna lecture** $\to$ **Gödel's 1931 Chinese Remainder trick** (§3, Lemma 1) $\to$ **big-$O$'s $n \to \infty$ back door** (where even 100% constructive `R1–R4` code spawns physical ghosts) $\to$ **Gödel's March 20, 1956 letter to a dying von Neumann** ($kn$ or $kn^2$ with modest constant $k$) $\to$ **von Neumann, Landauer, and $\mathcal{D}(n_0)$ as a conservation law of algorithmic representation**.

---

## One-Command Standalone Reproduction (`galactic_discriminant.py` Uses Python Stdlib Only)

```bash
cd galactic-algorithms
# 1. Run standalone Galactic Discriminant CLI across all 19 benchmarks + verbose bit-by-bit sweep ledger:
python3 scripts/galactic_discriminant.py
python3 scripts/galactic_discriminant.py --verbose-sweep
python3 scripts/galactic_discriminant.py --name "Eike Kiltz L[1/2, 2] ECDLP" --n0 256 --baseline-log2 144.0 --raw-cost-log2 6500.0 --archetype kummer_zlift --genus 1
python3 scripts/galactic_discriminant.py --name "Paul Miller GLV secp256k1 (2^619)" --n0 256 --baseline-log2 142.5 --raw-cost-log2 619.0 --archetype quotient_shell_zlift --cm-split 2

# 2. Run full verification suites & regenerate all figures (NumPy + Matplotlib):
python3 scripts/verify_synthetic_galactic_dlp.py
python3 scripts/verify_universal_galactic_compiler.py
python3 scripts/verify_anti_galactic_primal_dual_auditor.py
python3 scripts/verify_pipeline2_universal_dual_certifier.py
python3 scripts/plot_secp256k1_waterfall.py
python3 scripts/plot_10_family_galactic_sweep.py
python3 scripts/plot_pipeline2_18_benchmark_dual_audit.py
python3 scripts/plot_three_firewalls_landauer.py
```

---

## Bit-by-Bit Audit Ledger on 256-Bit `secp256k1` (`python3 scripts/galactic_discriminant.py --verbose-sweep`)

### 1. Pass-0 $\to$ Pass-14 Waterfall & Zero-Fat Floor Summary

| Stage / Milestone | 256-Bit Cost | Exact Breakdown / Mechanism |
| :--- | :---: | :--- |
| **Zhang Raw 1-Stage Lean 4 (`G4a`)** | `~2^7,971.00` | Sledgehammer verifier inequalities + dense tensor wave grid |
| **Kiltz Raw 2-Stage Bound (`G4b`)** | `>2^6,500.00` | Theoretical 2-stage $L_\ell[1/2, 2]$ asymptotic proof |
| **Cypher Stack 1-Stage Golf (`G4a`)** | `2^896.20` | 1-stage constant compression (Paper 12) |
| **Paul Miller $j=0$ GLV Golf (`G4c`)** | `2^619.00` | Single-curve GLV half-height + lattice tuning (`2^633` in MiB RAM) |
| **Our Pass 4 (Conjugate-Paired Primes)** | `2^612.40` | 4-fold folded CRT primes + tightened outer resultant bound |
| **Our Pass 9 (Sparse Smolyak Grid)** | `2^551.80` | 14D Neyman–Pearson knapsack-pruned Smolyak wave sampling |
| **Our Pass 14 (Concrete Bedrock Limit)** | **`2^540.83`** | `242.22` ($N_0$+CRT) + `150.12` (Wave) + `75.85` (Branch) + `56.00` (Stencil) + `16.64` (Probe) |
| **0%-Fat 2-Stage Floor (`G4b`, Eq. 3)** | **`>= 2^377.90`** | Zero stencil/probe, all primes, $(a{-}1)\log_2 192$, $\ell_1$ cross-polytope wave floor ($a=13$) |
| **0%-Fat 1-Stage Floor (`G4a`, Eq. 3)** | **`>= 2^346.07`** | 1-stage general quotient-shell + CRT + $\ell_1$ wave floor ($d=16$) |
| **0%-Fat $j=0$ GLV Floor (`G4c`, Eq. 3)** | **`>= 2^227.97`** | $j=0$ GLV half-height quotient-shell + CRT + $\ell_1$ wave floor ($d=14, g=1$) |
| **Classical Pollard's $\rho$ Baseline** | **`2^144.00`** | Uniform $2^{n/2}\cdot n^2$ bit-ops (`2^142.50` for GLV-$\rho$) |

### 2. Eq. (3) Term-by-Term Minimization Sweep: Kiltz 2-Stage 4D-Kummer (`G4b`, $n_0 = 256$)

| Block Count $a$ | $b_{\text{res}}(a)$ | $(a-1)\beta_{\text{branch}}$ | $b_{\text{CRT}}(H)$ | $b_{\text{wave}}(s, H)$ | Zero-Fat Floor |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `8` | `140.25b` | `53.09b` | `148.26b` | `73.59b` | `2^415.21` |
| `10` | `115.46b` | `68.26b` | `123.88b` | `81.34b` | `2^388.94` |
| `11` | `106.49b` | `75.85b` | `115.08b` | `85.19b` | `2^382.62` |
| `12` | `99.05b` | `83.43b` | `107.79b` | `88.85b` | `2^379.12` |
| **`13` (Opt)** | **`92.78b`** | **`91.02b`** | **`101.65b`** | **`92.46b`** | **`2^377.90`** |
| `14` | `87.42b` | `98.60b` | `96.41b` | `96.07b` | `2^378.50` |
| `16` | `78.75b` | `113.77b` | `87.97b` | `103.05b` | `2^383.56` |

### 3. Eq. (3) Term-by-Term Minimization Sweep: Paul Miller $j=0$ GLV (`G4c`, $n_0 = 256$)

| Quotient Count $d$ | Optimal Shell | $1 + b_{\text{res}} + N_f$ | $b_{\text{CRT}}(H)$ | $b_{\text{wave}}(s, H)$ | Zero-Fat Floor |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `10` | `shell g=1` | `83.07b` | `34.26b` | `115.24b` | `2^232.57` |
| `12` | `shell g=1` | `68.67b` | `30.66b` | `129.06b` | `2^228.39` |
| `13` | `shell g=1` | `63.15b` | `29.30b` | `135.72b` | `2^228.17` |
| **`14` (Opt)** | **`shell g=1`** | **`58.44b`** | **`28.16b`** | **`141.38b`** | **`2^227.97`** |
| `15` | `shell g=1` | `54.38b` | `27.18b` | `147.41b` | `2^228.97` |
| `17` | `shell g=1` | `47.71b` | `25.60b` | `158.75b` | `2^232.07` |
