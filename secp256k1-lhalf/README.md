# Subexponential $L_p[1/2, \sqrt{6}]$ ECDLP on `secp256k1` and Why Bitcoin Remains Completely Safe

**Short Technical Note & Reproducible Verification Artifact** (`December 16, 2026`)
- **Compiled PDF Short Note:** [`paper/secp256k1_lhalf_short_note.pdf`](paper/secp256k1_lhalf_short_note.pdf)
- **Offline Verification Suite (`< 3s`, CPU-only):** [`run_quick_verify.py`](run_quick_verify.py)

---

## Executive Summary (TL;DR)

Kaiyi Zhang (`kzoacn`, December 2026) recently presented the first unconditional deterministic classical subexponential algorithm for the Elliptic Curve Discrete Logarithm Problem (ECDLP) over arbitrary finite fields $\mathbb{F}_q$ in worst-case time $L_q[1/2, \sqrt{12}] = 2^{(\sqrt{12} + o(1))\sqrt{n\log_2 n}} \cdot D_*$ ($n = \lceil\log_2 q\rceil + 3$), prompting widespread speculation about the concrete security of Bitcoin's curve **`secp256k1`**.

In this short note, we prove two substantial mathematical improvements to Zhang's algorithm—pushing it as aggressively as its algebraic skeleton permits—and then prove a sharp **structural lower-bound barrier** showing why this entire algorithmic paradigm has **zero practical utility** against Bitcoin or any deployed 256/384/521-bit elliptic curve:

1. **Asymptotic Constant Cut from $c = \sqrt{12}$ Down to $c = \sqrt{6}$ Across All Bounded-CM Prime-Field Curves (`secp256k1`, $j = 0$, $j = 1728$, $|\Delta| = O(1)$)**:
   - Using a **Universal Vélu–Stange Odd-Degree Isogeny Net Covariance Theorem** and point-free Schoof étale $\ell$-torsion Frobenius extraction (requiring **zero integer factorization** and **zero ERH**), we construct a 2-direction half-height CM annihilation gate on the smooth curve $E(\mathbb{F}_p)$ *before* nodal Tate degeneration.
   - This reduces deterministic single-tape worst-case complexity from $L_p[1/2, \sqrt{12}]$ ($c \approx 3.4641$) to **$L_p[1/2, \sqrt{6}]$ ($c \approx 2.4495$)** across `secp256k1` and all fixed-discriminant CM prime-field families $|\Delta| = O(1)$, cutting the bare 256-bit leading term from $2^{151.5}$ down to **$2^{107.1}$**.

2. **Concrete Overhead $D_*$ Compressed by `-6,481.6` Bits (`~2^{7,971.2} → ~2^{1,489.6}` Time; Lattice Rank `1,059 → 64`)**:
   - Combining odd-level $N_0 = 3B$ **Eisenstein $\mathbb{Z}[\omega]$ hexagonal modular-form shells** ($24\times$ valence drop), a **Universal Rank-$2s$ Coset-Collapse Identity** paired with a **$2\overline{\mathcal{V}(\Lambda)}$ `mod 3\Lambda` Coset-Dijkstra All-Ties Lattice Gaussian Solver** running unconditionally in **$O^*(6^{2s}) = O^*(2^{5.170 s})$** across *all* curves (saving `-3,146.9` bits even on non-CM curves like `secp256r1`), and 2D GLV sphere rebalancing ($d_{\mathrm{GLV}} = 3, k_0 = 2$), we compress `secp256k1`'s Voronoi rank **$16.5\times$** (`1,059 → 64`), strict all-in time to **`~2^{1,489.6}`** (`~2^{1,565}` including explicit `1.32×10^9`-bit multiprecision FFT arithmetic), and live memory to **`~2^{202.9}` bits**.

3. **Brutally Honest Verdict — Why This Paradigm Is Practically Useless Against Bitcoin (`The Interpolation–Voronoi Seesaw Barrier`)**:
   - **Not a Group Homomorphism**: Contrary to popular belief, Zhang's nodal degeneration (`tate.tex`) does **not** map `secp256k1` into $\mathbb{G}_m$ via a discrete-log-preserving homomorphism. At the nodal fiber $S = 0$, curve points are assigned *arbitrary dummy scalars* $u_j \in \mathbb{F}_p^\times$ unrelated to discrete logarithms, acting purely as a Taylor-expansion scaffold to evaluate a multivariate net polynomial back at $S = 1$.
   - **No Sieving → Six Multiplicative Exponential Loops**: Because nothing factors for a single candidate scalar at $S = 0$, the algorithm cannot sieve individual relations and run sparse linear algebra (unlike STNFS/NFS). Instead, it sums complex waves over all $2^{256}$ keys simultaneously across **six nested exponential loops** whose counts *multiply*.
   - **The Seesaw Lock (`> 2^{570}` Bare; `> 2^{234}` Even With an $O(2^r)$ Lattice Oracle)**: We prove unconditionally (**Theorem 3** in the PDF) that even if **100%** of CRT prime reconstruction, positive-shift node inflation, boundary-ball DFT tables, and analytic windowing were magically reduced to cost `1`, shrinking the outer $B^{6g}$ interpolation/shell product below Pollard's $\rho$ ($2^{126.5}$) forces $Y = B^g < 2^{21.1}$, which explodes the coupled lattice rank $r$ above `131–156+` dimensions. Across the entire parameter space $(d_{\mathrm{GLV}}, g, B, k_0)$, the bare floor is locked above **`2^{570.7}`** under our $O^*(6^{2r})$ solver and above **`2^{234.8} ≫ 2^{126.5}`** even under a hypothetical dream $O(2^r)$ lattice oracle.
   - **Bottom Line**: Bitcoin's `secp256k1` retains its full **`~2^{126.5}`** classical security (GLV Pollard's $\rho$ with $O(1)$ memory). Threatening 256-bit prime-field ECC classically would require discarding the entire CRT + modular-form shell + Voronoi lattice wave-summation engine and discovering a true single-point factor-base relation sieve—an unrelated open problem for which no subexponential prime-field construction exists.

---

## 1. Quick-Start Verification (`< 3s`, Zero GPU)

```bash
python3 run_quick_verify.py
```

`run_quick_verify.py` (Python 3 + NumPy, CPU-only) executes 5 end-to-end mathematical and numerical checks:
1. **Live 256-Bit Bitcoin `secp256k1` Frobenius-GLV Decomposition**: Verifies $[m_0]G + [m_1]\phi(G) = \mathcal{O}$ for the unit-rotated 128-bit Frobenius annihilator $\pi_p - 1 \sim m_0 + m_1\phi_\beta$ ($m_0^2 - m_0 m_1 + m_1^2 = r$), Gauss-reduced $\lambda_1(L_{\mathrm{GLV}}) = 2^{127.87}$, and strict 2D sphere isolation $\mathrm{diam}_{2\mathrm{D}} = 2^{86.22} \ll \lambda_1(L_{\mathrm{GLV}})$.
2. **Universal Bounded-CM Vélu–Stange Net Covariance & Dummy-Node Non-Homomorphism**: Verifies exact net covariance across $j = 0$ ($\Delta = -3$), $j = 1728$ ($\Delta = -4$), and point-free linear Vélu extraction on odd-degree non-automorphism CM $j = 8000$ ($\Delta = -8, \deg\phi = 3$), alongside the $S = 0$ dummy-coordinate non-homomorphism check ($u_Q \ne u_P^k$).
3. **Eisenstein $\mathbb{Z}[\omega]$ Odd-Level $3B$ Shell Identity**: Verifies Gram determinant $3B^2$, exact odd Weil level $N_0 = 3B$, $24\times$ valence compression, and unimodular $D_{\mathrm{w}} = 1$ pure-integer weights at $A = 2, B = 7$.
4. **Universal Coset-Collapse & $O^*(6^{2s}) = O^*(2^{5.170 s})$ Lattice Gaussian Solver**: Verifies exact `mod 3\Lambda` Coset-Dijkstra all-ties recovery on parity-tied $D_4$ ($\le 81$ cosets, zero inner membership scans) and end-to-end $J_0 = 2$ sequential complex-phase Gaussian summation (`err < 1e-13`).
5. **Complete 6-Layer `secp256k1` Concrete Audit & Exhaustive Seesaw Barrier Proof**: Recomputes the full `~2^{1,489.6}` time / `~2^{202.9}` space budget (including the `1.32×10^9`-bit `windows.tex` precision feedback loop) and exhaustively verifies the global `> 2^{570.7}` ($\kappa = 5.170$) and `> 2^{234.7}` ($\kappa = 1.0$) Interpolation–Voronoi Seesaw lower bounds.

---

## 2. `secp256k1` (`256-bit`) Time vs. Space Panorama

Recall that in $T(n) = 2^{c\sqrt{n\log_2 n}} \cdot D_*(n)$, the factor $D_*(n) = 2^{O(\sqrt{n})}$ is **part of the multiplicative running time** (hidden inside $o(1)$ only as $n \to \infty$), not merely a space term:

| Algorithm / Model | Asymptotic Class | 256-Bit Bare Leading | **256-Bit True Time** | **256-Bit Space** | Practical Threat to Bitcoin? |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **GLV Pollard's $\rho$ (Classical SOTA)** | $O(2^{n/2}/\sqrt{6})$ | — | **`2^{126.5}` EC adds** | **`O(1)` (few KB)** | **Baseline (`126.5-bit` classical security)** |
| **Shor's Algorithm (Quantum SOTA)** | $O(n^3)$ | — | `~2^{34}–2^{37}` gates | `~1,342–2,330` logical Q | Requires fault-tolerant QC |
| **Zhang (`kzoacn`, Dec 2026) Baseline** | $L_q[1/2, \sqrt{12}]$ | `2^{151.5}` | **`~2^{7,971.2}` ops** | `> 2^{2,100}` bits | **No** (`> 2^{7,840}×` slower than $\rho$) |
| **This Note (`c = √6` + $O^*(6^{2s})$, `r = 64`)** | **$L_p[1/2, \sqrt{6}]$** | **`2^{107.1}`** | **`~2^{1,489.6}` ops** | **`~2^{202.9}` bits** | **No** (`> 2^{1,363}×` slower than $\rho$) |
| **Bare Seesaw Floor ($\kappa = 5.170$, CRT/Win $= 0$)** | $L_p[1/2, \sqrt{6}]$ | `2^{107.1}` | **`> 2^{570.7}` ops** | `> 2^{145}` bits | **No** (provable architectural lock) |
| **Dream Seesaw Floor (Oracle $\kappa = 1.0$, CRT/Win $= 0$)** | $L_p[1/2, \sqrt{6}]$ | `2^{107.1}` | **`> 2^{234.7}` ops** | `> 2^{131}` bits | **No** (`> 2^{108}×` slower than $\rho$) |

---

## 3. Where the `~2^{1,489.6}` Time Comes From (`r = 64`, `d_GLV = 3, g = 1, k_0 = 2`)

Outer loops 1–5 stream sequentially in $O^*(Y^2)$ working memory, so **their iteration counts multiply in time** while only Layer 6 dominates space:

| Layer | Multiplicative Loop | $\log_2(\text{Iterations})$ | Live Memory | Structural Cause |
| :---: | :--- | :---: | :---: | :--- |
| **1** | **2D GLV Sphere-Center Tiling** | `86.0 bits` | $O(n)$ | Enforcing 2D sphere diameter `2^{86.2} < λ₁(L_GLV) = 2^{127.87}` |
| **2** | **Nodal Tate Interpolation Nodes ($N_{\mathrm{nodes}}$)** | `212.4 bits` | $O^*(Y^2)$ | Degree $K \approx 2^{103.6}$ (`~Y²`) $\times$ positive exponent shift $3 r_0 J_0 \approx 2^{108.8}$ |
| **3** | **Auxiliary CRT Prime Loop ($\sum_\ell (\ell - 1)$)** | `226.6 bits` | $O^*(1)$ | Lifting $\mathbb{F}_p \to \mathbb{Z} \to \mathbb{C}$ (unconditional Rosser–Schoenfeld bound) |
| **4** | **Fourier Shell & Boundary Tables ($N_f$)** | `362.8 bits` | $O^*(B^2)$ | 2 low Eisenstein shell tables (`178.0b`) + 2 boundary norm balls (`184.8b`) |
| **5** | **Branches, Slopes & Half-Grid ($2^s \cdot N_G \cdot J_g^3$)** | `270.9 bits` | $O^*(1)$ | Real analytic extrapolation (`P_ε = 1.32×10^9` bits $\implies J_g \approx 2^{63.6}$) |
| **6** | **Rank-64 Lattice Gaussian Sum ($O^*(6^{2r})$)** | `330.9 bits` | **`2^{202.9}` bits** | `mod 3Λ` Coset-Dijkstra over $3^{128}$ cosets + $J_0 = 2$ doubling |
| **Total** | **Strict All-In Product** | **`1,489.6 bits`** | **`2^{202.9}` bits** | **`-6,481.6 bits` saved vs. baseline (`+70–80b` for `1.32e9`-bit FFT)** |

---

## Citation

```bibtex
@misc{chai2026secp256k1lhalf,
  author       = {Raullen Chai},
  title        = {Subexponential {$L_p[1/2,\sqrt{6}]$} {ECDLP} on \texttt{secp256k1} and Why {Bitcoin} Remains Completely Safe: {Frobenius--CM} Net Covariance, {$O^*(6^{2s})$} Lattice {Gaussian} Sums, and the {Interpolation--Voronoi} Seesaw Barrier},
  year         = {2026},
  month        = dec,
  howpublished = {\url{https://github.com/raullenchai/open-research/tree/main/secp256k1-lhalf}}
}
```
