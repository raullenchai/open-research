# Live $k=12$ `BN-31` ($u_0 = 78$, `372-bit` $\mathbb{F}_{p^{12}}^\times$) $K_{6,35}^+$ 12D GPU Siever & Algebra Suite

Exact algebraic twin of BN254 over the identical sextic tower $K_{6,35}^+ = \mathbb{Q}(\varphi, \eta)$ with identical residue $p \bmod 35 = 33$, identical Frobenius sign $s_P = -1$, identical coupled polynomials $(g, f)$, and exact Grumpkin-31 2-cycle:
- $u_0 = 78$, $p = 1{,}349{,}772{,}373$ (31-bit prime), $r = 1{,}349{,}735{,}869$ (31-bit prime, $r \equiv 1 \pmod{12}$), $\mathbb{F}_{p^{12}}^\times = 372\text{ bits}$
- $E/\mathbb{F}_p: y^2 = x^3 + 5$, Grumpkin-31 $E'/\mathbb{F}_r: y^2 = x^3 + 18$ of exact order $p$

## Verified Silicon Results (1× NVIDIA RTX 4090)

Receipt: [`results/bn31_k12_silicon_receipt.json`](results/bn31_k12_silicon_receipt.json)

1. **Exact $K_{6,35}^+$ $C_{12}$ Algebra & Pairing (`bn43_algebra.py`):**
   - `20/20` bit-exact GMP vs. Python $K_{6,35}^+$ $(N_g, N_f)$ norms;
   - Exact Optimal Ate pairing bilinearity $e([a]G_1, [b]G_2) = e(G_1, G_2)^{ab}$ in $K_{6,35}^+$ $\mathbb{F}_{p^{12}}$;
   - Exact Type-2 $W_3/W_4$ $C_{12}$ eigenvalue invariance and exact $\chi_{\omega_{12}}$ Schirokauer ranks (`0` on $L_g$, `4` on $L_f$);
   - Exact `(BN-31, Grumpkin-31)` 2-cycle order check.
2. **12D 42KB Shared-Memory CUDA Siever (`bn43_12d_sieve.cu`) on RTX 4090:**
   - Scanned $11{,}890 \times 42{,}875 = \mathbf{509{,}783{,}750}$ 12D lattice points in **`1.894 s`** GPU time (**`0.2691 Gcand/s`** raw GPU; `21.270 s` / `0.0240 Gcand/s` end-to-end with 16-core GMP cofactoring).
   - **Live confirmation of Unit-Rank-5 Multiplicity:** All **`156`** non-degenerate $C_{12}$-decomposed smooth relations collected in the naive origin-centered 12D box collapsed to **`1` unique algebraic row** (`156×` unit-rank-5 + $C_{12}$ multiplicity), directly confirming Figure 2(a) of the main paper.
   - **Degree-48 $L_f$ Structural Norm Floor:** Confirmed $133$–$165$-bit generic $N_f$ norms at radius $2$–$3$ independent of $u_0$, demonstrating why full cold-start $K_{6,35}^+$ Phase A requires $B \ge 23$.
