# Elliptic Curve Discrete Logarithms in $L[1/2, \sqrt{6}]$ Time — and Why Bitcoin Is Still 100% Safe

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · [← Open Research Index](../README.md)  
**Short Note & Reproducible Verification Package** (`December 16, 2026`)
- **PDF Short Note (Plain-English Main Text + Technical Appendix):** [`paper/secp256k1_lhalf_short_note.pdf`](paper/secp256k1_lhalf_short_note.pdf)
- **3-Second Offline Verifier (CPU-only, Python 3 + NumPy):** [`run_quick_verify.py`](run_quick_verify.py)

![Classical ECDLP After L[1/2]: Pushing c = √12 → √6 vs. Why Bitcoin Remains 100% Safe](charts/secp256k1_lhalf_sqrt6_roadmap.png)

---

## The Whole Story in Plain English (3-Minute Read)

### 1. Red Pill vs. Blue Pill: How to Read the Chart Above
In *The Matrix*, the **Red Pill** wakes you up to hard reality while the **Blue Pill** leaves you inside a seductive illusion. The chart above stages that exact duel across elliptic-curve key sizes $b \in [120, 560]$ bits (plotting each algorithm's *bare* leading term with hidden overhead $D_* = 1$):

- **Red Line (The Red Pill of Reality — Pollard's $\rho$):** Today's cold, hard physical reality. On a 256-bit `secp256k1` key, Pollard's $\rho$ takes **`~2^{126.5}`** elliptic-curve additions and **virtually zero memory** (a few kilobytes). Unbroken for 40 years; Bitcoin remains completely safe.
- **Blue Line (The Blue Pill of Asymptotic Illusion — Zhang's $L[1/2, \sqrt{12}]$, $c \approx 3.46$):** Looking only at Zhang's (`kzoacn`, Dec 2026) bare asymptotic curve creates the illusion that classical ECC is about to fall: past **387 bits** it bends below the Red Line. Yet at Bitcoin's **256 bits**, even its *bare* leading term sits at **`2^{151.5}`** (25 bits *slower* than Red) — and its hidden overhead $D_*$ inflates true runtime to **`~2^{7,971}`** operations.
- **Purple Dashed Line ($c = \sqrt{8} \approx 2.83$):** The 256-bit crossover benchmark (`2^{123.7}` at 256 bits) showing how far $c$ must drop before a bare $L[1/2, c]$ curve even dips below the Red Line at 256 bits.

---

### 2. Down the Rabbit Hole into *Matrix* Green: Pushing $c$ from $\sqrt{12}$ to $\sqrt{6}$
What happens if we push Zhang's algebraic framework as deep into **Matrix Green** as mathematics allows?

**We proved that on `secp256k1` (and every fixed-CM prime-field curve), you can push $c$ all the way down to $\sqrt{6} \approx 2.45$ (the Bright Green Line on the chart):**

1. **Why naive symmetry fails inside Zhang's paper**: Bitcoin's curve $y^2 = x^3 + 7$ has a fast built-in 6-fold symmetry that splits any 256-bit scalar multiplication into two half-size **128-bit** coordinates. Zhang's algorithm deforms the curve into a singular curve whose generic family loses that symmetry completely.
2. **How we bypassed it**: Instead of pushing the symmetry onto the singular curve, we proved an exact covariance law that combines **two half-height elliptic-net gates on the original smooth curve first**, using the curve's point-count trace to split the group action into two 128-bit halves deterministically (with zero integer factoring).
3. **The asymptotic jump ($\sqrt{12} \to \sqrt{6}$)**: Cutting the scalar height in half cuts the number of multiplier stages in half. Re-balancing the block size drops the asymptotic constant from **$\sqrt{12} \approx 3.46$ straight down to $\sqrt{6} \approx 2.45$** — **breaking past the Purple Line ($\sqrt{8}$)!**
   - On the chart, the **Green Line** crosses the Red Line at just **164 bits**, and at **256-bit `secp256k1`** its bare leading term drops from `2^{151.5}` down to **`2^{107.1}`** (~20 bits below Pollard's $\rho$!).
4. **Slashing `-6,481.6 bits` off the real runtime**: We also replaced square digit grids with hexagonal digit grids (`24×` smaller carry tables) and proved a faster universal lattice-sum solver (cutting the exponential lattice-sum base from $2^6$ down to $6^2 \approx 2^{5.17}$ per dimension across *all* curves). Together with 2D key-space rebalancing, this compresses `secp256k1`'s internal lattice dimension **16.5×** (from `1,059` down to **`64`**) and cuts total concrete operations from **`~2^{7,971}` down to `~2^{1,490}`**.

---

### 3. Why Bitcoin Is STILL 100% Safe (and Why This Attack Paradigm Is Practically Useless)

Wait: if our Green Line's bare leading term is **`2^{107.1}`** at 256 bits, why isn't Bitcoin broken?

Because in subexponential complexity notation, **the colored lines only plot the first half of the runtime formula**:

$$\text{True Running Time} \;=\; \underbrace{\text{Bare Colored Line}}_{\mathbf{2^{107.1}}\text{ at 256-bit}} \;\times\; \underbrace{\text{Overhead Factor } D_*}_{\mathbf{2^{1,382.5}}\text{ at 256-bit}} \;=\; \mathbf{2^{1,489.6}\text{ operations!}}$$

> **Important:** $D_*$ is **compute time**, not just memory! Mathematicians fold $D_*$ into `$o(1)$` because its ratio to the leading term slowly vanishes at million-bit keys. **At 256 bits, $D_*$ completely dominates both compute time (`~2^{1,490}`) and memory (`~2^{203}` bits).**

Why is $D_*$ so astronomically huge, and why can't clever engineering shrink it away?

1. **It is NOT a real shortcut into a multiplicative group (unlike NFS)**:
   When we broke pairing curves like [`MNT6-124`](../mnt6-124/) and [`MNT4-126`](../mnt4-126/) on GPUs using Special Tower Number Field Sieve (STNFS), a genuine ring homomorphism let us **sieve candidate points one by one**, collect millions of sparse linear relations, and solve a matrix on GPUs.
   Zhang's curve degeneration **does not do that**: at the singular curve ($S = 0$), it assigns curve points **arbitrary fake coordinates** that carry *zero* discrete-log information! Nothing factors or cancels for an individual key at $S = 0$; it is merely a polynomial scaffold that must reconstruct a degree-`2^{104}` Taylor series in $S$ across `2^{212}` evaluation nodes before plugging back into $S = 1$.
2. **No sieving forces 6 nested exponential `for`-loops that multiply**:
   Unable to sample smooth relations, the algorithm sums complex waves over *all $2^{256}$ candidate keys at once* so non-solutions cancel by wave interference. Translating finite-field curve arithmetic into exact complex wave interference requires **6 nested exponential loops** (2D key tiling $\times$ Taylor nodes $\times$ CRT big-integer primes $\times$ carry-cancellation tables $\times$ interval frequencies $\times$ closest-vector search in a 128-dimensional lattice). Their loop counts **multiply** in time.
3. **The Seesaw Lock (Proved)**:
   What if future researchers magically eliminated **100%** of the CRT prime loop, carry shifts, boundary tables, and interval smoothing for free? We proved the two remaining core pieces are **permanently locked on a seesaw**:
   - To keep the outer polynomial & carry-table loop faster than Pollard's $\rho$ (`< 2^{126.5}`), you *must* pick a small block size ($< 2^{21}$).
   - Picking a small block size forces a 128-bit secret key to split into many blocks, pushing the coupled lattice dimension back up above **`131–156+` dimensions**, where complex-phase lattice summation explodes!
   - Conversely, picking a large block size to shrink the lattice to `64` dimensions blows the outer polynomial & carry loop past `2^{330+}`.
   - **Hard Mathematical Floor**: Across *every* possible parameter choice, the bare seesaw floor cannot drop below **`2^{570.7}`** with our lattice solver — and cannot drop below **`2^{234.8}`** (`> 2^{108}×` slower than Pollard's $\rho$!) even if someone handed you an idealized $2^r$-time lattice oracle.

---

## At a Glance: `secp256k1` (`256-bit`) Security Comparison

| Attack / Theoretical Model | Curve on Chart | Bare 256-Bit Term | **True 256-Bit Compute Time** | **256-Bit Memory** | Practical Impact on Bitcoin? |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Pollard's $\rho$ (Today's Classical SOTA)** | **Red Line** | — | **`2^{126.5}` EC adds** | **`O(1)` (a few KB)** | **Real-world baseline (100% safe)** |
| **Shor's Algorithm (Quantum SOTA)** | — | — | `~2^{34}–2^{37}` quantum gates | `~1,342–2,330` logical Q | Needs fault-tolerant quantum computer |
| **Zhang (`kzoacn`, Dec 2026) Paper** | **Blue Line** ($c = \sqrt{12}$) | `2^{151.5}` | **`~2^{7,971.2}` ops** | `> 2^{2,100}` bits | **Zero** (`> 2^{7,840}×` slower than $\rho$) |
| **This Work (`c = √6` + Rank-64 Compression)** | **Green Line** ($c = \sqrt{6}$) | **`2^{107.1}`** | **`~2^{1,489.6}` ops** | **`~2^{202.9}` bits** | **Zero** (`> 2^{1,363}×` slower than $\rho$) |
| **Seesaw Bare Floor (Free CRT & Windows)** | Green Line ($c = \sqrt{6}$) | `2^{107.1}` | **`> 2^{570.7}` ops** | `> 2^{145}` bits | **Zero** (architectural lock) |
| **Seesaw Dream Floor (+ Idealized $2^r$ Oracle)** | Green Line ($c = \sqrt{6}$) | `2^{107.1}` | **`> 2^{234.7}` ops** | `> 2^{131}` bits | **Zero** (`> 2^{108}×` slower than $\rho$) |

---

## Where the `~2^{1,490}` Operations Come From (The 6 Nested Loops)

Outer loops 1–5 run as streaming accumulators, so **their iteration counts multiply in time**, while Loop 6 holds the shortest-vector coset table in memory:

| Loop | What It Does in Plain English | $\log_2(\text{Iterations})$ | Memory Used |
| :---: | :--- | :---: | :---: |
| **1** | **2D Key-Space Tiling** (keeps each 2D search ball smaller than `secp256k1`'s symmetry-lattice spacing) | `86.0 bits` | Tiny |
| **2** | **Taylor Polynomial Evaluation Nodes** (reconstructs the degree-`2^{104}` curve series around $S = 0$) | `212.4 bits` | `~2^{104}` bits |
| **3** | **CRT Big-Integer Primes** (translates $\bmod\,p$ algebra into ordinary integers so complex waves work) | `226.6 bits` | Tiny |
| **4** | **Carry-Cancellation Shell Tables** (cancels redundant digit representations across 2D hexagonal grids) | `362.8 bits` | `~2^{85}` bits |
| **5** | **Interval Smoothing Frequencies** (turns sharp quotient inequalities into smooth Gaussian waves) | `270.9 bits` | Tiny |
| **6** | **64-Dimensional Lattice Wave Sum** (shortest-vector search across $3^{128}$ cosets of a 128D lattice; see Appendix) | `330.9 bits` | **`2^{202.9}` bits** |
| **Total** | **All 6 Loops Multiplied Together** *(down `-6,481.6 bits` from original `~2^{7,971.2}`)* | **`1,489.6 bits`** | **`2^{202.9}` bits** |

*(Adding the bit-level FFT cost of `1.32`-billion-bit high-precision arithmetic inside Loop 6 adds `+70–80` bits, for `~2^{1,565}` physical bit-operations.)*

---

## Bottom Line: Why Bitcoin Remains 100% Safe

Asymptotically, Zhang's $L[1/2, \sqrt{12}]$ theorem—and our $L[1/2, \sqrt{6}]$ strengthening across CM curves—look mathematically beautiful, precisely because asymptotic notation sweeps the extra factor $D_*$ into a "negligible" $o(1)$ term as key sizes approach infinity.

At Bitcoin's 256-bit scale, however, **that hidden $D_*$ factor is the true dominant term** (`~2^{1,383}` vs. `2^{107.1}`), is exceedingly hard to shrink any further, and is **mathematically locked in place** by our Interpolation–Voronoi Seesaw Barrier (`> 2^{570.7}` bare; `> 2^{234.7}` even with an idealized $2^r$-time lattice oracle). **Therefore, Bitcoin remains 100% safe against this entire wave-summation paradigm.** Any practical classical threat to `secp256k1` would have to discard all six nested wave-summation loops and invent a true single-point **factor-base relation sieve** (analogous to NFS, where individual curve points factor cheaply into a small basis and sparse linear algebra finishes the job on GPUs)—a completely different problem that remains wide open.

---

## Reproduce Every Number in 3 Seconds

```bash
python3 run_quick_verify.py
```

Runs 5 self-contained checks on any laptop CPU (zero GPU required):
1. Live 256-bit Bitcoin `secp256k1` 128-bit symmetry split & 2D ball isolation check.
2. Smooth-curve symmetry covariance across 3 representative CM curve families, plus proof that Zhang's $S = 0$ dummy coordinates are not a group homomorphism.
3. Hexagonal carry-table compression (`24×` smaller bounds) & integer-weight check.
4. Universal coset-collapse & `2^{5.17}`-per-dimension shortest-vector lattice solver check.
5. Complete 6-layer `~2^{1,489.6}` concrete audit & exhaustive proof of the `> 2^{570.7}` / `> 2^{234.7}` Seesaw Barrier.

---

<details>
<summary><b>Technical Appendix: Formal Theorems, Exact Parameters & Hex Constants (Click to Expand)</b></summary>

<br>

### A.1 Bounded-CM $L_p[1/2, \sqrt{6}]$ via Smooth-Curve Vélu–Stange Net Covariance (Theorem 1)
For any ordinary prime-field family $E/\mathbb{F}_p$ whose endomorphism ring has fixed CM discriminant $|\Delta| = O(1)$ and odd-degree separable generator $\phi \in \mathrm{End}_{\mathbb{F}_p}(E)$ ($\deg\phi = 2m + 1 = O(1)$, $\phi^*\omega = \alpha\omega$, monic kernel polynomial $\psi_\phi(x)$ of degree $m$), Stange's elliptic net satisfies:
$$W_v(\phi(R_1), \dots, \phi(R_{s_0})) = \alpha^{1 - D_v}\!\left(\prod_{j=1}^{s_0} \psi_\phi(x(R_j))^{-A_j(v)} \prod_{1\le i<j\le s_0} \psi_\phi(x(R_i + R_j))^{-v_i v_j}\right) C_{\phi, v}(R)\, W_v(R),$$
where $C_{\phi, v}(R) = W_v(R)^{2m} \psi_\phi(x([v\cdot R]))$ ($C_{\phi, v} = 1$ when $m = 0$, e.g., $j = 0, 1728$). From Schoof's trace $t_E = p + 1 - \#E(\mathbb{F}_p)$ and $4p - t_E^2 = |\Delta| s_E^2$, unique-root linear Vélu elimination extracts $(\alpha, \psi_\phi)$ and Schoof's finite étale $\ell$-torsion algebra selects $\pi_p - 1 = m_0 + m_1\phi$ ($|m_0|, |m_1| = O(\sqrt{p})$) deterministically in $\mathrm{poly}(n)$ bit time (zero integer factoring, zero ERH). Halving the base-$Y$ chain length $d_{\mathrm{CM}} \sim \frac{n}{2\log_2 Y}$ yields $\min_\alpha(6\alpha + \frac{1}{4\alpha})\sqrt{n\log_2 n} = \sqrt{6}\sqrt{n\log_2 n}$ at $\alpha^* = 1/\sqrt{24}$.

- **Live 256-bit `secp256k1` ($\mu_6$-rotated Frobenius–GLV annihilator)**:
  - `m_0 = -0xe4437ed6010e88286f547fa90abfe4c3` (`128` bits)
  - `m_1 = +0x3086d221a7d46bcde86c90e49284eb15` (`126` bits)
  - $m_0^2 - m_0 m_1 + m_1^2 = r_{\text{secp256k1}}$, $[m_0]G + [m_1]\phi(G) = \mathcal{O}$, Gauss-reduced $\lambda_1(L_{\mathrm{GLV}}) \approx 2^{127.866}$.

### A.2 Odd-Level $3B$ Eisenstein Shells & Unconditional $O^*(6^{2s}) = O^*(2^{5.170 s})$ Lattice Gaussian Solver (Theorem 2)
1. **Hexagonal Shells**: Using $Q(v, w) = v^2 - v w + w^2$ with $B = A^2 + A + 1$ ($A \not\equiv 1 \pmod 3 \implies \gcd(B, 6) = 1$) yields Gram determinant $3B^2$, exact odd Weil level $N_0 = 3B$, and order-6 orthogonal symmetry $U_6 = \{\pm 1, \pm A, \pm(A+1)\}$, cutting the modular-form valence bound $24\times$ per level from $\lfloor \frac{4}{3} h B^2 \rfloor$ to $\lfloor \frac{1}{18} h B^2 \rfloor$.
2. **Coset-Collapse & `mod 3Λ` Coset-Dijkstra**: In rank-$s$ quadratic-phase Gaussian summation (rank-$2s$ Poisson lattice $\Lambda = F\mathbb{Z}^{2s}$), shifting $(\tilde{u}, k) = (u + (\epsilon \wedge \eta), k)$ collapses all $4^s$ child Gram entries onto half-translates of one base vector $c_0 = (-a, -2q_1)^t$:
   $$A_\epsilon \overline{A_\eta} = \frac{(\det 2A)^{-1/2}}{2^s} \sum_{\rho \in \{0,1\}^s} (-1)^{\rho^t(\epsilon \wedge \eta)}\, i^{\rho^t(\epsilon - \eta)}\, W(\epsilon \oplus \eta, \rho).$$
   Single-coordinate splitting ($J_0 = 2$) cuts $Z_\tau$ doubling to $O^*(2^{5s})$. Every tied global minimizer $x \in h + F\frac{a}{2} + \Lambda$ satisfies $y := 2x \in \mathcal{Q}_h^{(2)} := (2h + \Lambda) \cap 2\overline{\mathcal{V}(\Lambda)}$ and $\|y - 3u\|^2 \ge \|y\|^2 + 3\|u\|^2 > \|y\|^2$ ($\forall u \in \Lambda \setminus \{0\}$), making $y$ strictly unique in its `mod 3Λ` coset. Dijkstra across the $3^{2s}$ cosets of $\Lambda / 3\Lambda$ over edges $\mathcal{A}(\Lambda)$ ($|\mathcal{A}(\Lambda)| < 2^{2s+1}$) recovers all tied minimizers across all $2 \cdot 2^{2s}$ half-translates in deterministic time $O^*(3^{2s}\cdot 2^{2s}) = O^*(6^{2s}) \approx O^*(2^{5.170 s})$ and space $O^*(3^{2s}) \approx O^*(2^{3.170 s})$.
3. **Compressed `secp256k1` Configuration (`r = 64`)**: $d_{\mathrm{GLV}} = 3, g = 1, k_0 = 2, A = 2{,}592{,}225, B = 6{,}719{,}633{,}042{,}851 \approx 2^{42.61}$ (`diam_2d = 2^{86.22} << 2^{127.87}`, $h_1 = 3, h_0 = 11, s_{\mathrm{cols}} = 14, P_\epsilon = 1.32 \times 10^9$).

### A.3 Interpolation–Voronoi Seesaw Lower Bound (Theorem 3)
Over all valid $(d_{\mathrm{GLV}} \ge 1, g \ge 1, B = A^2 + A + 1 \ge 7, k_0 \ge 1)$ on 256-bit `secp256k1` satisfying $B^{g\,d_{\mathrm{GLV}}} > \max(|m_0|, |m_1|)$ and $\mathrm{diam}_{2\mathrm{D}}(B, k_0) < \lambda_1(L_{\mathrm{GLV}})$, even setting CRT, $J_0$ shifts, boundary tables, and windowing to cost `1`, the bare product $N_{\mathrm{cent}}(B, k_0)\cdot 4 B^{2g} \cdot \max(1, B^2/36)^{2g} \cdot 2^{\kappa r}$ ($r \ge 2k_0 + d_{\mathrm{GLV}}(6g+3) + (2d_{\mathrm{GLV}}-1)(2g+1)$) has global minimum **`2^{570.70}`** at $\kappa = 2\log_2 6$ (`(d_GLV, g, A, k_0) = (3, 1, 2592225, 2)`) and **`2^{234.78} > 2^{234.7}`** at $\kappa = 1.0$ (`(8, 1, 510, 7)`, $B = 260{,}611$).

</details>

---

## Citation

```bibtex
@misc{chaifan2026secp256k1lhalf,
  author       = {Raullen Chai and Xinxin Fan},
  title        = {Elliptic Curve Discrete Logarithms in {$L[1/2, \sqrt{6}]$} Time --- and Why {Bitcoin} Is Still 100\% Safe},
  note         = {MachineFi Labs},
  year         = {2026},
  month        = dec,
  howpublished = {\url{https://github.com/raullenchai/open-research/tree/main/secp256k1-lhalf}}
}
```
