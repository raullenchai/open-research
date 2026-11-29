# Reed--Solomon Proximity Gaps — Companion Repository

Manuscripts, Lean 4 formalization, and Python verification scripts for two
papers by Raullen Chai and Xinxin Fan (IoTeX Network):

> **Paper 1 — FRI Soundness Above the Johnson Bound via Threshold Halving.**
> Cryptology ePrint Archive, Paper [2026/858](https://eprint.iacr.org/2026/858), 2026.
> Self-contained materials in [`paper1/`](paper1/).
>
> **Paper 2 — Action-Orbit FRI Soundness above Johnson:
> Universal $K$-Bounds at Ethereum-Deployed Reed--Solomon Parameters.**
> Cryptology ePrint Archive, Paper [2026/861](https://eprint.iacr.org/2026/861), 2026.
> Self-contained materials in [`paper2/`](paper2/).

These papers study Reed--Solomon proximity gaps and FRI soundness above the
Johnson bound. Their proved results, conditional extensions, and formalization
coverage are distinguished below.

The permanent [standalone repository](https://github.com/iotexproject/rs-proximity-gaps)
is the repository cited in the original May 2026 ePrint PDFs. This
`open-research` edition hosts the **November 2026 (v2)** manuscripts
(`paper1/main.tex`, `paper1/paper.pdf`, `paper2/main.tex`, `paper2/paper.pdf`),
fixes the swapped ePrint IDs, adds calibrated scope notes, and includes two
fast exact-arithmetic verification scripts (`better_codes_benchmark.py` and
`layer1_algebraic_cert.py`).

## Scope & Honest Status

**Paper 1 (ePrint 2026/858, v2).** Under the paper's hypotheses, RVW13 threshold
halving gives the unconditional soundness bound
$nR/|F| + (1 - \delta/2)^q$ above Johnson. This entails approximately **2× query
overhead** relative to the conjectured zero-loss baseline; the halved-threshold
bound is immune to the open-zone counterexamples to that baseline. On the
`better.codes` spot-check metric ($t=128$, $\rho=1/2$), threshold halving spans
the open interval $(29.24, 53.12)$ bits (unique-decoding supremum
$128\log_2(4/3) \approx 53.12$ bits) across both `koalaIRS12` and `binary-irs`,
compared to Johnson ($64.00$ bits) and the `better.codes` `koalaIRS12`
machine-checked interval ($69.69$ lower to $116.13$ upper as of Nov 28, 2026;
reproducible via `paper1/scripts/better_codes_benchmark.py`).

The Lean 4 formalization has **0 `sorry` and 0 project axioms**, and is a
partial formalization rather than an end-to-end protocol-level proof. It covers
**2/~22 paper-labelled theorems** through stronger abstract statements
(`ca_halved`, `ca_equal_threshold`), plus building-block helpers for
**~12/~22** labels. See the [exact per-theorem status board](paper1/lean/STATUS.md)
for coverage, missing concrete instances, and protocol-level gaps.

**Paper 2 (ePrint 2026/861): Three-Layer Status.**

1. **Layer 1 — unconditional & rigorous:** at rate 1/4, proves $K \le 10$ for
   3-position-sparse pencils, $K_4 \le 12$ for 4-position-sparse pencils, and
   $K_3 \le 9$ for 3-monomial pencils, universally in $n_0$ under the paper's
   stated hypotheses.
2. **Layer 2 — conditional on Conjecture Q1:** the supporting results are
   rigorous at $d \in \{4,8,12\}$ and empirical at
   $d \in \{16,32,64\}$. The empirical cases do not establish the conjecture.
3. **Layer 3 — open:** general $f$ at rate 1/4 remains unresolved. Thus the
   **80.4 KiB / 2× STARK proof-size projection in ABF §6.3 is conditional on
   closing Layers 2–3**, not an unconditional general-$f$ deployment bound.

Python scripts provide finite checks and exploratory evidence within their
stated parameter ranges; successful runs do not prove the open layers.

### Audit & Errata Note (Nov 2026)

An independent dual-model technical audit (Nov 2026) identified several substantive
errata in the archived May/Nov 2026 manuscripts that should be kept in mind when
reading these PDFs:

- **Paper 1 (`2026/858`)**: By monotonicity of Hamming distance, any $\delta$-far
  word ($\delta > \delta_J$) is also $\delta_J$-far, so BCIKS/BCHKS already gives
  $O(nR)/|F| + (1 - \delta_J)^q$ (`64.00` bits at $\rho = 1/2, t = 128$), which
  strictly dominates the threshold-halved query term $(1 - \delta/2)^q$ (`(29.24, 53.12)`
  bits). In addition, `thm:birthday-expected` requires a stronger negative-dependence
  argument than pairwise covariance alone, and `thm:mtrue-2c` contains a max/min
  inversion and an arithmetic typo (`210` vs. `6006`).
- **Paper 2 (`2026/861`)**: The written support-based statement of the universal
  $K \le 10$ theorem admits an explicit counterexample ($f(X) = X^{16} + X^{20} + X^{21}$
  over $\mathbb{F}_{97}$ at $(n_0, k_0) = (32, 8)$, folding to the excluded $(4,5)$
  boundary pencil with $K(f) = 97 > 10$), and the rate-$1/2$ theorems conflate
  Hamming distance with agreement count. The unconditionally established results
  are the Action–Orbit symmetry (`Thm 2.1`), the $(k, 2k)$ family classification,
  and the finite-panel exact-arithmetic checks (`layer1_algebraic_cert.py`).
- **Bibliography errata**: In the archived PDFs, `[DiamondGruen]` should point to
  ePrint `2025/2010` (not `2025/2078`), `[BBHR]` to `ECCC TR17-134` (not
  `ePrint 2017/134`), `[FRIBinius]` to `ePrint 2024/504`, `[CritesStewart2025]` to
  E. Crites and A. Stewart, and `[BGKTTW]` to `LNCS 14439` (P. R. Tiwari).

Active research has moved on to machine-checked characteristic-2 list-decoding
bounds on `better.codes` (`binary-irs`).

## 2026 Context

Subsequent developments include the [better.codes Proximity Prize](https://better.codes/)
and its ArkLib Lean 4 benchmarks for machine-checked soundness and attack bounds.
Krachun–Kazanin–Haböck's [2026/782](https://eprint.iacr.org/2026/782) gives
near-capacity counterexamples to conjectured proximity gaps, while
Chiesa–Weissenberg–Yogev–Zheng's [2026/2863](https://eprint.iacr.org/2026/2863)
studies affine combiners.
These developments provide context for the distinctions above; this edition
does not claim that they close Paper 2's open layers or complete Paper 1's
formalization.

## Repository Layout

The repository is organized **per paper**: each paper directory is
self-contained.

```
rs-proximity-gaps/
  paper1/
    paper.pdf                  Paper 1 manuscript
    PROOF_CHAIN.md             Step-by-step trace of Paper 1's main theorem
    lean/                      Lean 4 + Mathlib formalization
      STATUS.md                Per-theorem status board (paper label ↔ Lean identifier)
      FRISoundness/            Named theorems (zero `sorry`, zero project-level axioms)
      lakefile.toml, lean-toolchain
    scripts/                   Python checks and plotting utilities
      CAVEATS.md               Methodology caveats from a public-facing audit
      deployment_params.py     Deployment parameter table generator
      proximity_gap_diagram.py Proximity-gap figure
      ca-bound/                Half- and equal-threshold CA
      fri-coupling/            FRI even/odd coupling and proximity gap
      op1-barrier/             Equal-threshold CA equals C(n,w)/|F|
      op2-obstruction/         M_max >= 2 at FRI parameters
      list-size/               Moments and pairwise / k-wise independence
      char2-circle/            Characteristic-2 / circle-FRI extensions
      cs-construction/         Crites--Stewart construction sweep
      archive/                 Earlier exploratory scripts
    outputs/                   Saved script outputs (mirrors scripts/)

  paper2/
    paper.pdf                  Paper 2 manuscript
    scripts/
      CAVEATS.md               Caveats for the deployment-scale spot checks
      deployment-l3/           Paper 2 L3 / boundary-lift / GS m=2 list-decode

  LICENSE                      Apache 2.0
```

---

## Quick start

Run commands from this directory unless indicated otherwise.

**Build the Lean formalization** (Paper 1; optional, separate from the lightweight checks):

```bash
(
  cd paper1/lean
  lake exe cache get   # download the pinned Mathlib cache
  lake build           # builds the partial formalization described above
)
```

**Run fast verification scripts** (Python standard library, `< 1s`):

```bash
python3 -B paper1/scripts/better_codes_benchmark.py
python3 -B paper1/scripts/deployment_params.py
python3 -B paper2/scripts/layer1_algebraic_cert.py
python3 -B paper2/scripts/deployment-l3/issue419_action_orbit_check.py
```

**Regenerate Paper 1's deployment-parameter table or proximity-gap figure**:

```bash
python3 paper1/scripts/deployment_params.py
# Optional flags: --latex --per-round-max
python3 paper1/scripts/proximity_gap_diagram.py
```

The figure script requires NumPy and Matplotlib and writes PNG/PDF files to
`paper1/outputs/`. The verification scripts above use only the Python standard
library (`deployment_params.py` and `issue419_action_orbit_check.py` complete in
under a second; `op1_scaling.py` runs a longer finite-field scaling sweep).

Per-script docstrings document what each script computes; methodology
caveats live in each paper's `scripts/CAVEATS.md`. Saved outputs (where
pre-computed) mirror the scripts layout under `paper1/outputs/`; redirect
stdout to refresh, e.g.
`python3 .../op1_scaling.py > paper1/outputs/op1-barrier/op1_scaling.output.txt`.

This edition omits the standalone repository's GitHub Actions configuration.

---

## Citation

```bibtex
@misc{ChaiFan2026FRI,
  author = {Chai, Raullen and Fan, Xinxin},
  title  = {{FRI} Soundness Above the {J}ohnson Bound via Threshold Halving},
  year   = {2026},
  howpublished = {Cryptology ePrint Archive, Paper 2026/858},
  url    = {https://eprint.iacr.org/2026/858},
  note   = {Companion repository: \url{https://github.com/iotexproject/rs-proximity-gaps}}
}

@misc{ChaiFan2026ActionOrbit,
  author = {Chai, Raullen and Fan, Xinxin},
  title  = {Action-Orbit {FRI} Soundness above {J}ohnson:
            Universal $K$-Bounds at Ethereum-Deployed {R}eed--{S}olomon Parameters},
  year   = {2026},
  howpublished = {Cryptology ePrint Archive, Paper 2026/861},
  url    = {https://eprint.iacr.org/2026/861},
  note   = {Companion repository: \url{https://github.com/iotexproject/rs-proximity-gaps}}
}
```

---

## License

[Apache License 2.0](LICENSE).
