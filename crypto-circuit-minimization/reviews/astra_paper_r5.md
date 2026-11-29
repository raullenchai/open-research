**ePrint/arXiv: 9.4/10 — CONDITIONAL-GO** (Round 4: 9.3). Ready with the disclosed trust boundary; verify public access to the exact release before submission.
**TCHES/CiC: 7.8/10 — NO-GO for final submission** (Round 4: 7.5). The stronger comparator helps, but reproducibility gaps and limited attribution of the new mechanisms remain.

Audited HEAD `51f17a8`; the annotated v6 tag resolves correctly. All **156 manifest entries match**. Source checks pass, including 30 resolved citations. This was a source/certificate audit with fresh recounts and vector checks, **not a fresh SAT/DRAT/ROBDD replay**.

- **Fixed IV verified:** **21,776 AND / 111,208 G**, AD 1,604, D 5,104; 67,118 XOR + 22,220 XNOR + 94 NOT. Fresh 18-case reference check passes.
- **Variable IV verified:** **22,246 AND / 114,376 G**, AD 1,607, D 5,165; 70,077 XOR + 21,976 XNOR + 77 NOT. Fresh 18-case reference check passes.
- Both artifact and decompressed-certificate hashes match evidence. Fixed has **151/151 batches, 19,255 obligations**; variable has **155/155, 19,776**. Every batch records UNSAT, exit 20, DRAT checked and CNF audited; zero rejected cuts.
- **Raw NIST:** 22,385−21,776 = **609**; 22,632−22,246 = **386**. Total-gate reductions **4,674 / 3,911** also reconcile.
- **XAG-hashed NIST:** 22,296−21,776 = **520**; 22,573−22,246 = **327**.
- **CCS 2017:** 22,272−22,246 = **26**; fixed IV is numerically 496 below. These are threshold comparisons, not verified same-interface records. The manuscript correctly preserves that qualification. [Original Table 4](https://acmccs.github.io/papers/p229-campanelliA.pdf)

**Table 6 resubstitution rows reconcile exactly** with JSON and generated macros:

| Input | Original → hashed → final AND | Final AND+XOR nodes | Depth |
|---|---:|---:|---:|
| NIST fixed | 22,385 → 22,296 → 22,296 | 109,507 | 5,327 |
| v4 fixed | 21,776 → 21,776 → 21,776 | 108,535 | 5,095 |
| NIST variable | 22,632 → 22,573 → 22,573 | 112,362 | 5,395 |
| v4 variable | 22,246 → 22,246 → 22,246 | 111,741 | 5,165 |

XOR reductions **3,879 / 2,579 / 3,877 / 2,558** match. These node counts exclude complement-edge costs and are correctly distinguished from physical gates.

Exact author block: **Raullen Chai Xinxin Fan**, **MachineFi Labs**, **`{raullen, xinxin}@machinefi.com`**. `Anonymous` is gone.

**Remaining gaps and qualifications:**

- Variable-IV checker **`e53ec508…c25f6b` is missing**; fixed-IV packaged checker **`06d07bd1…07e1ed` matches**. Both new certificates explicitly have `independent_replay=false`; nine retained certificates record replay.
- Complete CNF/DRAT/log bundles and independent ROBDD verification remain absent. The deep-corruption witness/trace gap from Round 4 remains. DRAT validates strengthened miters, not the trusted arithmetic lemmas.
- Resubstitution JSON records successful simulation, but lacks a pinned tool revision, executable driver, seeds, output netlists and logs substantiating the configuration. This improves comparator coverage, not reproducibility.
- The packaged generator does not expose the five v4 mechanisms as a reproducible build path. Historical ablation cannot attribute their individual gains; the paper correctly admits this.
- The certificates substantiate runtimes **531.3/540.5 seconds**, but do not record the asserted **M3 Ultra** platform. Add environment provenance.
- No requested numerical contradiction found. Public release accessibility remains unverified: my fetch failed, which does not establish that it is unavailable.

**Single v7 bet: jointly optimize per-round additive offsets of shared \(T_1\), generalizing v4’s −1 shift.**

Represent \(U_t=T_1-\delta_t\), then jointly synthesize \(e'=d+U_t+\delta_t\) and \(a'=U_t+\Sigma_0(a)+\mathrm{Maj}(a,b,c)+\delta_t\). Search a bounded menu of sparse signed offsets, folding compensation into known-zero carry rails and constant operands. Score the **combined live cone of both consumers**, including sharing and exported polarity costs; retain the existing choice whenever no improvement survives export.

This directly extends a demonstrated mechanism and offers independent per-round jobs for the remote Macs. One net AND saved in 30–64 rounds would meet much of the target; **30–100+ is a hypothesis, not a forecast**. Certify every winning full circuit.

**There is no evidence that these circuits are within 1% of an algebraic floor.** Local one-AND carry costs do not establish an additive lower bound for shared, multiple-output arithmetic. Run one bounded offset experiment; do not delay the preprint for open-ended search.
