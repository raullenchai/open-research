**ePrint/arXiv readiness: 8/10 — CONDITIONAL-GO today, after the release corrections below. Do not upload the unchanged package.**  
**TCHES/CiC readiness: 6/10 — NO-GO as a final journal submission.** The correctness evidence has materially improved; the incremental contribution and competitive evaluation remain modest.

I withdraw Round-1’s hold on the four headline fixed-IV certification claims. This is now a defensible preprint, within the explicitly disclosed checker trust model.

**Audit of v3 fixes**

Reviewed commit `54cbeaf`, the requested files, generated tables, underlying certificates, checker changes and Round-1 findings. Read-only validation passed; a fresh standalone audit passed **76/76 records**, with zero failures. This was **not** an independent SAT/BDD proof replay.

| Fixed-IV artifact | UNSAT / total | Cut rejections | Recorded status |
|---|---:|---:|---|
| 21,899 AND | 17,429/17,429 | 0 | UNIVERSALLY_EQUIVALENT |
| 22,366 AND | 17,459/17,459 | 0 | UNIVERSALLY_EQUIVALENT |
| 21,942 AND | 17,461/17,461 | 0 | UNIVERSALLY_EQUIVALENT |
| 111,357 gates; 21,961 AND | 17,461/17,461 | 0 | UNIVERSALLY_EQUIVALENT |

Artifact and certificate hashes reconcile. Symmetric-frontier expansion is present in the checker. The **21,943-AND / 111,216-gate** variant remains correctly labeled **INCOMPLETE at `y133`**; vector success does not resolve that failure.

- **Numbers and tables:** Generated `metrics.tex` reproduces exactly. All 18 ablation rows, gate-type/component sums, proof-table counts and 13 supporting rows reconcile with their source records. Savings **43/47 AND**, costs **+360/+382 gates**, and **+29/+38 depth** are correct. Both strict-dominator vectors improve every NIST coordinate. Variable-IV and permutation proof counts also reconcile.
- **Round-1 repairs:** Baseline attribution, fusion-policy confounding, Bristol depth, XNOR accounting, strict-point certification, core masks/basis, and corpus-limited claims are substantially addressed. The algebraic identities and degree-two exhaustive verification argument remain sound.
- **Negative controls:** `evidence.json` records **3/3 SAT with verified full-circuit counterexamples**. However, only the SHA control’s underlying report is packaged; I could not locate the Ascon/Keccak reports corresponding to their listed hashes. Those two successes are recorded assertions here, not independently auditable packaged controls.
- **Trust metadata discrepancy:** All four new fixed-IV `proof_trust` strings omit the essential **exact ROBDD** dependency, unlike the variable-IV entries. Correct these through a provenance-preserving annotation. `fixed6_status: INCOMPLETE` describes the collection, not each artifact; make that scope explicit. Archived Python version remains unrecorded; independent replay remains false.
- **Supporting-result omission:** The **111/560/13 polynomial** claim is backed by `master_verification.json` and the fresh audit, but omitted from `evidence.json` and the supporting table. Include it consistently.
- **Presentation:** The certified **111,357-gate** point is missing from the main metric comparison table. Add `(21,961, 1,604, 111,357, 5,024)`. Label Table 1’s fixed gate-objective column “vectors only.” Replace “minimum-gate” with “lowest-gate certified artifact in this snapshot.”
- **Citations:** All 25 citation keys resolve. [Bristol](https://nigelsmart.github.io/MPC-Circuits/) and [CCS Table 4](https://acmccs.github.io/papers/p229-campanelliA.pdf) support the documentary figures and disclosed total-count caveat. Add the missing [Brent–Kung citation](https://maths-people.anu.edu.au/brent/pub/pub060.html). Correct SP 800-232’s author order to **Turan, McKay, Chang, Kang, Kelsey**, following [NIST’s prescribed citation](https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.800-232.pdf). Not every bibliographic field could be independently retrieved.
- **Notation/polish:** Close the quotation after “non-dominated within the audited corpus”; explicitly define \(M(n)\) as the nonlinear multiplication count; fill `\author{}`. The public artifact deposit and complete CNF/log bundle remain outstanding, as the manuscript admits.

**Top three final actions**

1. **Required before ePrint/arXiv:** Reconcile the metadata/table omissions above, package the two missing control reports or qualify their availability, add authors/citation corrections, rebuild the PDF, and provide a stable public artifact link. Keep the incomplete proof-bundle disclosure if CNFs/logs remain unavailable.
2. **Journal priority; optional before preprint:** Independently replay the arithmetic obligations and check DRAT/LRAT traces. **DRAT checking of strengthened miters alone does not validate the BDD lemmas.** Pin checker, solver and runtime versions per run.
3. **Journal priority; optional before preprint:** Run reproducible ABC/mockturtle controls with matched interfaces, normalized gate accounting and comparable budgets; add prefix/fusion-policy controls. Without these, the paper demonstrates careful engineering but weakly establishes advantage over existing synthesis.

Fixing `y133` and submitting a NIST repository PR are worthwhile follow-ups, **not preprint prerequisites**. Neither substitutes for independent validation or stronger competitive evidence.
