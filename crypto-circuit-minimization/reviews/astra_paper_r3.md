**ePrint / arXiv: 9/10 — CONDITIONAL-GO for upload TODAY.** Aside from the author name, confirm that the cited public repository actually exposes v4’s artifacts. I could not verify public availability; R2’s release requirement therefore remains unclosed.
**TCHES / CiC: 7/10 — NO-GO as a final journal submission.** Stronger matched synthesis comparisons and reproducibility evidence remain necessary.

Audited commit `5a7a7b3` against R2. Fresh read-only validation passed **76/76 records, 2/2 baselines**, source checks, and exact regeneration of `metrics.tex`. This audit did **not** rerun SAT/DRAT/ROBDD certification.

| R2 checklist item | Final finding |
|---|---|
| **21,899 / 22,270 independent DRAT replay** | **Resolved at certificate level:** 17,429/17,792 obligations; 137/139 DRAT-checked batches; zero rejected cuts. Certificates and evidence agree on Python 3.9.6 and checker/DRAT hashes. |
| **Exact packaged checker hash** | **Matches actual source bytes:** `64e1acf8f3112adb1112f2e237e7b7fc6ed92659862e8b8bc15fa543e3cdd953`. |
| **Four packaged negative controls** | **All four reports exist and hashes match.** SHA, Ascon and Keccak report SAT and verified counterexamples; deep SHA reports `DETECTED_BDD_MISMATCH` at `t56162`, line 56,170. Caveat below. |
| **ROBDD `proof_trust` attribution** | **Resolved.** Relevant SHA entries identify ROBDD dependence; manuscript correctly distinguishes DRAT checking from independent validation of arithmetic lemmas. |
| **Historical provenance** | **Resolved disclosure:** `fixed6_status` is explicitly collection-level; replay covers only the two headline artifacts; archived Python version remains honestly “not recorded.” |
| **Table 3: 111,357 G** | **Resolved:** `(A,AD,G,D)=(21,961,1,604,111,357,5,024)`. Snapshot-limited certification wording is present. |
| **Table 5: poly19 111/560/13** | **Resolved:** evidence and generated table contain `(111,1,560,13)`; supporting verification passes. |
| **Table 6: UC Berkeley ABC 1.01** | **Numerically resolved:** all four inputs and both mappings reconcile with the hashed report. This is a limited AIG-flow control, not closure of R2’s competitive-evaluation agenda. |
| **Citations** | **R2 corrections resolved:** Brent–Kung added; SP 800-232 order follows the PDF’s prescribed citation. All **28** cited keys resolve. [Brent](https://maths-people.anu.edu.au/brent/pub/pub060.html), [NIST](https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.800-232.pdf). |
| **Notation / presentation** | **Resolved:** quotation closed, \(M(n)\) defined, Table 1 says “vectors only,” and certified-minimum language is snapshot-scoped. Saved build log has no flagged errors, undefined references or overflow. |

**Remaining discrepancies / limitations:**

- The deep `t56162` report contains only a summarized mismatch and `full_circuit_counterexample_verified: true`; it omits the actual input/output witness and detailed ROBDD trace. **Report packaging is resolved; independently auditable counterexample evidence is incomplete.**
- ABC’s JSON contains results, but lacks executable hash, exact genlibs, mapped netlists and logs. Strong reproducibility and XAG-native/prefix-policy comparisons remain journal work.
- Full CNF/proof/log bundles and independent ROBDD validation remain outstanding and explicitly disclosed. The 111,216-G artifact correctly remains `INCOMPLETE` at `y133`; this is **not a preprint blocker**.
- Public v4 availability is **unverified**, not proven absent. Confirm that release before upload.

**No new numerical contradiction found. “Every R2 item cleanly resolved” would nevertheless overstate the release and independent-audit evidence.**
