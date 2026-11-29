# Fable Paper Review — Round 1

Scope: `paper/main.tex`, `metrics.tex`, `refs.bib`, `ablation.json` (fixed-IV rows read in full; variable-IV rows checked through `metrics.tex`). Arithmetic rechecked by hand; no code was run.

## 1. Readiness

**Do not post as-is.** The title promises machine-checked universal equivalence, but the first number in the abstract (21,899, fixed IV) is `INCOMPLETE`. Worse, the reports end at exact-BDD *mismatches*, not timeouts. An unexplained mismatch is a red flag, not a pending item. My guess (unverified): fixed-IV constant propagation creates equalities that hold only on reachable cut values, which your free-cut model rejects by design.

**After the flip to `UNIVERSALLY_EQUIVALENT`:** ePrint/arXiv-ready once edits 1–3 land. TCHES/CiC still need edits 4–5, and a 0.2% AND gain is thin for TCHES.

## 2. Technical audit

**Proposition 1: airtight, but trivial and under-scoped.**
- The algebra is correct: ¬x ≡ −1−x, so −4+3 = −1.
- It is n-fold two's complement; state it for n operands with constant (n−1)−K.
- It does not cover what the compiler runs (`negated-fold-h`, `negated-presum`, `negated-rail-k`), nor how ¬T1 is consumed by both `a'` and `e'`.
- The mechanism of the saving is never stated. K ↦ 3−K flips parity, and §2.2 says parity is what matters, yet the two are never connected.

**§2.2 count:** max(0, 30−j) and 30−ν₂(K) both check out.

**Ablation: arithmetically clean, misleading in framing.**
- All 18 rows satisfy G = A+X+XN+N; the Table 1 column sums to 21,899; the Bristol and CCS deltas are right.
- **Main overclaim.** The abstract credits the three transformations. Against NIST, the *baseline* supplies 443 of 486 fixed-IV ANDs (91%) and 315 of 362 variable-IV ANDs (87%). The three add 43 and 47 (about 0.2%) and cost +360 and +382 gates. Every total-gate gain over NIST is baseline; the innovations make G worse.
- **Fusion is nearly a no-op:** 0 ANDs (fixed), 1 AND (variable), 12 and 2 gates. The conclusion's "distinct total-gate tradeoffs" is 0.01%. The policy also differs by interface (`last-e` vs `last`), which looks post hoc.
- AND savings are *exactly* additive (18+25+0 = 43; 19+27+1 = 47). The text says only "should not be assumed additive"; report the fact.
- This is a *menu* ablation: each factor adds candidates to a per-round greedy selector. Say so.
- The baseline's "T2 + T1 fused adders" label collides with "fusion".

**Other gaps, §1–5.**
- The CCS margin is 2 ANDs against an unpinned netlist; the baseline (22,317) loses to CCS. Too fragile for an abstract.
- The strict-improvement circuits appear in the abstract and Table 3 but not in Table 4 or the ablation. "Partial-prefix arithmetic" is never defined.
- "Dominating multiplier points" names no baseline. The Keccak and Ascon AND counts are the trivial 24×1600 and 12×320.
- Missing citations: Bryant (ROBDD), Tseitin, Kuehlmann–Krohm and ABC (cutpoint CEC), free-XOR, and Testa–Soeken et al. (DAC 2019, XAG multiplicative-complexity rewriting). The last matters most: a peer running mockturtle or ABC on your netlist may beat 43 ANDs in an afternoon.
- The 17,792 lemmas equal 556×32; say they are per reference bit.

## 3. Top 5 edits to `main.tex`

1. **Abstract and §2.4: honest attribution.** Add the chain NIST → baseline → +complement → +rail → +fusion (22,385 → 21,942 → 21,899), with the gate cost. Demote fusion to a remark.
2. **Lead with variable IV.** Reorder the abstract, add a root-cause paragraph for the BDD mismatch, and add the strict-improvement circuits to Table 4 or mark them vector-only.
3. **Rewrite §2.1–2.2.** Generalize Proposition 1 to the implemented variants. Add a per-round table of ν₂(K_t), ν₂(3−K_t), predicted versus exported ANDs, and a histogram of `round_choices`.
4. **Add a synthesis baseline.** Run mockturtle or ABC on the NIST circuit and on yours. Add the missing citations. Pin the CCS netlist or move it out of the abstract.
5. **Harden trust and trim.** Check Kissat's DRAT/LRAT output, replay the SHA lemmas in a second BDD engine, and publish the artifact with hashes. Move §4 to an appendix and cut the abstract to about 150 words.
