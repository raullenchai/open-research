# Astra — Round-2 steering memo

27 November 2026. Evidence: your supplied, verified hourly deltas and local R1 review. This checkout lacks the v3 report/checker; I have not independently rerun the new proofs.

**Verdict: draft `paper/main.tex` now; submission remains conditional.** Lead with SHA-256 v3’s algebraic construction and universal equivalence, then non-dominated AES A35/AD3/selector and GF(2^8)/PolyMult n18–19. Put Keccak/Ascon proof coverage in a short section or appendix. Cutting dominated AES, MixColumns priority claims, and SM4-111 materially improves credibility. This supports a focused methods/results preprint, not yet a CHES/ToSC/CRYPTO acceptance case.

SHA’s fixed-IV 21,899-AND and variable-IV 22,270-AND results are separate interfaces; min-Gates winners are separate artifacts. The variable-IV two-AND margin over Goldfeder is fragile: lead with the construction and broader savings, not that margin. Selector 174G/GD23 is a clean matched-depth improvement. PolyMult n19 157A/495G/D10 trades depth against 214A/498G/D8; it does not dominate. Two unchanged alternating rounds establish observed convergence only.

**Three submission vulnerabilities—close within two hours or narrow the claims:**

1. **Proof soundness and release binding.** Finish fixed-IV proofs. Audit that the 17,792 local UNSAT obligations compose into the complete standard compression function: cutpoint correspondence, exhaustive coverage, constants, bit order, feed-forward, and output polarity. Unconstrained cutpoints or justified invariants must prevent circular assumptions. Bind circuit/reference/checker versions, metrics, logs, SAT certificates and independently replayable ROBDD checks to hashes. Lemma counts alone are not proof certificates; require mutation-negative controls. State precisely which artifacts have universal proofs.

2. **Comparator normalization and priority.** Recount actual Goldfeder, Bristol, and NIST artifacts under identical interfaces and gate conventions; never compare specialized fixed-IV against arbitrary-IV as equal functions. Audit constants, XNOR/NOT, fan-in, and depth. For AES, compare across A/AD bounds rather than equality buckets, including Maximov–Ekdahl. For multipliers, pin field polynomial/basis or unreduced polynomial output semantics and include conversion costs. Until complete, say “improves specified baselines,” not “global record.”

3. **Method novelty and reproducibility.** Attribute complemented arithmetic, CSA constant folding, fusion, and resynthesis. Produce SHA ablations disabling each innovation with identical remaining settings, reporting A/G/AD/GD. Explain the zero-LSB invariant and derive the complemented-T1 identity. Package a clean regeneration/check recipe. Lower-bound UNKNOWN establishes nothing beyond the existing upper bounds; application speedups require measurements.

**Dispatch now (two-hour wall-clock envelope):**

- **M3 Ultra, 24 workers:** prioritize unfinished fixed-IV v3 min-AND/min-Gates proofs, then v2. Afterward replay released variable-IV/permutation certificates independently and run composition/negative-control audits. Reserve the final 30 minutes for frozen-artifact verification; pause AES polishing.
- **M4 Pro, 12 workers:** cap remaining n20 search at 20 minutes; accept only exactly verified improvements. Then run the three SHA ablations and full-method control sequentially, with matched optimization budgets; regenerate multiplier algebraic checks and normalized comparator tables. Stop searching before release freeze. Defer hard lower-bound probes and further converged-frontier polishing.
