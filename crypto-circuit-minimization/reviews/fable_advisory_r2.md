# Fable Advisory — Round 2 Steering Memo

Based on the deltas you reported this hour; I have not re-run any of them.

## 1. Thesis and structure

**Thesis:** "The smallest known SHA-256 compression circuits over {AND, XOR, NOT}, with machine-checked universal equivalence." Records get beaten; a record that ships with a checkable proof becomes the reference netlist. Sell the pair, not the number.

**Venue:** ePrint now, then TCHES or IACR CiC. ToSC is a poor fit (no design or cryptanalysis content).

**Structure:**
1. Intro: MPC/ZK/FHE cost model, one results table, contributions.
2. Baselines, re-measured by *your* counter on the published files (NIST 2020, Bristol Fashion, Goldfeder).
3. Techniques: complemented-T1 identity, CSA zero-LSB rail with K_t folding, round-63 output fusion. Each gets an ablation row showing ANDs saved.
4. Per-component AND budget versus the structural floor.
5. Formal equivalence: reference model, lemma decomposition, composition argument, certificates.
6. Secondary results: Ascon-p12 and Keccak-f proofs, AES selector 174 G / GD 23, multipliers. Two pages maximum.
7. Artifact and limitations.

## 2. Top 3 gaps for the next two hours

**Gap 1 — The baseline is not like-for-like yet.** You compare Goldfeder's 22,272 against both the fixed-IV and the variable-IV circuit. It can only be one interface. Pin down which, from the paper and the file. If it is variable-IV, your headline margin is **2 AND**, which a reviewer will call noise and a competitor will erase in a day. Lead with whichever comparison is same-interface and large (−362 vs NIST, −303 vs Bristol are safe), and state the Goldfeder gap exactly as it is.

**Gap 2 — The proof's trust chain.** "17,792 UNSAT lemmas" is not yet "universally equivalent" to a sceptic. You need:
- a reference derived from FIPS 180-4, not from another optimised circuit, and tested against NIST vectors;
- a written argument that the lemmas compose into the full miter (cut-point soundness, no assumed-but-unproved cuts);
- DRAT/LRAT certificates checked by an independent checker, with hashes in the repo;
- the fixed-IV proofs finished before any number enters the abstract.

**Gap 3 — Why can't someone shave 50 more ANDs tomorrow?** Give the floor accounting: 31 AND per mod-2^32 adder, 32 per Ch and Maj, times the adder count per round and schedule step. Show the residual between that floor and 21,899/22,270 and explain it. Also report **AND-depth**; MPC and FHE reviewers will ask, and a count record at worse depth must be labelled as such.

## 3. Cut or demote

**PolyMult AND claims are a strawman.** Find–Peralta optimised gates and depth, not ANDs. Multiplicative-complexity constructions (Montgomery: M(3)=6, M(6)=17, so M(18) ≤ 102) are far below your 162 and 157. Check Cenk–Hasan tables before claiming anything. What remains for n=19 is −3 G at **+2 depth**: a different trade-off point, not a dominating record. Present it that way or drop it. Do not spend the M4 Pro on n=20 for the paper.

## 4. Draft `paper/main.tex` now?

Yes, in parallel. Rules:
- Every number comes from one generated `results.tex` macro file emitted by `verify_all_records.py`. No hand-typed counts.
- Write sections 2–5 first. They do not depend on pending compute.
- Abstract and title last, after Gap 1 is resolved and fixed-IV proofs land.
