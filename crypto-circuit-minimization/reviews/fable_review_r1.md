# Referee Report R1 — "Cryptographic Circuit Minimization: verified circuits across nine primitive families"

**Reviewer stance:** hostile-but-fair PC member, CHES / ToSC / CRYPTO.
**Material reviewed:** `README.md`, `RESULTS_SUMMARY.md`, `SOTA_BENCHMARK.md`, `verify_all_records.py`, `circuits/` (87 files), skim of `src/`.
**Date:** 2026-11-27.

**Literature caveat (read this first).** I had no network access and no `usnistgov/Circuits` checkout. Every external number below is from memory and is marked **[verify]**. Archive metrics are taken from the filenames embedded in `BASELINE_PATHS`, not recomputed. Everything about *your* circuits was recomputed.

---

## 0. What I actually ran

| Check | Result |
|---|---|
| `python3 -B verify_all_records.py` (standalone) | PASS, 85 records + 2 baselines, 0 failures, 6 s |
| Dead-gate scan of all 85 records | 0 dead gates in any record |
| Is `Square+AES+Mugi` really AES MixColumns? Independent `xtime` model, 200 random columns, 4 bit/byte orderings | Both circuits (88 XOR/D5, 97 XOR/D3) match MixColumns with LSB-first bits and natural byte order |
| Keccak-f[1600], both variants and the baseline: 2,048 random states + 75 single-bit states | PASS |
| Ascon-p12, optimized and baseline: 2,048 random states + 15 single-bit states | PASS |
| SHA-256, all 8 circuits: 2,048 random blocks (random IVs for variable) + 8 all-0/all-1/0x80/0x7f stress cases | PASS |
| Cross-category Pareto dominance of Tracks 1–3 against all archive filenames for the same function | **8 of 20 project circuits are dominated by circuits already in the archive** (§2, F1) |

The artifacts are functionally what they claim to be. The engineering of the verifier is the best thing in the repository. The problem is not correctness. The problem is that most of the claims are not results.

---

## 1. Overall verdict

**Reject as-is** at CHES, ToSC and CRYPTO. As an ePrint note plus a pull request to the NIST archive it is acceptable after the fixes in §4. A focused resubmission built on §3 is a credible **ToSC** paper.

Why:

1. **No thesis.** Nine tracks, 85 circuits, 34 distinct functions, zero lower bounds, no unifying technical idea beyond "we ran SAT windows on the archive". The text spends more words disclaiming results than stating them ("not claims of global optimality", "not a current literature survey", "category improvements"). A paper whose authors will not assert that anything is a record gets rejected in ten minutes.
2. **The baseline is a file dump, not the literature.** Almost every comparison is against `usnistgov/Circuits` (2010 GF multipliers, 2018 polynomial multipliers, 2021 linear maps) or against the authors' own naive translation (Keccak, Ascon). `SOTA_BENCHMARK.md` says of itself: "not a current, exhaustive literature survey". That sentence alone is a reject.
3. **The headline track is void.** All five forward-AES circuits, and three of seven inverse-AES circuits, are Pareto-dominated by circuits already sitting in the same archive (F1).
4. **Two whole tracks reduce to one 5-bit gadget each** (F2).
5. **Unit-cost gate counts in {AND, XOR, XNOR, NOT} with no technology mapping** is not a CHES contribution, and the "zero NOT / zero literal" metric is self-invented.
6. **The one result that might be a real record is buried under a disclaimer** (AES MixColumns 88 XOR / depth 5 and 97 XOR / depth 3). The authors did not check the literature, so they do not know what they have.

---

## 2. Fatal flaws and weaknesses

### F1. Tracks 1–2: the "(A, AD) category" framing manufactures improvements that do not exist

The claims are scoped to circuits with *exactly* the same AND count and AND depth. That slicing has no cryptographic or engineering meaning: a circuit with fewer ANDs at the same AND depth is strictly better for every application (masking, MPC, FHE, T-count). Compare across categories and the track collapses. Archive tuples are (A, AD, G, GD) from filenames.

| Project circuit | Dominated by archive circuit |
|---|---|
| fwd 47/3/170/26 (**README headline**) | 35/3/141/25 — fewer ANDs, fewer gates, less depth |
| fwd 47/3/172/21 | 35/3/147/20 |
| fwd 47/3/178/19 | 35/3/157/15 |
| fwd 46/3/185/25 | 35/3/141/25 |
| fwd 46/3/193/19 | 35/3/157/15 |
| inv 47/3/173/20 | 35/3/154/20 |
| inv 47/3/179/19 | 35/3/157/15 |
| inv 47/3/190/18 | 35/3/157/15 |

**Track 1 contributes nothing. Delete it.** The A47 half of Track 2 likewise. A reviewer with the archive open finds this in five minutes and stops trusting every other table.

What survives: the four inverse A35/AD3 points (142/29, 145/26, 146/24, 148/23) are non-dominated, and three of them dominate 3–4 archive circuits each. That is a real but small result: 7 gates (4.7%) at the cost of 3 levels, or 4 gates at equal depth.

Further problems here:

- The forward archive already holds 139 G at A35/AD3; your inverse reaches 142. Your own "Frobenius × scalar transport" says the inversion core is shared. Why can you not transport the 139-gate forward core to the inverse and beat 142? Either the method is weaker than described or the search has not converged. State which.
- No AD3 lower bound of any kind. Is 35 ANDs minimal at AND-depth 3? Unknown, and you do not try.
- The README ends with "The 27-AND AES question remains unresolved" and the ledger lists "fewer than 103 gates" and "fewer than 35 AND at AD3" as unmet targets. You are telling the committee that you missed every AES record that matters (min gates 103, min AND 32, min AND at AD3 35) and are publishing the consolation points.
- Depths of 26–29 for an S-box are unusable. The depth-16 Boyar–Peralta circuit (SEC 2012; Boyar–Matthews–Peralta, J. Cryptology 2013) has been the reference for 14 years. CHES readers will ask for area × delay in a real library and you have neither.
- Missing comparisons **[verify all]**: Boyar–Peralta SEC 2010 (113 gates, 32 AND); Boyar–Find–Peralta, "Small low-depth circuits for cryptographic applications", CCDS 2019; Reyhani-Masoleh–Taha–Ashmawy, TCHES 2018(2); Maximov–Ekdahl, TCHES 2019(4); Stoffelen FSE 2016; and the quantum line, where AND-depth-3 S-boxes are the whole point: Huang–Sun ASIACRYPT 2022, Liu–Preneel–Zhao–Wang ASIACRYPT 2023, Jang et al. ePrint 2022/683. If any of those has an AD3 circuit under 35 ANDs, or a 35-AND AD3 circuit with fewer gates, Track 2 is gone too.

### F2. Track 9 (Keccak / Ascon): a strawman baseline, and the whole result is one gadget

I decomposed the gate counts.

- **Keccak.** 176,640 = 24 × (3,200 + 320 × 13). The θ layer is the naive 3,200 XOR per round, untouched. The entire saving is a 13-gate χ row instead of 15, replicated 7,680 times, plus 86 ι NOTs folded into XNOR: 7,680 × 2 + 86 = 15,446, exactly the claimed "8.04%".
- **Ascon.** 20,864 = 12 × 640 (naive linear layer, untouched) + 768 × 17 + 128. The entire saving is a 17-gate S-box instead of the specification's 22-instruction sequence. The README's "cyclic-shift cancellation reduces diffusion overhead" is not visible in the totals; the linear layer costs exactly the naive 2 XOR per bit.
- **The baseline is one you wrote yourself,** with one NOT gate per χ bit (38,486 NOTs). Nobody implements χ that way. Lane complementing has been in the Keccak implementation overview (Bertoni, Daemen, Peeters, Van Assche) since 2011, and every cell library has AND-NOT/NOR cells and XNOR at XOR cost. In any real cost model the saving is approximately zero.
- **Prior art.** Stoffelen, "Optimizing S-box implementations for several criteria using SAT solvers", FSE 2016, treats the 5-bit Keccak and Ascon S-boxes. My recollection is that its bitslice gate counts are in exactly this range (13 and 17) **[verify — if so, Track 9 is a re-derivation of a ten-year-old table]**.
- **No optimality.** `src/ascon_keccak_opt.py:251` says "no 12-gate UNSAT proof has been established". This is a 5-input, 5-output function. Exact synthesis at k = 12 is a small SAT instance. Not having that proof is inexcusable.
- **Verification.** The shipped verifier checks Keccak on **two** input states, both nearly all-zero (first absorb block of `b''` and `b'abc'`), and Ascon on eight. I ran 2,123 and 2,063 and they pass, which you could have done at no cost. More to the point, each round has algebraic degree 2: you used exactly that argument in Track 7 to get a *proof*, then did not apply it here.

**Verdict on Track 9: delete, or shrink to one paragraph ("χ: 13 gates, 12 proved UNSAT") inside a different paper.**

### F3. Track 5 (linear maps): 2021 archive as the baseline, and you may not know what you have

- The comparison targets are the archive's own 2020–2021 heuristics (file labels `XZLBZ20`, `maximov`, `rs=`). Missing **[verify all numbers]**:
  - Kranz–Leander–Stoffelen–Wiemer, ToSC 2017(4): AES MixColumns 97.
  - Banik–Funabiki–Isobe, IWSEC 2019: 95.
  - Tan–Peyrin, TCHES 2020(1): 94.
  - Maximov, ePrint 2019/833: 92, depth 6.
  - Xiang–Zeng–Lin–Bao–Zhang, ToSC 2020(2): 92.
  - Lin–Xiang–Zeng–Zhang, ePrint 2021/1400: 91, depth 7.
  - Li–Sun–Li–Wei–Hu, ToSC 2019(1): depth 3 with 105.
  - Liu–Wang–Zhang–Wang–Sun, ToSC 2022(1): depth 3 with 103.
  - Shi–Feng–Xu, ToSC 2023/2024: depth 3 with about 102.
  - Baksi et al., Indocrypt 2021 (XOR3 cost model), and anything from 2024–2026.
  - Each of these papers also reports Khazad, Grøstl, Whirlpool, Twofish, Anubis and the KLSW/SKOP/LW matrices. Every row of your table needs its numbers.
- **If the frontier I remember (91 XOR general; 102–103 XOR at depth 3) still stands in 2026, then your AES MixColumns circuits — 88 XOR at depth 5 and 97 XOR at depth 3 — are the most important artifacts in the repository.** I confirmed both compute true AES MixColumns. You wrote "not a claim to improve the contemporary AES MixColumns frontier" over what may be a 3-XOR and a 5-XOR record on the most studied linear layer in symmetric cryptography. Either that disclaimer is false modesty or you never looked. Both are disqualifying, in opposite directions.
- Nine of thirteen XOR-count gains are 1–2 XORs on matrices of 86–445 XORs (0.2–1.2%). Without a lower bound or a convergence argument that is seed noise. KLSW17 4×4 "gains" (34/D12 vs 36/D8, 71/D11 vs 72/D7, 77/D7 vs 78/D5) trade 40–60% more depth for one or two XORs; nobody wants those.
- `target_matrices.json` is "extracted from the separate archive matrix files". That is circular: you prove equality to the archive's matrix, not to the cipher. I had to re-derive MixColumns myself. Derive every matrix from its specification in the verifier.
- State the cost model explicitly: g-XOR versus s-XOR (in-place), XOR2 only versus XOR3/XOR4. Mixing these is the standard error in this sub-literature and reviewers check for it first.

### F4. Track 4 (SM4 / Camellia / ARIA): a self-declared non-record, and a withdrawn ePrint as the state of the art

- **SM4 at 111 gates is three above the 108 you cite yourself.** You cannot publish a number worse than the one in your own related-work table. Beat it or drop it.
- The 108 figure is attributed to a **withdrawn** ePrint (2019/738) and an IJICS 2023 paper whose circuit you "did not reverify". A withdrawn preprint is not a baseline. Obtain the circuit, verify it, and say whether 108 is real, in the same gate basis.
- The archive has AES at 103 G (A32/AD7) and 104 G at **AD5**. Your Camellia/ARIA/SM4 at A32 are 107–111 G at **AD7**. All four S-boxes are affine-equivalent to inversion and "transport" is your stated method, so why is the AD5 topology not transported? An affine overhead of 4–8 gates and two extra AND levels over AES reads as an unfinished search.
- "There are no same-function NIST baselines" is not the same as "there is no prior work". Missing **[verify]**: Satoh–Morioka CHES 2003 (unified AES/Camellia); Martínez-Herrera et al. ISC 2013 (merged Camellia/SMS4/AES S-box); Abbasi–Afzal 2011 and Bai–Wu (compact SMS4 S-box); Saarinen ePrint 2020 (SM4 via Boyar–Peralta middle layer with new affine layers — the same idea as your transport); and the Grover resource-estimation papers for SM4, ARIA and Camellia from 2020–2025, which all publish AND counts and AND depths for these S-boxes.
- The A28/AD4–5 and A35/AD3 points have no comparison at all. A table with one column is not a result.

### F5. Track 8 (SHA-256): sampled correctness, wrong comparison set, 1–3% gains

- **Correctness is 18 test vectors on a 512- or 768-input function.** For a circuit produced by tens of thousands of local SAT rewrites, that is not acceptable at any venue. My 2,056-vector run passes, which still proves nothing. You say every window replacement "is checked for exact equivalence"; then ship the certificates or run a miter. The optimized circuit is a local rewrite of the NIST one, so combinational equivalence checking with internal cut-points (ABC `cec`/`&cec`, or a Kissat miter with DRAT) should close quickly. "We did not try" is the only explanation for its absence.
- **Baseline.** You compare only to the archive file. The circuits the MPC/ZK community actually uses are the Bristol-Fashion SHA-256 (22,573 AND, 135,073 gates **[verify]**) and Campanelli–Gennaro–Goldfeder–Nizzardo, CCS 2017, which I recall claims **22,272 AND** **[verify]**. If that figure is right and the interface matches, your variable-IV "Min A" of 22,317 is not a record. Also missing: Testa–Soeken–Amarù–De Micheli (DAC 2019, DATE 2020) on multiplicative-complexity reduction of exactly these benchmarks; Amy et al. SAC 2016 and Lee et al. 2023 for T-count/T-depth; ShallowCC (Büscher et al., ESORICS 2016) and Demmler et al. CCS 2015 for depth-minimized SHA-256, the only fair comparison for your AD 522–529 variants.
- **Magnitude.** −1.4% AND and −3.3% gates against one file. Structurally the AND count is 64 × (2 × 32 + 7 adders) + 48 × 3 adders + 8 adders at 31 ANDs per adder, about 22.7k, minus constant-propagation savings. Explain *where* your 300–700 ANDs come from (K-constant adders? fixed-IV propagation in the first rounds? Ch/Maj sharing?). Without that, it is a number.
- "Zero NOT" while keeping XNOR is cosmetic. Drop it as a metric.
- Fixed-IV and variable-IV are different functions. Presenting eight circuits as eight results is padding.

### F6. Tracks 6–7 (GF and polynomial multipliers): baselines from 2010 and 2018; the "min-AND" points are textbook Karatsuba and probably worse than the literature

- GF(2^8) with **27 ANDs = 3³**, three-level Karatsuba, standard in quantum-AES papers since about 2008. GF(2^7) with 22 = Montgomery's seven-term formula (IEEE TC 2005). GF(2^6) with 15 = the known bilinear rank (Barbulescu–Detrey–Estibals–Zimmermann, WAIFI 2012). None of these AND counts is new.
- Polynomial "min-AND" points: 81 = 3⁴, 102 = M(3)·M(6) = 6 × 17, 117 = M(4)·M(5) = 9 × 13. Pure composition of small formulas. Published tables are better: with M(8) ≤ 26 (Fan–Hasan 2007 **[verify]**) one level of Karatsuba already gives M(16) ≤ 78 < 81; Cenk–Özbudak (IEEE TC 2009, CRT-based) and Cenk–Hasan (JCEN 2015) are likely well below 102/111/117 for n = 18, 19, 20 **[verify]**. As AND-count claims these are below the state of the art. Present them as "low-AND points with small linear overhead" and tabulate the known bounds beside them, or delete them.
- Total-gate claims: n = 18 at 162/436/D8 does dominate the Find–Peralta point (195/454/8), fine. But you must compare against De Piccoli–Visconti–Rizzo, "Polynomial multiplication over binary finite fields: new upper bounds", JCEN 2020, which I believe improves Find–Peralta for many n **[verify]**, and Bernstein's CRYPTO 2009 tables. n = 19 and n = 20 save 1 and 5 gates while adding two levels: not publishable.
- GF(2^8) 36 A / 112 G / D6 dominating 48/117/6 is real against a 2010 file. Find a post-2010 comparison or say there is none and show the search that found none.

### F7. Track 3 (combined S-box): thin

Nine archive files; gains of 1–2 gates; the lowest-gate point (149/28) pays four levels to save two gates. No comparison with Canright CHES 2005, Ueno et al. CHES 2015, Reyhani-Masoleh et al. ARITH 2018 or Maximov–Ekdahl 2019, all of which give combined S-boxes with synthesis results. Appendix material at most.

### F8. Cross-cutting

1. **Cost model.** AND = XOR = XNOR = NOT = 1 is not area. In any standard-cell library XOR is roughly twice NAND, and NAND/NOR/AND-NOT absorb inversions at no cost. TCHES expects GE and ns in at least one open library (NanGate 45 / ASAP7 / SkyWater 130). "Not technology-mapped area" in the second sentence of the README concedes the point before the reviewer raises it.
2. **Zero lower bounds anywhere.** Not one UNSAT certificate is shipped. For the small instances (χ, Ascon S-box, 4×4 MDS over GF(16) at 34 XOR, depth-constrained MixColumns sub-blocks) exact or window-level bounds are feasible. An all-upper-bound paper in 2026 is a heuristics paper, and then it must beat *all* published heuristics, which you have not checked.
3. **Search is not reproducible.** The README says the package "does not promise to replay the complete original search campaign" and needs an unshipped `circuit-opt` binary. No seeds, CPU-hours, convergence curves or ablations. The methodology section is four paragraphs of nouns ("coordinate compression", "side-input reuse") with no algorithm, no parameters and no evidence that any of it matters versus plain windowed resynthesis.
4. **Result inflation.** "85 results" is 34 functions with Pareto variants, 8 of them dominated by prior art and 3 retained "as historical evidence" while dominated by your own circuits. Count functions, and count only non-dominated points.
5. **Unverifiable baselines.** In standalone mode the archive metrics are "documentary". The September 2026 archive snapshot is pinned by commit, but the comparison only runs if the reader fetches it. Ship the baseline metrics with recomputation in CI, or vendor the files if the licence allows.
6. **Internal documents leak into the paper.** The Mac-fleet-versus-NVIDIA Go/No-Go, "Project #2", "requested historical evidence" and "the eleven requested reusable modules" must not appear in anything a reviewer sees.
7. **Verifier nits.** Reference matrices are imported, not derived (F3). Keccak has two vectors (F2). The SHA fixed-IV output permutation `[96,64,160,161]+…` is a magic constant with no derivation. There is no second implementation of the evaluator, so a parser/evaluator bug is a single point of failure; cross-check with an independent tool (Yosys/ABC after conversion to BLIF or Verilog).

---

## 3. Strongest publishable core

Ranked by defensibility, conditional on the literature checks in §4.

1. **AES MixColumns: 88 XOR at depth 5, and 97 XOR at depth 3.** Functionally confirmed by me. If the published frontier is still 91 (general) and about 102–103 (depth 3), this is a headline result in ToSC's own genre, beating the size record *and* its depth simultaneously, plus a 5-XOR jump at minimum depth. Everything else in the paper should be arranged around it.
2. **A depth-aware SAT-window XOR resynthesis method that improves the size–depth Pareto front on standard matrices**: Khazad 363/D16 vs 366/D18, KLSW17 8×8 GF(16) 172/D11 vs 175/D12, Anubis/Clefia-M0 96/D9 and 98/D8, Square/AES at both ends, and the depth-only wins (Whirlpool 425/D9 vs D11, Twofish 111/D7 vs D8). Only the points that still win after comparison with Lin et al. 2021, Liu et al. 2022 and Shi et al. 2023 count. This is the paper's method contribution; it needs a real algorithm description and ablations.
3. **Inverse AES S-box at 35 AND / AND-depth 3: four new Pareto points (142–148 gates).** Small, exhaustive, non-dominated. Its natural audience is quantum/T-depth and masking, so sell it with T-depth and qubit-width implications, and only if the forward circuit can be brought to parity or better (currently the archive's 139 beats you there).
4. **(Optional, as supporting evidence of generality)** GF(2^8) multiplier 36 AND / 110–112 gates / depth 6–7 and n = 18 polynomial multiplier 162 AND / 436 gates / depth 8, both strictly dominating their baselines — if and only if they survive the Cenk–Özbudak / De Piccoli et al. comparison.

Everything else — Track 1, the A47 half of Track 2, Track 3, SM4-111, Track 8 as currently verified, Track 9 — is either void, marginal or indefensible, and dilutes the paper. The verifier and artifact package are an asset for artifact evaluation, not a contribution.

---

## 4. Hardening and literature checklist

### A. Literature (do this before running one more search)

- [ ] **MixColumns and every Track 5 matrix:** build a table per matrix with columns KLSW17, BFI19, Tan–Peyrin 2020, Maximov 2019, XZLBZ20, Lin et al. 2021, Liu et al. ToSC 2022, Shi et al. ToSC 2023, Baksi et al. 2021, and anything 2024–2026 (search ePrint and ToSC for "shortest linear program", "low-latency linear layer", "XOR count MixColumns"). Record cost model (g-XOR/s-XOR, XOR2/XOR3) and depth for each. Also Venkateswarlu–Kesarwani–Sarkar, ToSC 2022(4) for MDS lower bounds, and Fuhs–Schneider-Kamp, SAT 2010 for SAT-based SLP optimality.
- [ ] **AES S-box at low AND depth:** Boyar–Peralta 2010/2012; Boyar–Matthews–Peralta 2013; Boyar–Find–Peralta 2019; Huang–Sun 2022; Liu et al. 2023; Jang et al. 2022; plus whatever paper the NIST September 2026 A35/AD3 files come from. Extract (A, AD, G, GD) for each.
- [ ] **SM4 / Camellia / ARIA:** obtain and machine-verify the Wei et al. 108-gate circuit; Saarinen 2020; Martínez-Herrera et al. 2013; Satoh–Morioka 2003; quantum resource papers for SM4, ARIA and Camellia (2020–2025).
- [ ] **SHA-256:** Bristol Fashion file (download and run through your verifier); Campanelli et al. CCS 2017; Testa et al. DAC 2019 / DATE 2020; Amy et al. 2016; Lee et al. 2023; ShallowCC 2016; Demmler et al. 2015.
- [ ] **Keccak / Ascon:** Stoffelen FSE 2016 tables; Keccak implementation overview (lane complementing); Ascon specification and Groß et al. hardware paper.
- [ ] **Multipliers:** Montgomery 2005; Fan–Hasan 2007; Cenk–Özbudak 2009; Barbulescu et al. 2012; Covanov 2019; Bernstein 2009; Cenk–Hasan 2015; Find–Peralta 2019; De Piccoli–Visconti–Rizzo 2020.

### B. Lower bounds (SAT with DRAT proofs checked by `drat-trim` or `cake_lpr`, certificates shipped)

- [ ] χ (5-bit): k = 12 UNSAT in {AND, XOR, XNOR} with free input/output polarity. Also the Ascon S-box at k = 16.
- [ ] KLSW17 4×4 GF(16): prove 33 XOR UNSAT, or find it.
- [ ] AES MixColumns: full 32×32 exact optimality is out of reach; give (i) depth-3 lower bounds per output-cone structure, (ii) window-local optimality certificates ("no window of ≤ w gates admits a k−1 replacement") for the 88 and 97 circuits, with w stated, and (iii) the best provable global bound and the gap.
- [ ] AES inverse at AD3: attempt a bound on ANDs at AND-depth 3 (even "≥ 9 at the last level" style structural bounds), or state plainly that none exists.
- [ ] GF(2^6) at 15 AND and GF(2^7) at 22 AND: cite the bilinear-rank optimality results and say whether your total-gate counts are minimal *given* those ranks.

### C. Verification upgrades

- [ ] **SHA-256:** formal equivalence. Convert to AIG; run ABC `&cec` against the NIST circuit and against an independently generated netlist (Yosys from a plain Verilog reference). Ship logs and, if SAT-based, DRAT proofs. Fallback: round-level cut-point decomposition with per-adder miters.
- [ ] **Keccak / Ascon:** per-round universal proof. Each round has AD 1 from the round inputs, so 1 + n + C(n,2) vectors determine the ANF (about 1.28 M vectors for n = 1600, cheap bit-parallel; 51,361 for Ascon). Emit round-boundary wires or ship a single-round circuit plus a trivially checked composition. Alternatively a per-round SAT miter.
- [ ] Derive every Track 5 target matrix from its cipher specification inside the verifier; keep the archive matrices only as a cross-check.
- [ ] Second evaluator: export every circuit to Verilog/BLIF and cross-check with Yosys/ABC so the Python parser is not a single point of failure.
- [ ] Raise sampled tests to at least 2¹⁶ vectors including single-bit, all-ones and carry-chain patterns while the formal proofs are in progress. It costs seconds.

### D. Experiments

- [ ] **Convergence at AD3:** transport the archive's 139-gate forward A35/AD3 core to the inverse (and yours to the forward) across all 2,040 representations; report the full G-versus-GD front for both directions. If forward and inverse fronts differ by more than the affine-layer asymmetry explains, the search has not converged — say so and keep running.
- [ ] Transport the A32/AD5 104-gate AES topology to SM4, Camellia and ARIA; SM4 must reach ≤ 108 or leave the paper.
- [ ] **Technology mapping:** synthesize every surviving circuit and every competitor with Yosys+ABC (and Design Compiler if available) on NanGate 45 and one more node; report GE, critical path, and area × delay. For MixColumns also report with XOR3 cells allowed.
- [ ] **Ablations** for the linear method: no coordinate compression; no side-input reuse; window size sweep; depth constraint on/off; versus Boyar–Peralta-style heuristics (RNBP/A1/A2, XZLBZ) started from the same seeds and CPU budget. Report CPU-hours and seed variance.
- [ ] Release the search code in runnable form (no private `circuit-opt` binary), with seeds that regenerate at least the MixColumns circuits.
- [ ] SHA-256: a per-component breakdown of where ANDs and gates are saved relative to Bristol and NIST.

### E. Presentation

- [ ] Global Pareto comparison only. Delete the per-(A, AD) "category" framing and every dominated point.
- [ ] One table per function: best published (with citation, cost model, verified yes/no) versus ours.
- [ ] Remove "zero NOT" and "zero literal operands" as metrics; mention them once as a file-format property.
- [ ] Remove all internal project language (hardware purchasing, "Project #2", "requested").
- [ ] Replace blanket disclaimers with precise claims: "smallest published g-XOR circuit for AES MixColumns as of ⟨date⟩" or nothing.

---

## 5. Recommended title, structure, venue

**Title (if the MixColumns result survives the literature check):**
*"AES MixColumns in 88 XORs: Depth-Aware SAT Resynthesis of Cryptographic Linear Layers"*

Fallback if it does not survive: *"Depth-Aware SAT Window Resynthesis for Linear Layers and Low-AND-Depth S-boxes, with Machine-Checked Circuits"* — a much weaker paper; ePrint only.

**Structure (about 20 pages):**

1. Introduction: one headline table (MixColumns general and depth 3; three or four other matrices; inverse S-box at AD3), exact claims, cost model.
2. Preliminaries: SLP/g-XOR model, depth, prior heuristics (BP, Paar, RNBP, XZLBZ, Lin et al., Liu et al., Shi et al.), SAT-based exact synthesis.
3. Method: windowed SAT resynthesis with depth budgets, coordinate compression, side-input reuse; pseudocode; complexity; what an UNSAT window means.
4. Results on linear layers: full literature table, size–depth fronts, technology-mapped area and delay, XOR3 variant.
5. Optimality evidence: shipped DRAT lower bounds on small matrices; window-local optimality of the 88 and 97 circuits; ablations and seed variance.
6. Extension to nonlinear circuits: inverse AES at 35 AND / AD3 via Frobenius × scalar transport plus linear resynthesis; implications for T-depth and masking. One page for GF(2^8) and n = 18 multipliers if they survive.
7. Artifact: verifier, formal proofs, reproduction commands.
Appendix: circuits in full; combined S-box points; negative results (SM4, 27-AND hunt) stated honestly as open problems.

Not in the paper: Track 1, Track 9, SHA-256 unless formally verified and compared with Bristol/Campanelli (then it is a separate short note for the MPC/ZK audience), and anything about compute procurement.

**Venue:**

- **Now: ePrint + pull request to `usnistgov/Circuits`**, restricted to non-dominated circuits, to timestamp the MixColumns and inverse-S-box artifacts. Do this only *after* checklist A for Track 5; an ePrint claiming a record that a 2024 paper already beat is worse than no ePrint.
- **Primary target: IACR ToSC.** The linear-layer XOR-count line (KLSW17, Li 2019, Xiang 2020, Liu 2022, Shi 2023) lives there, reviewers know the baselines, and unit-cost XOR counts with depth are an accepted metric.
- **TCHES** only if you add full ASIC synthesis for every circuit and competitor and a use-case (e.g. a round-based AES datapath with the new MixColumns and its measured area/latency). Without that, expect "no hardware evaluation" rejections.
- **CRYPTO: no.** No new theory, no lower bounds, incremental upper bounds.
