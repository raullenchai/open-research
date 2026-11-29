# Astra — pre-submission referee report, round 1

Date: 27 November 2026. Scope: the supplied repository, its proposed publication claim, and targeted primary-source literature checks. This is a technical referee-style assessment, not an actual IACR program-committee decision.

## 1. Verdict: reject the proposed headline

**Do not submit this as “World-#1 SOTA that peers cannot easily beat without massive compute.” The repository establishes neither half of that sentence.**

The present README is substantially more defensible than the proposed paper: it explicitly limits itself to improvements against specified baselines. RESULTS_SUMMARY does the same. SOTA_BENCHMARK explicitly says it is not a current literature survey. Turning those qualified results into a worldwide supremacy claim would discard the repository's own qualifications.

The central defects are concrete:

1. **Archive improvement is not literature leadership.** Some comparisons are against 2010 or 2018 constructions, and Track 9 compares against local straightforward translations. Those are legitimate experiments, not a worldwide leaderboard.
2. **Several “wins” are tradeoffs.** AES 170/26 does not beat the depth-15 alternatives; inverse AES 142/29 does not dominate 149/26; selector 149/28 does not dominate 151/24. An exact AND-count category can also hide a better circuit using fewer ANDs. Publish bounds and Pareto frontiers, not convenient equality buckets.
3. **The three largest functions lack universal correctness proofs.** SHA compression has eighteen cases per interface; Ascon has eight states; Keccak has only two states in the master verifier. Digests and pinned hashes do not repair this gap.
4. **There is no packaged gate-minimality certificate for chi at 13 gates or Ascon at 17.** The source expressly calls them upper bounds. Their polarity-adjusted interfaces also differ from a standalone standard S-box interface.
5. **There is no evidence for resistance to cheap improvement.** No packaged final-incumbent convergence study, restart distribution, controlled compute scaling, or independent adversarial optimization establishes that another laptop cannot improve a point.
6. **Publication novelty is underdeveloped.** Affine transport, XOR resynthesis, SAT synthesis, polarity propagation, tensor decompositions, and adder tradeoffs need explicit attribution and ablations. A collection of improved files is not automatically a major cryptographic methods contribution.

**How many tracks are established as genuinely worldwide number one by this audit? Zero.** That does not mean all points are inferior. Several are credible candidates for narrowly defined records. It means that “verified construction,” “best in an audited archive,” “best published under a defined model,” and “provably optimal” are different statements, and only the first two are presently supported broadly.

ePrint/arXiv dissemination does not require solving circuit minimization globally. A carefully scoped artifact/methods preprint is plausible. An “unbeatable” paper is not a meaningful deliverable: even a certified optimum is only unbeatable for its precisely specified function, basis, interfaces, and objective.

### What I actually checked

I inspected the three requested documents, the master verifier, and the thirteen Python files under `src/`, focusing on circuit construction, search restrictions, verification, and reproduction interfaces. I ran `python3 -B verify_all_records.py`: **85/85 project records and 2/2 local baselines passed, zero failures, 5.688 seconds**. This refreshed `reports/master_verification.json` in standalone mode; I did not rerun the optional 293-file NIST checkout audit.

An additional output-cone scan found **no dead saved gates** in the 85 project artifacts. A same-function four-metric comparison found the disclosed GF256 33A/128G/D8 point dominated by the saved 27A/124G/D7 point. The source's nonlinear-rank computation returned five for both chi and Ascon. These checks do not constitute a new search campaign. No CNF/DRAT proof bundle was present in the inspected package, and Kissat, CaDiCaL, and drat-trim were not found on PATH.

Literature findings below distinguish confirmed published numbers from comparisons that still require obtaining and normalizing the actual circuits. Some paper PDFs/publisher endpoints were inaccessible. I do not fill those gaps with invented records, nor treat a failed search as proof that no competitor exists.

## 2. Track-by-track SOTA vulnerability audit

### Track 1 — forward AES: category improvement, not AES supremacy

The five packaged points are universally correct. A47/AD3/170G/D26, 172G/D21, and 178G/D19 are useful tradeoffs against the stated A47 archive points. The 172/21 point genuinely improves 186/22 at the same A/AD. That is a publishable comparison if attributed accurately.

The unrestricted headline is indefensible. NIST lists the older Boyar–Peralta-family 32A/113G/D27 circuit and other different-depth alternatives. Even the repository's own `aes_invsbox_2040.py:28` names a 32A/103G source, while `aes_sbox_transport_2040.py:26` names a 35A/AD3/139G source. These source filenames are not independently reverified by this standalone review, but the authors plainly know smaller constructions exist. “Best AES at AD3” requires comparing all A at AD≤3, not just A=47. [NIST circuit list](https://csrc.nist.gov/Projects/circuit-complexity/list-of-circuits).

Maximov and Ekdahl's **New Circuit Minimization Techniques for Smaller and Faster AES SBoxes**, TCHES 2019, covers forward, inverse, and combined S-boxes and arrival/departure depth constraints. It is mandatory prior art. Do not quote a small mixed-gate or multiplexer result as though it used this repository's AND/XOR/XNOR/NOT basis; expand and recount it. [Paper](https://eprint.iacr.org/2019/802).

**Cheap attack:** preserve the nonlinear core, rerun linear resynthesis with additional seeds, wider windows, side inputs, and arrival-time objectives. The 2,040 transformations enumerate one structured family of representations; they do not exhaust circuits or nonlinear topologies. A peer can also discredit an unrestricted claim immediately by citing smaller existing circuits, without searching.

**Status:** credible restricted Pareto candidates; global minimum-gate claim already contradicted by known smaller AES circuits. No evidence of convergence.

### Track 2 — inverse AES: stronger candidate, still a restricted result

173G/D20 at A47/AD3 materially improves the stated 201/25 baseline. At A35/AD3, distinguish 142/29 from the more useful matched-depth 145/26 and alternatives 146/24 and 148/23. The 142-gate point buys gates with latency. Faster archive points remain.

The older NIST inverse circuit at 34A/121G/D21 already defeats any unrestricted “smallest inverse AES” claim on gates and AND count, though not on AD3. Maximov–Ekdahl must also be compared after basis normalization. [NIST inverse circuits](https://csrc.nist.gov/Projects/circuit-complexity/list-of-circuits), [Maximov–Ekdahl](https://eprint.iacr.org/2019/802).

`aes_invsbox_transport_all.py` screens 2,040 embeddings but polishes a shortlist; its default is eight candidates and six seconds of polishing. `aes_invsbox_2040.py` defaults to 0.35-second screening and 25-second polishing. These defaults do not establish historical campaign budgets, but they reveal an inexpensive search surface and provide no saturation evidence.

**Cheap attack:** take the 145/26 and 146/24 points, enforce their depth caps, search multiple alternative nonlinear cores and wrappers, and compare against A≤35 rather than A=35 alone.

**Status:** one of the best flagship candidates after an AD3-wide literature audit; no established worldwide record yet.

### Track 3 — combined AES selector: modest wins, vulnerable novelty

All 512 inputs are checked. The 149G/D28 point improves gate count over 151/24 but worsens depth by four. The 163/21 and 176/23 matched-depth points are cleaner evidence. A paper must define selector polarity, whether selection is secret, and whether it computes one selected output or both outputs.

Maximov–Ekdahl already studies combined AES and floating multiplexers. A standard mux lowers to `b XOR (s AND (a XOR b))`: three gates and one AND in this basis. Any comparator that counts it as one gate is in a different model. Their prior work challenges novelty of the architecture, not automatically the precise packaged counts. [Combined-S-box prior art](https://eprint.iacr.org/2019/802).

**Cheap attack:** optimize selector placement and both affine wrappers jointly; a search that only polishes existing linear cones can miss sharing across the selector/nonlinear boundary. Two gates below one archive baseline is not evidence of a durable lead.

**Status:** correct archive improvements, no verified global priority; appendix unless a complete normalized frontier establishes a substantial win.

### Track 4 — SM4, Camellia, ARIA: plausible transfer results, incomplete comparisons

Camellia 107G/D25, ARIA S4 107G/D28, ARIA S2 108G/D30, and SM4 111G/D25 pass exhaustive truth tables. The low-AND and AD3 variants are valid distinct tradeoffs. None is proved minimal.

SM4 is already **three gates worse than the repository's own cited 108-gate figure**. However, that figure must not be laundered into a confirmed same-basis defeat. Wei, Sun, Hu, Wei, Boyar, and Peralta's **Scrutinizing the Tower Field Implementation of the F₂⁸ Inverter—with Applications to AES, Camellia, and SM4**, ePrint 2019/738, is withdrawn; its accessible abstract discusses mapped area. Obtain the later 2023 journal version, its implementation, and the actual counting convention. Until then write “reported 108, not independently normalized,” not “certified 108 AND/XOR-basis gates.” [Withdrawn primary record](https://eprint.iacr.org/2019/738), [journal DOI cited by the repository](https://doi.org/10.1504/IJICS.2023.127999).

The same tower-field work explicitly covers Camellia, so Camellia cannot claim novelty merely because NIST lacks a comparison row. For ARIA, distinguish SB2 from inverse SB4 and compare affine-equivalent constructions with all interface costs included. A 28-AND transported construction is not proof of a new multiplicative-complexity record; affine equivalence transfers AND upper bounds when affine gates are free under that objective.

**Cheap attack:** re-rank all embeddings using the final objective rather than the initial proxy, increase polishing budgets, combine input/output resynthesis, and transport additional cores. These are much more credible near-term attacks than a blind 27-AND AES hunt.

**Status:** retain as a transport-method case study; SM4 is not a defensible gate-count flagship; Camellia/ARIA priority unresolved.

### Track 5 — linear layers: the most exposed literature comparison

The exact matrix/affine-offset checks are strong. The problem is the baseline, not sampled correctness. Khazad 363/16, KLSW17 GF16 172/11, and Anubis/Clefia M0 96/9 beat specific archived implementations. One-gate improvements on Grøstl, Whirlwind, and SKOP15 do not establish contemporary leadership.

**Confirmed priority problem:** Jérémy Jean's **88-XOR Implementation of the AES MixColumns Matrix**, received 20 July 2026, already reports 88 XORs for the same 32×32 map. Your 88/D5 therefore cannot be an exclusive new gate-count record. This review has not normalized Jean's circuit depth; a depth improvement or tie remains a separate question. Your 97/D3 also requires its own current depth-constrained comparison. [Jean 2026](https://eprint.iacr.org/2026/1481).

The required literature chain is specific:

| Work | What must be compared; what it does not establish |
|---|---|
| Maximov, **AES MixColumn with 92 XOR gates** (2019) | Historical 92-XOR comparator, not the November 2026 frontier. [Paper](https://eprint.iacr.org/2019/833.pdf) |
| Li, Sun, Li, Wei, Hu, **Constructing Low-latency Involutory MDS Matrices with Lightweight Circuits**, ToSC 2019(1) | Depth-aware synthesis and new involutory maps. Their 88-XOR/depth-3 involutory matrix is not AES MixColumns. This is FSE/ToSC, not the “CHES 2019” attribution in the prompt. [Authors' publication record](https://openresearch.surrey.ac.uk/esploro/outputs/journalArticle/Constructing-Low-latency-Involutory-MDS-Matrices-with/99928717702346) |
| Xiang, Zeng, Lin, Bao, Zhang, **Optimizing Implementations of Linear Layers**, ToSC 2020(2) | Matrix-decomposition synthesis, source implementations, and many of the archive's actual predecessors. This is FSE/ToSC 2020, not ASIACRYPT 2020. [Paper](https://eprint.iacr.org/2020/903), [authors' code](https://github.com/xiangzejun/Optimizing_Implementations_of_Linear_Layers) |
| Tan and Peyrin, **Improved Heuristics for Short Linear Programs**, TCHES 2020(1), ePrint 2019/847 | RNBP/A1/A2 are mandatory heuristic baselines; the paper reports 94-XOR AES, which does not beat 88. [Paper](https://eprint.iacr.org/2019/847) |
| Lin, Xiang, Zeng, Zhang, **A Framework to Optimize Implementations of Matrices**, CT-RSA 2021 | Reduction/framework baseline; retrieve the primary implementation and compare exact maps. Do not misdate it as a 2022–2025 result. [Publisher record](https://doi.org/10.1007/978-3-030-75539-3_25) |
| Liu, Wang, Fan, Wu, Sun, Wang, **Towards Low-Latency Implementation of Linear Layers**, ToSC 2022(1) | Reports AES 103/D3, which your 97/D3 improves; its 86-XOR involutory construction is a different map. [Paper](https://eprint.iacr.org/2022/231) |
| Shi, Feng, Xu, **A Framework with Improved Heuristics to Optimize Low-Latency Implementations of Linear Layers**, ToSC 2023(4) | Add the full depth-constrained benchmark and algorithms; the archive comparison alone does not cover them. [Authors' FSE 2024 presentation](https://iacr.org/submit/files/slides/2024/fse/fse2024/2023_4_3/slides.pdf) |
| Kurt Pehlivanoğlu and Demir, **Optimizing implementations of linear layers using two and higher input XOR gates** (2024) | Compare the XOR2 results and SBP code. The advertised 44-gate AES implementation includes XOR3/XOR4; it is not a 44-XOR2 refutation of your 88. [Paper and code link](https://pmc.ncbi.nlm.nih.gov/articles/PMC10807753/) |

This list is a comparison obligation, not a claim that every named paper beats every saved map. The exact-map table still needs to be filled for all fifteen maps. Different field bases, inverse matrices, row/column permutations, and newly designed MDS matrices must not be silently conflated. The 2025–2026 update remains incomplete beyond the confirmed Jean result; worldwide priority stays unapproved until that gap closes.

**Cheap attack:** run RNBP, backward splitting, reduction frameworks, and the supplied SAT linear optimizer on the final incumbents with the same depth caps. Small improvements over old baselines are particularly vulnerable. The KLSW17 34/D12 and 71/D11 points also pay significant depth penalties for tiny gate savings.

**Status:** exact constructions; AES gate-count priority already shared with prior work at best; other maps unranked against current literature. Appendix until normalized comparisons justify promotion.

### Track 6 — finite-field multipliers: interesting frontier, no rank novelty established

GF256 36A/112G/D6 dominates the specified 48A/117G/D6 archive baseline. The 36A/110G/D7 point trades depth for gates. The 27A/118G/D10 point is useful under an AND-heavy objective but is not a universal improvement. All field pairs are checked, including the precise moduli.

The source explores recursive polynomial multiplication, CRT/tower constructions, shared-factor tensor flips, polarization, and arrival-time synthesis. Those are not an exhaustive search of bilinear algorithms. `flip_search` emits new rank records only: equal-rank decompositions with much cheaper linear transforms can be discarded before circuit synthesis. This is a concrete methodological vulnerability. Rank is not total circuit cost.

The familiar three-level binary Karatsuba construction already gives 3³=27 scalar products for an eight-coefficient unreduced product; reduction is linear. Thus “27 ANDs” alone does not establish a novel GF256 AND upper bound. A sharper field-specific rank may exist; this review has not completed that literature comparison and does not assert 27 is best. Compare multiplication tensors and basis-conversion costs, not field names alone.

**Cheap attack:** retain diverse equal-rank decompositions; optimize their linear layers jointly; extend the current default 0.08-second layer and 0.15-second polishing budgets. Those defaults are not proof that the saved points received only that much compute, but a convergence claim needs actual logs.

**Status:** a credible flagship for verified A/G/D tradeoffs, conditional on modern bilinear-complexity and same-basis comparisons. Remove the internally dominated historical row from headline tables.

### Track 7 — polynomial multipliers: the n18 point is useful; the wider story is unfinished

n18 162A/436G/D8 dominates 195A/454G/D8. n18 162/433/D11 saves three more gates at three extra levels. n19 199/497/D10 and n20 208/522/D10 save only one and five gates against their respective depth-8 baselines. These are weak standalone flagship claims.

The baseline is Find–Peralta's binary-polynomial work identified by DOI 10.1109/TC.2018.2874662; the source also explicitly reuses Montgomery's 2005 five-, six-, and seven-term constructions. Do not present their algebraic kernels as a new algorithm. [Find–Peralta primary article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6774206/).

The n16 81-AND point matches the 3⁴ product count from ordinary recursive Karatsuba. Its interesting part is the implemented XOR/depth tradeoff, not that rank count. `rank_plan` explicitly keeps one plan per size rather than exhaustively enumerating hybrid trees. The default forty random trees and ten-candidate shortlist likewise offer no convergence evidence.

**Cheap attack:** retain a Pareto beam of decomposition trees per size, allow asymmetric splits and equal-rank alternatives, resynthesize interpolation across recursive boundaries, and optimize at D≤8. The n19/n20 tiny gate savings are high-risk targets.

**Status:** exact and useful engineering evidence; n18 can support a methods paper. Keep the rest in an appendix unless stronger depth-matched improvements emerge.

### Track 8 — SHA-256: potentially valuable, but correctness and comparator gaps block leadership

The fixed-IV minimum-A point is 21,942A; variable-IV is 22,317A. Minimum-G points are different artifacts. Do not synthesize a fictional circuit by taking componentwise minima across rows. The four-metric dominators are real comparisons to the specified NIST files, subject to the sampled-correctness limitation.

Mandatory baselines include Campanelli, Gennaro, Goldfeder, and Nizzardo, **Zero-Knowledge Contingent Payments Revisited: Attacks and Payments for Services**, CCS 2017, whose Table 4 reports 22,272 ANDs and 116,245 total gates; NIST's fixed/variable files; and Bristol Fashion. The Goldfeder number is 45 below your variable-IV minimum, but it is **not a valid defeat until its interface and specialization are matched**. Your fixed-IV point is lower in A. [Authors' paper, §5.3](https://stevengoldfeder.com/papers/ZKCSP.pdf).

Bristol Fashion explicitly implements input-block plus chaining-state compression and reports 22,573 ANDs; it also credits Goldfeder's adder guidance. Your variable-IV point improves that A count. The site’s depth column must not be treated as total Boolean gate depth without checking its convention. [Maintainers' circuit collection](https://nigelsmart.github.io/MPC-Circuits/).

**Limbo: Efficient Zero-knowledge MPCitH-based Arguments** uses a Bristol Fashion SHA circuit with 22,573 ANDs and 135,073 total gates. This is a concrete MPC comparison, not evidence that a newer MPC protocol necessarily has a better Boolean circuit. Recent proof-system papers using lookups, field constraints, custom gates, or preprocessing cannot be compared directly to two-input Boolean counts. A complete 2019–2026 MPC-circuit survey is still absent. [Authors' paper](https://www.esat.kuleuven.be/cosic/publications/article-3320.pdf).

`sha256_opt.py:814` enumerates a hand-selected grid of ripple/prefix/sparse/hybrid strategies. It does not establish a global optimum over scheduling, compressor trees, or per-round/per-bit choices. Low AD roughly doubles A; there is no measured MPC/FHE application demonstrating that this is worthwhile.

**Cheap attack:** jointly tune per-round adder choices and constant folding, vary full-adder polarities and carry-save grouping, and retain a full Pareto set. More urgently, a peer can discredit a universal correctness claim by pointing directly to `universal=False` in the verifier.

**Status:** flagship candidate only after universal equivalence and normalized compression benchmarks. Do not claim full SHA-256 hashing for arbitrary message lengths.

### Track 9 — Keccak-f[1600] and Ascon-p12: most promising small-core story, most dangerous proof wording

The saved 176,640G Keccak and 20,864G Ascon improve the local translations. They have the conventional 38,400 and 3,840 ANDs, respectively. “Zero NOT” is representation-dependent because XNOR costs one gate here; it is not a new cryptographic property or proof of minimum cost.

Stoffelen's **Optimizing S-box Implementations for Several Criteria using SAT Solvers**, FSE 2016, already targets both functions. His thesis reports multiplicative complexity five for each. That is consistent with the repository's nonlinear-rank calculation and means five-AND optimality is not new. His bitslice basis includes OR and excludes XNOR; counting conventions require reconciliation before comparing total gates. [Original paper](https://eprint.iacr.org/2016/198), [author's thesis, Chapter 3](https://ko.stoffelen.nl/papers/thesis.pdf).

Zhang and Huang's **Optimizing S-box Implementations Using SAT Solvers: Revisited**, ePrint 2023/1721, directly revisits Ascon/Keccak and reports substantially faster encodings for many instances. It is a direct challenge to both algorithmic novelty and the “massive compute” claim. Its exact same-basis frontier still needs extraction; I do not assert an unverified 12- or 16-gate competitor. [Paper](https://eprint.iacr.org/2023/1721).

Jean, Peyrin, Sim, and Tourteaux's LIGHTER work is relevant weighted-library synthesis prior art, not an automatic same-function Ascon/Keccak record. Likewise, Banik/Funabiki/Isobe linear-layer optimization is relevant methodology; invoking “Banik et al.” without a specific normalized chi/Ascon circuit is not evidence of a stronger count. [LIGHTER paper](https://eprint.iacr.org/2017/101), [Banik–Funabiki–Isobe publication](https://globals.ieice.org/en_transactions/fundamentals/10.1587/transfun.2020CIP0013/_p).

`chi_sat13` uses input mask 31 and output mask 20; `asbox_17` uses masks 10 and 4. The neighboring affine layers absorb these complements. The Ascon builder deliberately uses another construction in round zero, where the same absorption is unavailable. A standalone “13-gate standard chi” or “17-gate standard Ascon S-box” statement without these qualifications is false accounting.

**Cheap attack:** enumerate polarity-compatible cores and round boundaries, jointly optimize chi/theta or S-box/diffusion windows, and use newer SAT encodings. Even a true small-core minimum would not prove the full permutation minimal: cross-boundary sharing is not ruled out.

**Status:** potentially the strongest flagship after core-model clarification, independent proof checking, and complete permutation equivalence. No present gate-optimality claim survives review.

## 3. “Half-squeezed” circuits: evidence, not fortune-telling

I will not claim that an unperformed two-hour run is guaranteed to improve a circuit. The repository does not demonstrate that. It also does not demonstrate the opposite.

| Risk of cheap further improvement | Targets | Specific evidence / attack |
|---|---|---|
| High | Track 5 one-to-three-gate archive improvements; Track 7 n19/n20 | Old comparators, tiny margins, depth penalties, no multi-seed incumbent saturation study; broader tree/reduction search is missing. |
| High | Track 6 total-gate frontier | Rank-only emission can discard useful equal-rank tensors; very short default linear-polish budgets. |
| High to medium | Tracks 1–4 affine wrappers | Structured 2,040-member sweep, shortlist filtering, fixed cores, local windows; no proof that current incumbents resist larger windows or new tie-breaking. |
| Medium, unmeasured | Track 8 | Hand-selected adder grid and local polarity decisions leave a richer scheduling problem. |
| Unknown | Track 9 13/17-gate cores | Tiny functions but difficult synthesis; no k−1 certificate. Full permutations additionally expose layer boundaries. |

The supplied SAT optimizer defaults to 6–11-gate windows, eight side inputs, and two seconds per query. Its UNSAT answers apply to a selected window/pool/budget, not to every possible replacement or the whole function. `prove()` preserves AND identities and operands symbolically: strong replacement correctness, but a restricted search space.

Run an actual adversarial experiment before using any “hard to beat” language: for each selected incumbent, ten independent 2-hour runs on a specified eight-core machine, followed by ten 24-hour runs on survivors. Record time to first improvement, all four metrics, unsuccessful runs, solver timeouts, CPU-hours, and final artifact hashes. Test both your optimizer and literature algorithms. Zero successes in ten independent identically distributed trials still permits an approximately 26% per-run success probability at a one-sided 95% bound; it is weak evidence, not invulnerability. State the empirical result and stop there.

## 4. Formal verification and lower-bound proof gaps

### 4.1 What is already mathematically sufficient

Tracks 1–4 exhaust the domain. Track 5 symbolically establishes the complete GF(2) matrix and affine offset. Track 6 exhausts every field input pair. Track 7 combines an AD1 structural degree bound with zero, singleton, and pair evaluations, determining every degree≤2 coefficient, including n20's extra input and its cross terms. This is a universal proof method, not “just a few test vectors.” SAT is unnecessary for those functions merely to sound more formal.

The master parser rejects malformed syntax and the eight negative controls are useful. They are not a proof of the checker implementation. The master audit imports no optimizer, but some reference routines/constants mirror those in the generator modules; import independence is weaker than independent derivation. Add a second implementation and external standard KATs, particularly standardized Ascon byte/bit conventions.

### 4.2 Required equivalence certificates for SHA, Keccak, and Ascon

Implement a separate Boolean reference compiler from the relevant standard. Construct a Tseitin CNF for candidate and reference on shared primary inputs, encode each gate bidirectionally, and assert an OR of output XOR differences. **UNSAT proves equivalence; SAT yields a reproducible counterexample; timeout proves nothing.** Use Kissat or CaDiCaL in a pinned proof-producing configuration and independently check the proof, preferably with a standard DRAT checker or a checked LRAT pipeline.

For SHA, cover both 512-bit fixed-IV and 768-bit variable-IV interfaces, the complete message schedule, all 64 rounds, modular carries and dropped carries, final feed-forward, and the unusual fixed-IV output permutation. Hashlib anchoring does not cover arbitrary IVs. Prove every published circuit or prove each one's transformations from an already certified circuit.

For Keccak, certify all 1,600 output bits, all 24 round constants, lane/bit ordering, theta, rho/pi wiring, chi, and iota. For Ascon, certify all 320 bits, all twelve constants, both boundary rounds, polarity masks, and the diffusion rotations. Certify the actual decompressed artifact bytes, not just regenerated code that is assumed to match them.

Monolithic full-circuit SAT can be difficult. **Compositional verification is acceptable if composition is checked.** Prove each round or arithmetic component for universally quantified cut inputs; record an explicit relation between reference and candidate cut wires, including complemented representations; verify initialization, every boundary connection, and final output mapping. Do not equate cuts by assumption or infer a round boundary from a filename. Shared computations crossing cuts need their own invariant. Publish the small composition checker and its connection to the final artifact hash.

For every certificate retain standard/version, interface map, circuit hash, reference hash, CNF hash, encoder version, solver binary/version/options, exit status, proof hash, checker version/output, and runtime. Add corrupted-gate, wrong-rotation, wrong-constant, and truncated-proof controls. Keep sampling as regression tests alongside the proofs.

### 4.3 What a 13/17-gate lower bound must actually prove

There are at least two legitimate problems: fixed standard input/output polarity, and a polarity-adjusted core embedded between affine layers. Define them separately. The current witnesses establish upper bounds for particular masks; the final permutation accounting establishes whether those masks are absorbed without extra saved gates.

For unrestricted gate minimality in the repository basis, encode **at most 12 gates for chi and at most 16 for Ascon**, with AND/XOR/XNOR/NOT, every legal acyclic operand choice, equal operands and generated constants, arbitrary output-wire selection, and no accidental topology/depth restriction. For the stronger complement-flexible statement, quantify over all 32×32 input/output mask pairs, either in one complete encoding or with a complete checked partition. Fixed-mask UNSAT proves only fixed-mask impossibility.

**Critical source trap:** `ascon_keccak_opt.py:main` changes an unspecified Ascon AND count to exactly five. `encode()` enforces an exact AND count using two cardinality bounds. Thus a successful 16-gate UNSAT run through that default CLI does not exclude a 16-gate implementation using six or more ANDs. The rank lower bound A≥5 does not justify an A=5 restriction for total-gate minimization. Add an explicit unrestricted-AND option or prove all necessary AND-count cases. Likewise, `--ad 1`, `--depth`, `--no-not`, and `--witness` restrict the theorem. A fixed-witness certification is not synthesis minimality.

The existing encoder allows dead gates/equal operands, making padding plausible; establish formally that the exact-size encoding covers every smaller admissible circuit under the stated side constraints. Audit symmetry-breaking completeness. Test small instances against brute-force enumeration. A DRAT certificate proves the encoded CNF is UNSAT, not that the CNF faithfully describes every circuit claimed by the theorem.

The source contains real proof-checking machinery: `sat_run` distinguishes unchecked UNSAT, invokes drat-trim when available, and otherwise has a Python RUP/RAT checker. Credit that engineering. But checker code is not a certificate, and a bespoke checker needs independent validation. Package the actual k−1 CNF, complete proof, standard-checker acceptance, and encoding argument. Solver exit code 20, a depth-only lower bound, or a log saying “UNSAT” is insufficient.

If the lower-bound searches do not finish, publish **“13/17-gate upper bounds in the stated interface model”** and abandon the optimality claim. No responsible roadmap promises these UNSAT instances will terminate within an allocated budget. Nor would those proofs establish optimality of full Keccak/Ascon circuits or the first discovery of the bound.

## 5. The strongest defensible paper blueprint

Use four primary tracks: **2, 6, 8, and 9**. Add **Track 1 as an optional fifth**, in the same AES section as Track 2. This is a conditional selection, not an assertion that five worldwide records have already been earned.

| Role | Track | Publication gate |
|---|---|---|
| Small nonlinear circuits | 9 | Normalize Stoffelen/Zhang–Huang comparisons; certify full permutations; either obtain model-correct lower bounds or prominently retain upper-bound language. |
| Low-AD inversion transport | 2 | Complete AD≤3 frontier, including fewer-AND competitors; emphasize 145/26 and 146/24 alongside 142/29. |
| Bilinear tradeoffs | 6 | Contemporary rank/basis survey; retain equal-rank tensor diversity; report full A/G/D frontier and meaningful application cost. |
| Large arithmetic circuits | 8 | Formal equivalence, Goldfeder/NIST/Bristol normalization, and at least one measured MPC or other target workload. |
| Optional fifth | 1 | Demonstrate genuine depth/AND-budget frontier improvements and isolate the transport method's contribution; no unrestricted AES-minimum language. |

Tracks 3 and 4 belong in an appendix as transfer/generalization experiments unless stronger normalized improvements emerge. Track 5 belongs in an appendix until the literature matrix is complete; AES 88 must acknowledge Jean. Track 7's n18 result is the best fallback flagship if Track 6 lacks novelty; n19/n20 and routine Karatsuba rank endpoints belong in the appendix. Drop internally dominated historical points from headline tables, retaining them only in the artifact history.

A defensible title would be **“Verified Pareto Improvements for Cryptographic Boolean Circuits via Affine Transport and Local Resynthesis.”** The methodological contribution should be the precisely specified search and proof pipeline, its measurable advantage over existing methods, and the independently checkable artifacts. If no substantial methodological advantage survives comparison, write an artifact/results note rather than inflate it into a CRYPTO-style breakthrough.

### Prioritized engineering and compute roadmap

| Priority | Work | Required deliverable / stop condition |
|---|---|---|
| P0 — claim discipline | Define function, basis, fan-in, constants, output polarity, objective, depth convention, and specialization for every headline. Use AND/depth bounds rather than only exact-count buckets. | A machine-generated claim table; every claim points to an artifact and a comparison/proof scope. Remove unsupported “world,” “optimal,” and compute-barrier wording immediately. |
| P0 — literature normalization | Obtain the named prior circuits; build importers for their formats and richer gates; verify converted functions; compute a full Pareto frontier. Complete missing 2025–2026 searches and distinguish first publication from current best-known status. | Every flagship has exact same-function baselines or an explicit unresolved comparator. Unresolved means no worldwide claim. |
| P0 — formal correctness | Implement the miter/compositional pipeline above before further large-circuit optimization. | Checked universal certificates for all eight SHA and three optimized permutation artifacts; certificates tied to release bytes. |
| P1 — small-core proof campaign | Fix unrestricted-AND CLI semantics; validate encoding completeness; attempt chi≤12 and Ascon≤16 with all relevant masks; independent DRAT/LRAT checking. | Either complete certificate bundles or explicitly limited upper-bound results. Allocate an initial 24-hour CPU pilot per hard query, then reassess proof growth and solver progress rather than promising success. |
| P1 — reproducible search | Bundle or pin/build `circuit-opt`, Kissat, seed artifacts, and archive revisions. Add explicit dependency/source/output options to historical drivers. | Clean-checkout recipe that regenerates selected exemplars and reruns the adversarial study. Distinguish artifact reproducibility from full search replay. |
| P1 — finish incumbents | Run the controlled two-hour/24-hour restart study; expand XOR windows and side-input pools; preserve target depth; keep equal-rank tensors and multiple polynomial plans. | Time-to-improvement curves, complete budgets, failure/timeout counts, and verified replacement artifacts. A timeout is not saturation. |
| P2 — method ablations | Compare no transport / transport only / transport plus resynthesis; compressed vs uncompressed SAT; side-input reuse on/off; several known linear heuristics; matched seeds and budgets. | Evidence identifying which component creates the gain and its cost, including unsuccessful instances. |
| P2 — application validity | For a hardware claim, synthesize with the same library, constraints, fan-out/buffering assumptions and tools. For MPC, measure AND count/depth consequences in a stated protocol. | Actual area/delay or end-to-end time/communication results. Logical depth and zero-NOT counts alone cannot substitute. |
| P3 — release audit | Independent checker implementation, external KATs, dependency licenses/attribution, frozen manifests, proof archive, final literature refresh, and clean reproduction. | All advertised proof and baseline comparisons pass; unresolved rows are qualified or excluded from the main claim. |

Start with CPUs. These search formulations do not demonstrate a GPU advantage. Do not purchase “massive compute” to compensate for a restricted search space or missing literature. Benchmark any proposed GPU kernel against equal-budget CPU runs with cost per verified improvement, including transfer and verification time. A faster heuristic still does not prove a lower bound.

Two source-level reproduction defects deserve explicit attention. Several modules set `ROOT` to the `src` directory and then expect `src/nist-circuits`, `src/rust-opt`, or `src/tools`; those dependencies are absent here. GF/poly construction paths use the external optimizer as part of their normal search, not merely as an optional cosmetic pass. The README's artifact-verification promise is met, but the stronger promise of a self-contained replayable optimizer campaign is not. Repair the interfaces and document which experiments require which external components.

**Release criterion:** every vulnerability above must be closed by evidence, or the affected claim must be narrowed or removed. There is no finite engineering checklist that guarantees nobody will ever improve these circuits. There is a clear checklist that prevents an informed referee from dismissing the paper for stale baselines, mismatched models, missing proofs, and unsupported rhetoric. The repository is much closer to satisfying that second objective than the proposed headline suggests.
