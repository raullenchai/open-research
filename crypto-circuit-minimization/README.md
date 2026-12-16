# Cryptographic Circuit Minimization

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · **Manuscript:** [`paper/main.pdf`](paper/main.pdf) · [← Open Research Index](../README.md)

The v7.3 flagship SHA-256 records are **21,776 AND / 111,208 G / 94 NOT / AD 1,604 / GD 5,104** (fixed IV) and **22,246 AND / 114,376 G / 77 NOT / AD 1,607 / GD 5,165** (variable IV). Both are `UNIVERSALLY_EQUIVALENT`, with two-machine hybrid SAT/DRAT certification and independent C++17 ROBDD cross-verification on Apple M3 Ultra and Apple M4 Pro. Pure Tseitin SAT plus DRAT establishes 85.21%–85.29% of Fixed-IV and 85.84% of Variable-IV obligations; the remainder uses ROBDD assistance. See [proof provenance](reports/proof_provenance.json) for the machine-specific partitions.

Raw-NIST margins are **−609 / −386 AND** and −4,674 / −3,911 gates. After converged mockturtle resynthesis, matched NIST margins are **−520 / −327 AND** and −972 / −621 XAG nodes. Fixed IV saves 2.72% of raw-NIST ANDs. Variable IV is 26 ANDs below the documentary CCS 2017 threshold and 327 ANDs below Bristol Fashion. In the normalized Bristol basis, the original Variable-IV circuit uses 130,655 gates versus Bristol Fashion's 135,073 (−4,418 gates); interface and basis caveats remain as stated in the paper.

Both converged proposed SLP exports also have universal C++17 ROBDD certificates on Apple M2 Pro: [Fixed-IV](reports/independent-cpp-bdd/cpp_bdd_v4_fixed_converged.json) uses an exact affine/ROBDD bridge to the original circuit and proves that circuit against the SHA-256 reference in the same run; [Variable-IV](reports/independent-cpp-bdd/cpp_bdd_v4_var_converged.json) is proved directly against the reference. These certificates do not cover the subsequent Bristol lowering used by the [EMP protocol benchmark](reports/zk_gc_benchmark.json), which compares original proposed circuits with raw NIST and Bristol Fashion. The lowered circuits pass 32 deterministic vectors and EMP plaintext evaluation, without renewed DRAT/ROBDD certification. Half-Gates runtime deltas versus Bristol Fashion are −7.14% at N=256 and −1.06% at N=64; batched loopback wall-clock times versus raw NIST remain within small-sample variance.

Five new mechanisms are unit-shifted T1 with unit absorption in both consumers, direct W62/W63 schedule-to-T1 fusion, fixed-IV round-zero T1 bypass, fixed-IV round-63 IV4 absorption, and fixed-IV rounds 1–3 constant-bit extraction and d-shift absorption. For Fixed-IV/Variable-IV, the v3 to v4-base policy/polarity delta is -324/-346 gates and +3/0 ANDs; the five named mechanisms then save 126/24 ANDs and 258/60 gates. The combined change versus v3 is -123/-24 ANDs and -582/-406 gates. The historical three-factor ablation is preserved without claiming a five-factor ablation.

The 21,899-AND fixed-IV circuit remains non-dominated at GD 5,099 < 5,104. The 22,270-AND variable-IV circuit and its certificate were removed: v4 improves ANDs, gates and gate depth, with equal AND depth. The 111,216-gate vector-only fixed-IV variant remains for its GD 5,045; v4 beats its AND and gate counts with full DRAT certification.

A reproducible snapshot of Boolean circuits for nine cryptographic
primitive families, with independent offline verification. The portfolio contains
**77 strictly non-dominated verified project circuits and two local permutation baselines**. Gate counts describe
Boolean straight-line programs, not technology-mapped area or measured latency.
These are improvements against specified baselines, not claims of global optimality.

A = AND count; AD = AND depth; G = total gates; D = gate depth. XOR, XNOR, AND,
and NOT each cost one gate; wire aliases are free. Depth includes every saved gate.

| Track | Headline verified result | Scope / caveat |
|---|---|---|
| 2 · AES inverse | A35/AD3: 142 G/D29; 145/D26; 146/D24; 148/D23 | 145 G/D26 also saves gates; faster archive points remain |
| 3 · AES selector | A41/AD6: 149 G/D28; A40/AD6: 174 G/D23 | 149 G trades depth for gates; all 512 inputs checked |
| 4 · Other S-boxes | Camellia 107 G; ARIA S4 107 G; ARIA S2 108 G; SM4 111 G | Exhaustive; SM4 is three gates above the cited 108-gate figure |
| 5 · Linear maps | Khazad 363 XOR/D16; KLSW17 GF16 172/D11; Anubis/Clefia M0 96/D9 | Exact GF(2) proofs; 16 circuits, 14 distinct maps; archive comparison |
| 6 · GF multipliers | GF256: 36 A/110 G/D7; 36/112/D6; 27/118/D10 | Exhaustive; lower AND count can increase gates and depth |
| 7 · Polynomial multipliers | n18: 162 A/436 G/D8 or 162/433/D11 | Exact degree ≤2 proofs; n19/n20 gate savings increase depth |
| 8 · SHA-256 compression | Fixed IV: certified 21,776 A / 111,208 G; variable IV: certified 22,246 A / 114,376 G; additional depth/gate tradeoffs | Separate variants; strict NIST dominators; artifact-specific proof status below |
| 9 · Keccak / Ascon-p12 | 176,640 / 20,864 G, both zero NOT | Sampled standard-reference checks; local translation baselines |

## Offline verification

From this directory, run:

```sh
python3 -B verify_all_records.py
```

Python **3.9+**, standard library only. No installation, network access, optimizer,
external checkout, or accelerator is needed. The verifier reads all 79 packaged
circuits, including gzip files, checks the pinned inventory and decompressed
SHA-256 digests, recomputes metrics, requires zero literal constant operands,
and runs eight negative controls. Any failure produces a nonzero exit code.
It writes [reports/master_verification.json](reports/master_verification.json).
Hashes identify artifacts; functional correctness is checked separately.

Tracks 1–4 use complete standard truth tables (FIPS 197, RFC 3713, RFC 5794,
GB/T 32907). Track 5 uses the independently archived matrices in
[target_matrices.json](circuits/track5_mds_linear/target_matrices.json), including
zero affine offsets across all 14 retained linear maps. Track 6 checks all 2^(2n) field input pairs. Track 7 establishes the
structural degree bound and evaluates zero, singleton, and pair inputs, including
n20's extra input and cross terms. Tracks 8–9 use independent FIPS 180-4,
FIPS 202, and SP 800-232 references, with SHA-256 and SHA3-256 checks anchored to
`hashlib`. Their deterministic vectors are **not universal equivalence proofs**.

To additionally audit a local `usnistgov/Circuits` checkout:

```sh
python3 -B verify_all_records.py --nist-dir /path/to/Circuits
```

This checks the pinned 293-file archive inventory plus any additional files in
the audited categories, reads the archive's separate matrices, and recomputes
baseline comparisons. Two upstream AES files use literal zero; that exception is
reported for upstream files only. Standalone mode treats stored archive metrics
as documentary metadata and independently verifies every packaged circuit.
The latest run replaces the report; its `mode` identifies the scope.

## Methodology

**Pure-XOR SAT optimization.** Kissat searches bounded XOR networks over linear
windows. Coordinate compression reduces the independent signal basis before
encoding; side-input reuse exposes already available signals. Each accepted
replacement is checked for exact equivalence and evaluated for gate/depth tradeoffs.

**Frobenius × scalar transport.** The 8 Frobenius powers and 255 nonzero GF(256)
scalars give 2,040 representations. Affine transformations transport inversion
cores between AES, inverse AES, SM4, Camellia, and ARIA interfaces while preserving
the nonlinear topology. Linear resynthesis then explores the resulting cost surface.

**SHA-256.** Majority polarity choices eliminate explicit NOT gates in the selected
variable-IV circuits; sparse partial-prefix addition reduces critical dependencies
without paying for a full prefix network everywhere. Ripple and low-AD variants
remain separate tradeoffs. Zero NOT still permits XNOR.

**Keccak and Ascon.** The `chi_sat13` construction and cyclic-shift cancellation
reduce nonlinear-layer and diffusion overhead. Polarity propagation absorbs
complements into XNOR, yielding the saved zero-NOT variants.

The [source directory](src/) includes the eleven requested reusable modules and
their two Python helpers, `sat_window_opt.py` and `aes_invsbox_2040.py`.
The audit imports none of them. Search drivers preserve historical experiment
interfaces: rerunning SAT searches requires a supplied Kissat executable, and
some optional polishing/benchmark modes require the original `circuit-opt` binary
and explicit seed circuits or an archive checkout. Those search dependencies are
not needed to reproduce the verified results. The package does not promise to
replay the complete original search campaign.

## Evidence and hardware decision

[RESULTS_SUMMARY.md](RESULTS_SUMMARY.md) gives all artifact links, metrics,
tradeoffs, and proof boundaries. [SOTA_BENCHMARK.md](SOTA_BENCHMARK.md) separates
historical literature comparisons from independently verified archive results.
The pinned corpus records the original 103-artifact audit plus subsequent packaged additions. Dominated project points and upstream Square/AES/Mugi constructions are excluded from headlines. All retained project artifacts are non-dominated within the audited corpus, across all four metrics; no global optimality is claimed.

The lightweight audit checks 77 project records and 2 local baselines with zero literal operands. Twelve artifact-bound proof summaries include eleven universal certificates and the separate 21,943-AND / 111,216-G fixed-IV variant, which remains `INCOMPLETE` at `y133`. Four packaged negative controls verify full-circuit counterexamples. The two archived Sklansky certificates also remain `INCOMPLETE`. See [per-artifact evidence](paper/evidence.json); successful vectors do not upgrade proof status.

The [paper](paper/main.pdf) reports the v4 records and historical v3 baseline attribution and +360/+382 gate tradeoff. The new selector uses 174 G at D23 (−10 G versus the matched archive baseline); the n19 111-AND/560-gate point improves depth from 14 to 13.

The v7 headline certificates record two-machine hybrid-SAT verification and independent C++17 ROBDD cross-verification on Apple M3 Ultra and Apple M4 Pro. Exact checker and artifact hashes, proof-partition counts, and machine provenance are bound in [proof provenance](reports/proof_provenance.json). The pure-SAT subset has zero ROBDD lemmas; the assisted remainder relies on ROBDD equality checks. Per-batch CNF/DRAT files are not packaged, and local release checks do not replay DRAT.

The [stronger mockturtle baseline](reports/mockturtle_xag_resub_benchmark.json) uses `xag_resubstitution(max_pis=8, max_divisors=150)` plus `cut_rewriting(xag_complete, mc_cost)`. Final NIST AND counts remain 22,296/22,573; v4 remains 21,776/22,246. It reduces NIST XORs by 3,879/3,877 and v4 XORs by 2,579/2,558. All four outputs reach a metric fixed point after two rounds (identical counts and depths in rounds 1 and 2) and pass 4,096-vector simulation with seed `0x20261127`; all four exported netlists are now [packaged](circuits/track8_sha256/resub_exports/), with uncompressed hashes matching the benchmark. Both synthesized v4 outputs are universally certified by the C++17 ROBDD verifier; Fixed-IV uses an exact affine/ROBDD bridge to the original v4 circuit, which is itself proved against the SHA-256 reference in the same run, while Variable-IV is proved directly against the built-in SHA-256 reference. The NIST exports retain simulation evidence only. Exact input and verifier source hashes and build/run provenance are in the [Fixed-IV](reports/independent-cpp-bdd/cpp_bdd_v4_fixed_converged.json) and [Variable-IV](reports/independent-cpp-bdd/cpp_bdd_v4_var_converged.json) reports. The earlier [v3 XAG control](reports/mockturtle_xag_benchmark.json) and [ABC control](reports/abc_benchmark.json) remain historical measurements, not v4 runs.

Current release: `crypto-circuit-minimization-v7.3`, including converged-export certification and the EMP protocol evaluation. Both headline `v4` SHA-256 circuits (`21,776` Fixed-IV, `22,246` Variable-IV) carry genuine two-machine (`Apple M3 Ultra` + `Apple M4 Pro`) hybrid pure-SAT + `drat-trim` certificates (`85.21%–85.84%` pure Tseitin SAT with zero ROBDD lemmas) cross-verified 100% by the zero-shared-code clean-room C++17 complemented-edge ITE ROBDD verifier (historical source retained as `src/independent_bdd_verifier_v72.cpp`), with self-auditable deep-corruption witnesses. Global ODC, broader resynthesis, and full per-batch CNF/DRAT archives remain future work.

Public repository: https://github.com/raullenchai/research (`crypto_circuit_minimization/`).

New in v6.1: exact sequential v4 ablation and generator (with independent vector helper), post-resubstitution margins of 972/621 XAG nodes, and hashed CNF/DRAT column-cell evidence in `reports/column_cell_lower_bounds.json`. Local cell bounds leave global multi-round optimality open.

New in v7: `python3 -B src/sha256_v4.py --ablation` regenerates the
hashed, vector-verified sequential ablation (six fixed-IV rows, three variable-IV
rows, and three supplementary variable-IV rows). Deltas are order-dependent.
The fail-closed column-cell suite contains 14 instances: nine UNSAT results with
hashed, verified DRAT proofs and five SAT results with exhaustively checked
witnesses and no DRAT files. `python3 -B paper/check_sources.py` regenerates all
14 CNFs without a solver and compares their bytes with the packaged artifacts;
it also audits ablation integrity and baseline source hashes.
[Packaged synthesis baselines](src/baselines/README.md) include the pinned
mockturtle drivers, ABC driver, genlibs, and exact build/run instructions.

The [protocol evaluation](reports/zk_gc_benchmark.json) measures `emp-zk`
(QuickSilver) and `emp-sh2pc` (Half-Gates) on the original v4 and matched
raw NIST compression circuits, plus the Bristol Variable-IV baseline. It records
pinned commits, artifact hashes, correctness checks, timing and communication;
these measurements do not concern the converged resubstitution exports.
See the [benchmark instructions](src/baselines/zk_gc_bench/README.md) for
batch sizes, repetitions, lowering conventions, and measurement limitations.
