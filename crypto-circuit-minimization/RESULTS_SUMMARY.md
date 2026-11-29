# Cryptographic circuit minimization — v6.1 results

The v6.1 flagship SHA-256 records are **21,776 AND / 111,208 G / 94 NOT / AD 1,604 / GD 5,104** (fixed IV) and **22,246 AND / 114,376 G / 77 NOT / AD 1,607 / GD 5,165** (variable IV). Both are `UNIVERSALLY_EQUIVALENT`, with 151/151 and 155/155 DRAT-verified batches, 19,255/19,255 and 19,776/19,776 UNSAT obligations, zero cut rejections, and certificate internal runtimes of 531.3 s and 512.3 s (variable-IV wall time reported separately as 537.6 s; hardware unrecorded).

Raw-NIST margins are **−609 / −386 AND** and −4,674 / −3,911 gates; XAG-hashed-NIST margins are **−520 / −327 AND**. Fixed IV saves 2.72% of raw-NIST ANDs. Variable IV is 26 ANDs below the documentary CCS 2017 threshold and 327 AND / 20,697 gates below Bristol Fashion (interface/basis caveats in the paper).

Five new mechanisms are unit-shifted T1 with unit absorption in both consumers, direct W62/W63 schedule-to-T1 fusion, fixed-IV round-zero T1 bypass, fixed-IV round-63 IV4 absorption, and fixed-IV rounds 1–3 constant-bit extraction and d-shift absorption. Together they save 123/24 ANDs and 582/406 gates versus v3. The historical three-factor ablation is preserved without claiming a five-factor ablation.

The 21,899-AND fixed-IV circuit remains non-dominated at GD 5,099 < 5,104. The 22,270-AND variable-IV circuit and its certificate were removed: v4 improves ANDs, gates and gate depth, with equal AND depth. The 111,216-gate vector-only fixed-IV variant remains for its GD 5,045; v4 beats its AND and gate counts with full DRAT certification.

The package contains **77 project artifacts and 2 local permutation baselines**. Every retained project circuit is non-dominated within the audited corpus under (AND, AND-depth, gates, gate-depth). This is a finite corpus claim, not an optimality or literature-priority claim.

Run `python3 -B verify_all_records.py` from this directory. The verifier checks exact bytes, zero literal operands, metrics, inventory, negative controls, function correctness and nondominance against the pinned [audited corpus](reports/audited_corpus.json). Comparator metrics are documentary in standalone mode; `--nist-dir PATH` additionally recomputes archive metrics.

Tracks 2–4 exhaust truth tables; Track 5 proves exact GF(2) maps and zero affine offsets; Track 6 exhausts field products; Track 7 uses degree ≤2 and all singleton/pair coefficients. Tracks 8–9 use deterministic standard-reference vectors in this lightweight audit. Separate universal certificate status is given below.

A = AND count; AD = AND depth; G = total physical AND/XOR/XNOR/NOT count; D = maximum gate depth. All gate types cost one; aliases are free.

The A46/A47 forward-AES and A47 inverse-AES points were removed as dominated. The upstream Square/AES/Mugi constructions are excluded from project headlines. Superseded selector, multiplier and SHA points are also removed; the corpus ledger preserves comparison provenance.

## 1. Forward AES (excluded dominated points)

No retained project headline.

## 2. Inverse AES

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| aes-invsbox | 35 | 3 | 142 | 29 | [circuit](circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g142-d29.circ.txt) |
| aes-invsbox | 35 | 3 | 145 | 26 | [circuit](circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g145-d26.circ.txt) |
| aes-invsbox | 35 | 3 | 146 | 24 | [circuit](circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g146-d24.circ.txt) |
| aes-invsbox | 35 | 3 | 148 | 23 | [circuit](circuits/track2_aes_invsbox/aes-invsbox-a35-ad3-g148-d23.circ.txt) |

## 3. AES selector

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| aes-sbox-sel | 41 | 6 | 149 | 28 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a41-ad6-g149-d28.circ.txt) |
| aes-sbox-sel | 41 | 6 | 150 | 26 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a41-ad6-g150-d26.circ.txt) |
| aes-sbox-sel | 41 | 6 | 163 | 21 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a41-ad6-g163-d21.circ.txt) |
| aes-sbox-sel | 40 | 7 | 151 | 28 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a40-ad7-g151-d28.circ.txt) |
| aes-sbox-sel | 40 | 6 | 162 | 35 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a40-ad6-g162-d35.circ.txt) |
| aes-sbox-sel | 36 | 6 | 186 | 28 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a36-ad6-g186-d28.circ.txt) |
| aes-sbox-sel | 36 | 6 | 190 | 26 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a36-ad6-g190-d26.circ.txt) |
| aes-sbox-sel | 40 | 6 | 174 | 23 | [circuit](circuits/track3_aes_sbox_sel/aes-sbox-sel-a40-ad6-g174-d23.circ.txt) |

The 174 G / D23 selector saves **10 gates** against the 184 G / D23 archive baseline at matched A40/AD6. Selector 0 is forward AES and 1 is inverse AES; all 512 inputs pass.

## 4. Other standardized S-boxes

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| sm4 | 32 | 7 | 111 | 25 | [circuit](circuits/track4_non_aes_sboxes/sm4-a32-ad7-g111-d25.circ.txt) |
| sm4 | 28 | 5 | 129 | 26 | [circuit](circuits/track4_non_aes_sboxes/sm4-a28-ad5-g129-d26.circ.txt) |
| sm4 | 28 | 4 | 138 | 33 | [circuit](circuits/track4_non_aes_sboxes/sm4-a28-ad4-g138-d33.circ.txt) |
| sm4 | 35 | 3 | 145 | 27 | [circuit](circuits/track4_non_aes_sboxes/sm4-a35-ad3-g145-d27.circ.txt) |
| camellia | 32 | 7 | 107 | 25 | [circuit](circuits/track4_non_aes_sboxes/camellia-a32-ad7-g107-d25.circ.txt) |
| camellia | 28 | 5 | 130 | 25 | [circuit](circuits/track4_non_aes_sboxes/camellia-a28-ad5-g130-d25.circ.txt) |
| camellia | 28 | 4 | 136 | 30 | [circuit](circuits/track4_non_aes_sboxes/camellia-a28-ad4-g136-d30.circ.txt) |
| camellia | 35 | 3 | 145 | 26 | [circuit](circuits/track4_non_aes_sboxes/camellia-a35-ad3-g145-d26.circ.txt) |
| aria2 | 32 | 7 | 108 | 30 | [circuit](circuits/track4_non_aes_sboxes/aria2-a32-ad7-g108-d30.circ.txt) |
| aria2 | 28 | 5 | 129 | 27 | [circuit](circuits/track4_non_aes_sboxes/aria2-a28-ad5-g129-d27.circ.txt) |
| aria2 | 28 | 4 | 138 | 30 | [circuit](circuits/track4_non_aes_sboxes/aria2-a28-ad4-g138-d30.circ.txt) |
| aria2 | 35 | 3 | 144 | 25 | [circuit](circuits/track4_non_aes_sboxes/aria2-a35-ad3-g144-d25.circ.txt) |
| aria4 | 32 | 7 | 107 | 28 | [circuit](circuits/track4_non_aes_sboxes/aria4-a32-ad7-g107-d28.circ.txt) |
| aria4 | 28 | 5 | 130 | 28 | [circuit](circuits/track4_non_aes_sboxes/aria4-a28-ad5-g130-d28.circ.txt) |
| aria4 | 28 | 4 | 136 | 28 | [circuit](circuits/track4_non_aes_sboxes/aria4-a28-ad4-g136-d28.circ.txt) |
| aria4 | 35 | 3 | 143 | 32 | [circuit](circuits/track4_non_aes_sboxes/aria4-a35-ad3-g143-d32.circ.txt) |

SM4 111 G remains three gates above the cited 108-gate literature figure; no priority is claimed.

## 5. Linear maps

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| Anubis+ClefiaM0 | 0 | 0 | 96 | 9 | [circuit](circuits/track5_mds_linear/Anubis+ClefiaM0-a0-ad0-g96-d9.circ.txt) |
| Anubis+ClefiaM0 | 0 | 0 | 98 | 8 | [circuit](circuits/track5_mds_linear/Anubis+ClefiaM0-a0-ad0-g98-d8.circ.txt) |
| Grostl | 0 | 0 | 409 | 12 | [circuit](circuits/track5_mds_linear/Grostl-a0-ad0-g409-d12.circ.txt) |
| Grostl | 0 | 0 | 410 | 11 | [circuit](circuits/track5_mds_linear/Grostl-a0-ad0-g410-d11.circ.txt) |
| KLSW17-M-4x4-GF16 | 0 | 0 | 34 | 12 | [circuit](circuits/track5_mds_linear/KLSW17-M-4x4-GF16-a0-ad0-g34-d12.circ.txt) |
| KLSW17-M-4x4-GF256 | 0 | 0 | 71 | 11 | [circuit](circuits/track5_mds_linear/KLSW17-M-4x4-GF256-a0-ad0-g71-d11.circ.txt) |
| KLSW17-M-4x4-GF256-inv | 0 | 0 | 77 | 7 | [circuit](circuits/track5_mds_linear/KLSW17-M-4x4-GF256-inv-a0-ad0-g77-d7.circ.txt) |
| KLSW17-M-8x8-GF16-0x13 | 0 | 0 | 172 | 11 | [circuit](circuits/track5_mds_linear/KLSW17-M-8x8-GF16-0x13-a0-ad0-g172-d11.circ.txt) |
| KLSW17-M-8x8-GF256 | 0 | 0 | 363 | 11 | [circuit](circuits/track5_mds_linear/KLSW17-M-8x8-GF256-a0-ad0-g363-d11.circ.txt) |
| Khazad | 0 | 0 | 363 | 16 | [circuit](circuits/track5_mds_linear/Khazad-a0-ad0-g363-d16.circ.txt) |
| LW16-4x4-GF256-inv-had | 0 | 0 | 86 | 5 | [circuit](circuits/track5_mds_linear/LW16-4x4-GF256-inv-had-a0-ad0-g86-d5.circ.txt) |
| SKOP15-8x8-GF16 | 0 | 0 | 169 | 17 | [circuit](circuits/track5_mds_linear/SKOP15-8x8-GF16-a0-ad0-g169-d17.circ.txt) |
| SKOP15-8x8-GF256 | 0 | 0 | 444 | 8 | [circuit](circuits/track5_mds_linear/SKOP15-8x8-GF256-a0-ad0-g444-d8.circ.txt) |
| Twofish | 0 | 0 | 111 | 7 | [circuit](circuits/track5_mds_linear/Twofish-a0-ad0-g111-d7.circ.txt) |
| Whirlpool+Maelstrom | 0 | 0 | 425 | 9 | [circuit](circuits/track5_mds_linear/Whirlpool+Maelstrom-a0-ad0-g425-d9.circ.txt) |
| WhirlwindM0 | 0 | 0 | 182 | 14 | [circuit](circuits/track5_mds_linear/WhirlwindM0-a0-ad0-g182-d14.circ.txt) |

## 6. GF multipliers

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| gf256-84310-mult | 36 | 1 | 110 | 7 | [circuit](circuits/track6_gf_multipliers/gf256-84310-mult-a36-ad1-g110-d7.ncff) |
| gf256-84310-mult | 36 | 1 | 112 | 6 | [circuit](circuits/track6_gf_multipliers/gf256-84310-mult-a36-ad1-g112-d6.ncff) |
| gf256-84310-mult | 27 | 1 | 118 | 10 | [circuit](circuits/track6_gf_multipliers/gf256-84310-mult-a27-ad1-g118-d10.ncff) |
| gf256-84310-mult | 27 | 1 | 124 | 7 | [circuit](circuits/track6_gf_multipliers/gf256-84310-mult-a27-ad1-g124-d7.ncff) |
| gf256-84310-mult | 31 | 1 | 130 | 6 | [circuit](circuits/track6_gf_multipliers/gf256-84310-mult-a31-ad1-g130-d6.ncff) |
| gf256-84310-mult | 35 | 1 | 120 | 7 | [circuit](circuits/track6_gf_multipliers/gf256-84310-mult-a35-ad1-g120-d7.ncff) |
| gf128-730-mult | 32 | 1 | 83 | 6 | [circuit](circuits/track6_gf_multipliers/gf128-730-mult-a32-ad1-g83-d6.ncff) |
| gf128-730-mult | 22 | 1 | 109 | 9 | [circuit](circuits/track6_gf_multipliers/gf128-730-mult-a22-ad1-g109-d9.ncff) |
| gf128-740-mult | 22 | 1 | 111 | 9 | [circuit](circuits/track6_gf_multipliers/gf128-740-mult-a22-ad1-g111-d9.ncff) |
| gf64-630-mult | 15 | 1 | 69 | 8 | [circuit](circuits/track6_gf_multipliers/gf64-630-mult-a15-ad1-g69-d8.ncff) |

## 7. Polynomial multipliers

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| poly18 | 162 | 1 | 436 | 8 | [circuit](circuits/track7_polymult/poly18-a162-ad1-g436-d8.ncff) |
| poly18 | 162 | 1 | 433 | 11 | [circuit](circuits/track7_polymult/poly18-a162-ad1-g433-d11.ncff) |
| poly18 | 102 | 1 | 527 | 14 | [circuit](circuits/track7_polymult/poly18-a102-ad1-g527-d14.ncff) |
| poly19 | 199 | 1 | 497 | 10 | [circuit](circuits/track7_polymult/poly19-a199-ad1-g497-d10.ncff) |
| poly20 | 208 | 1 | 522 | 10 | [circuit](circuits/track7_polymult/poly20-a208-ad1-g522-d10.ncff) |
| poly20 | 117 | 1 | 590 | 12 | [circuit](circuits/track7_polymult/poly20-a117-ad1-g590-d12.ncff) |
| poly16 | 144 | 1 | 351 | 7 | [circuit](circuits/track7_polymult/poly16-a144-ad1-g351-d7.ncff) |
| poly16 | 81 | 1 | 403 | 10 | [circuit](circuits/track7_polymult/poly16-a81-ad1-g403-d10.ncff) |
| poly19 | 111 | 1 | 560 | 13 | [circuit](circuits/track7_polymult/poly19-a111-ad1-g560-d13.ncff) |

## 8. SHA-256 compression

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| sha-fixed | 21942 | 1604 | 111430 | 5070 | [circuit](circuits/track8_sha256/sha-fixed-a21942-ad1604-g111430-d5070.slp.gz) |
| sha-fixed | 21961 | 1604 | 111357 | 5024 | [circuit](circuits/track8_sha256/sha-fixed-a21961-ad1604-g111357-d5024.slp.gz) |
| sha-fixed | 22366 | 1578 | 111939 | 4910 | [circuit](circuits/track8_sha256/sha-fixed-a22366-ad1578-g111939-d4910.slp.gz) |
| sha-fixed | 49175 | 529 | 152342 | 1370 | [circuit](circuits/track8_sha256/sha-fixed-a49175-ad529-g152342-d1370.slp.gz) |
| sha-variable | 22530 | 1595 | 114641 | 5051 | [circuit](circuits/track8_sha256/sha-variable-a22530-ad1595-g114641-d5051.slp.gz) |
| sha-variable | 50318 | 522 | 157698 | 1364 | [circuit](circuits/track8_sha256/sha-variable-a50318-ad522-g157698-d1364.slp.gz) |
| sha-fixed | 21943 | 1604 | 111216 | 5045 | [circuit](circuits/track8_sha256/sha256-input512-ripple-adaptive-phase-fused-last-no-dickson-a21943-ad1604-g111216-gd5045-xx89205-23458.slp.gz) |
| sha-fixed | 21899 | 1604 | 111790 | 5099 | [circuit](circuits/track8_sha256/sha256-input512-ripple-adaptive-v3-fused-last-e-no-dickson-a21899-ad1604-g111790-gd5099-xx89374-23133.slp.gz) |
| sha-variable | 22316 | 1607 | 114164 | 5136 | [circuit](circuits/track8_sha256/sha256-iv256+input512-ripple-adaptive-phase-fused-last-no-dickson-a22316-ad1607-g114164-gd5136-xx91848-23307.slp.gz) |
| sha-fixed | 21776 | 1604 | 111208 | 5104 | [circuit](circuits/track8_sha256/sha256-input512-ripple-v4-nextgen-a21776-ad1604-g111208-gd5104-xx89338-22220.slp.gz) |
| sha-variable | 22246 | 1607 | 114376 | 5165 | [circuit](circuits/track8_sha256/sha256-iv256+input512-ripple-v4-nextgen-a22246-ad1607-g114376-gd5165-xx92053-21976.slp.gz) |

Historical v3 fixed-IV attribution: NIST 22,385 → baseline 21,942 (−443) → complement 21,924 (−18) → rail 21,899 (−25) → fusion 21,899 (0). Variable-IV: 22,632 → 22,317 (−315) → 22,298 (−19) → 22,271 (−27) → 22,270 (−1). Incremental savings are exactly 43/47 ANDs and cost +360/+382 gates and +29/+38 depth levels. Historical minimum-AND and minimum-gate variants are separate artifacts; strict four-metric NIST dominators use partial-prefix arithmetic.

## 9. Keccak and Ascon permutations

| Function | A | AD | G | D | Artifact |
|---|---:|---:|---:|---:|---|
| keccak | 38400 | 24 | 176640 | 192 | [circuit](circuits/track9_permutations/keccak-a38400-ad24-g176640-d192.slp.gz) |
| keccak | 38400 | 24 | 261120 | 144 | [circuit](circuits/track9_permutations/keccak-a38400-ad24-g261120-d144.slp.gz) |
| ascon | 3840 | 12 | 20864 | 72 | [circuit](circuits/track9_permutations/ascon-a3840-ad12-g20864-d72.slp.gz) |

## Saved universal proof evidence

These statuses are bound to decompressed netlist hashes. The lightweight audit does not rerun these proofs.

| Artifact | AND | Gates | UNSAT / total | Seconds recorded | Status |
|---|---:|---:|---:|---:|---|
| fixedV4 | 21,776 | 111,208 | 19,255/19,255 | 531.3 | UNIVERSALLY_EQUIVALENT |
| fixedMin (v3 depth tradeoff) | 21,899 | 111,790 | 17,429/17,429 | 1064.9 | UNIVERSALLY_EQUIVALENT |
| fixedGate | 21,943 | 111,216 | incomplete | not recorded | INCOMPLETE |
| fixedStrict | 22,366 | 111,939 | 17,459/17,459 | 1083.8 | UNIVERSALLY_EQUIVALENT |
| variableMin | 22,246 | 114,376 | 19,776/19,776 | 512.3 | UNIVERSALLY_EQUIVALENT |
| variableGate | 22,316 | 114,164 | 17,792/17,792 | 1138.4 | UNIVERSALLY_EQUIVALENT |
| variableStrict | 22,530 | 114,641 | 17,856/17,856 | 1131.7 | UNIVERSALLY_EQUIVALENT |
| keccak | 38,400 | 176,640 | 38,400/38,400 | 388.2 | UNIVERSALLY_EQUIVALENT |
| ascon | 3,840 | 20,864 | 3,840/3,840 | 11.9 | UNIVERSALLY_EQUIVALENT |
| fixedV2Min | 21,942 | 111,430 | 17,461/17,461 | 1097.0 | UNIVERSALLY_EQUIVALENT |
| fixedCertifiedGate | 21,961 | 111,357 | 17,461/17,461 | 1071.5 | UNIVERSALLY_EQUIVALENT |
| keccakDepth | 38,400 | 261,120 | 38,400/38,400 | 362.9 | UNIVERSALLY_EQUIVALENT |

The smallest certified fixed-IV total-gate artifact now has 111,208 gates. The 111,216-gate variant remains `INCOMPLETE` at `y133`; the archived Sklansky certificates also remain incomplete. Four packaged negative controls have verified full-circuit counterexamples.

See [paper/main.pdf](paper/main.pdf), [build commands](paper/BUILD.txt), and [evidence](paper/evidence.json).

All **11/11 certified large circuits** have 100% DRAT-checked UNSAT batches and zero rejected cuts. Nine retained v5 certificates explicitly record independent replay with checker `64e1acf8f3112adb1112f2e237e7b7fc6ed92659862e8b8bc15fa543e3cdd953`, retained as `src/formal_equiv_cec_v5.py`.

Both v4 certificates now bind to the exact packaged checker `06d07bd12923cf048c6b5e6302b8725c974d78e793c906da0168de8c1107e1ed` and record maintainer-attested archived independent replay. Source-certificate hashes and annotation provenance are retained. No fresh replay occurred during packaging. DRAT validates strengthened SAT miters; exact ROBDD Shannon lemmas remain trusted.

The [stronger mockturtle baseline](reports/mockturtle_xag_resub_benchmark.json) uses `xag_resubstitution(max_pis=8, max_divisors=150)` plus `cut_rewriting(xag_complete, mc_cost)`. Final NIST AND counts remain 22,296/22,573; v4 remains 21,776/22,246. It reduces NIST XORs by 3,879/3,877 and v4 XORs by 2,579/2,558. All four outputs pass 1,024-vector simulation; synthesized outputs are not universally certified. The earlier [v3 XAG control](reports/mockturtle_xag_benchmark.json) and [ABC control](reports/abc_benchmark.json) remain historical measurements, not v4 runs.

Release reference: `crypto-circuit-minimization-v6.1`. Local packaging ran no SAT/search and performed no commit or push. Global ODC, broader resynthesis, independent BDD replay and complete CNF/proof/log release remain future work.

The exact sequential v4 ablation is packaged in `reports/v4_ablation.json`, with its generator in `src/sha256_v4.py`. Post-resubstitution margins are 972/621 XAG nodes, compared with raw-NIST physical gate margins of 4,674/3,911. `reports/column_cell_lower_bounds.json` records archived per-column lower bounds and positive controls, binding packaged CNF/DRAT files by SHA-256. These local bounds do not imply global optimality.
