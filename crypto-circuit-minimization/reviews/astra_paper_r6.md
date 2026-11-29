**Round-6 verdict — v6.1, `9879069`; tag resolves correctly.**

| Venue | Updated score | Verdict |
|---|---:|---|
| ePrint/arXiv | **9.5/10** (R5: 9.4) | **CONDITIONAL-GO** — confirm public release accessibility |
| IACR CiC | **8.3/10** (R5 combined: 7.8) | **CONDITIONAL-GO** — close reproducibility gaps below |
| TCHES | **8.0/10** (R5 combined: 7.8) | **NO-GO** — comparator reproducibility and experimental attribution remain insufficient |

**Audit of v6.1 upgrades**

- **(a) PASS: exact checker binding on BOTH 21,776 and 22,246.** Packaged checker hashes to `06d07bd12923cf048c6b5e6302b8725c974d78e793c906da0168de8c1107e1ed`; both certificates match. Circuit/certificate hashes reconcile; all **151/155 batches**, covering **19,255/19,776 obligations**, record UNSAT, DRAT verification and CNF auditing.
- **Replay qualification:** `independent_replay=true` is a disclosed maintainer annotation, not fresh verification. Source replay values were **false / absent**. This closes R5’s missing variable-IV checker identity, not independent ROBDD validation.
- **(b) PASS for packaging and final construction.** `src/sha256_v4.py` reproduces both headline netlists **byte-for-byte**; fresh independent vector checks pass **771/1,027 cases**.
- **Ablation remains partially reproducible:** JSON deltas reconcile: fixed **−32−6−27−24−37 = −126** from 21,902; variable **−18−6 = −24**. The paper correctly distinguishes 21,902 from archived v3’s 21,899. However, no mechanism switches or sequential-ablation driver reproduce intermediate rows.
- **(c) PASS for packaged evidence; DRAT replay not independently repeated.** All CNF/DRAT hashes and sizes match. I regenerated the three theorem CNFs identically in memory and inspected the unrestricted affine-selector encoding.
- Reported UNSAT budgets establish **≥3 ANDs** for `maj_s0_t1_cin_cs` and `ch_h_s1_cin_cs`, and **≥2** for `maj_plus_s0_t1`; stated constructions attain these bounds. Arbitrary redundant carry encoding is covered. These are **local cell optima**, not additive SHA-wide bounds.
- **(d) PASS:** post-resubstitution margins are correctly disclosed: **109,507−108,535 = 972** fixed-IV nodes; **112,362−111,741 = 621** variable-IV nodes. Complement-edge-free XAG nodes remain distinguished from physical gates.

**Remaining issues versus R5**

- Complete SHA CNF/DRAT/log bundles and independently implemented ROBDD verification remain absent.
- Resubstitution still lacks a pinned revision, executable driver, seeds, output netlists and logs; equivalence remains simulation-only.
- Deep-corruption evidence still supplies a verification flag without the actual counterexample/trace.
- Hardware timing overclaim is fixed: platform provenance is explicitly absent.
- Minor documentation defect: the generator docstring still assigns **−32 ANDs** to R63 absorption; the sequential report records **−24**.

**Audit scope:** all **184 manifest entries** match; source checks pass. No fresh SAT/DRAT/ROBDD replay or public-access verification was performed.
