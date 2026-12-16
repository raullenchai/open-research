# MNT6-124 Precomputed Virtual Log Table (24.62M Ideals, 744-bit $\mathbb{F}_{p^6}^\times$)

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · [← Open Research Index](../README.md)

Publicly released precomputed discrete logarithm table (**24,623,467** $C_6$-orbit prime ideal virtual logs + 3 Schirokauer map constants + permanent base-point log $\text{vlog}(g_T)$) for the **MNT6-124** pairing-friendly elliptic curve ($p$ = 124-bit prime, $N$ = 124-bit prime subgroup order, embedding degree $k = 6$, target field $\mathbb{F}_{p^6}^\times$ of **744 bits**, ~**$2^{54}$** exTNFS complexity).

> **Scope of this release:** Only the precomputed virtual log table, algebraic/binary format specification, `ecdlp.live` verification receipt, and zero-dependency offline verifier are published here (no solver/sieving source code is included). With this table, any researcher can skip ~99% of the computation (sieving + sparse linear algebra) and recover any `MNT6-124` private key in minutes via individual-log descent.

### Live Verification on `ecdlp.live`
- **Curve**: [`mnt6-124`](https://ecdlp.live/curve/mnt6-124) (`round = 34829812`, `utcDate = 2026-12-15`)
- **Handle**: `Raullen` (`submission id = 3362`, **#2 Worldwide**)
- **Verification**: `verifiedBy = "bigint-weierstrass"` (no private key is disclosed; see [`records/submission_r34829812.json`](records/submission_r34829812.json))

---

## Download the Precomputed Table (688 MB compressed / 1.02 GB raw)

The binary table archive (`mnt6_124_vlogs_v1.tar.gz`) is hosted via GitHub Releases:

```bash
mkdir -p table
curl -L -o table/mnt6_124_vlogs_v1.tar.gz \
  https://github.com/raullenchai/open-research/releases/download/mnt6-124-vlogs-v1/mnt6_124_vlogs_v1.tar.gz
tar -xzf table/mnt6_124_vlogs_v1.tar.gz -C table/
python3 run_quick_verify.py
```

`run_quick_verify.py` (Python 3 stdlib only, zero GPU) verifies:
1. All MNT6-124 curve and $C_6$ tower algebraic identities ($[N]G = \mathcal{O}$, $N \mid p^6 - 1$, $p = 4x^2 + 1$).
2. Offline **ECDSA-SHA256 (IEEE P1363 low-$s$)** verification of the `ecdlp.live` signature for `Raullen` on `round = 34829812`.
3. Byte-exact **SHA-256** integrity of `vlogs.bin`, `col_map.bin`, and `verify_rels.bin`, followed by **1,000 / 1,000** independent linear relation checks modulo $N$.

### SHA-256 Checksums
```text
d0c39f2f352cb3e321699a9f78c92e6b3af0ac6882e946bc21643ea4efce855d  mnt6_124_vlogs_v1.tar.gz
370f36b1f9f57ac6c820fd29c641767189cbea7cb858ed353b871dd3c5c24918  vlogs.bin
2dc91e7b63e6c2c54f15ddc6dc3150ea8e0e7ca8d01a7d0adbf012f839b85e7b  col_map.bin
e1162ba84b2401dd0f085d93e026086c56bd7fe5e43c871c9fa2128011377f2b  verify_rels.bin
```

---

## Curve, Tower, and Precomputation Parameters

### 1. Curve Parameters (`mnt6-124`)
- $x = -2202941387848489593$
- $p = 4x^2 + 1 = \texttt{0xe9a93c834234c2431400a30c6eb34c5}$ (124 bits)
- $N = \texttt{0xe9a93c834234c246e64e13b4e5969b7}$ (124 bits, prime subgroup order)
- $E/\mathbb{F}_p: y^2 = x^3 + Ax + B$, with
  - $A = \texttt{0x73d4d36b842b49dd347b163ba234c45}$
  - $B = \texttt{0x4d388cf2581cdbe8cda76427c17882e}$
  - $G = (\texttt{0x5},\ \texttt{0x648a382f6f3d6663018f19f0a027c24})$

### 2. SexTNFS Tower ($K_{3,7} + \Phi_8$, $C_6$ Folding)
- **Base cubic field**: $K_3 = \mathbb{Q}(\alpha)$ with $h(\alpha) = \alpha^3 + \alpha^2 - 2\alpha - 1 = 0$ ($\Delta = 49$, cyclic Galois generator $\sigma(\alpha) = \alpha^2 - 2$ of order 3).
- **Tower polynomials over $K_3$**:
  - $M = 4 - 2x = 4405882775696979190$
  - $g$-side: $g(Z) = Z^2 - M$ (degree 2 over $K_3$, degree 6 over $\mathbb{Q}$)
  - $f$-side: $f(Z) = (Z^2 - 4)^2 + 1 = Z^4 - 8Z^2 + 17$ (degree 4 over $K_3$, degree 12 over $\mathbb{Q}$)
  - Target field: $T = \mathbb{F}_p[\alpha]/(h(\alpha))[Z]/(Z^2 - M) \cong \mathbb{F}_{p^6}$
- **$C_6$ Frobenius folding**:
  - $\omega_6 = p \bmod N$ ($\omega_6^2 - \omega_6 + 1 \equiv 0 \pmod N$)
  - $C_6$ action on split degree-1 ideals $(p, \alpha - r_\alpha, Z - r_Z)$: $(r_\alpha, r_Z) \mapsto (1 - r_\alpha - r_\alpha^2 \bmod p,\ -r_Z \bmod p)$, with canonical orbit representative chosen as the lexicographically smallest $(r_\alpha, r_Z)$.
- **Schirokauer map border (3 columns: $+L_g[3], -L_f[3], -L_f[9] \pmod N$)**:
  - `SM_vlog[0] = 0xba99288255062f53d7b8bb7fb68ba16` (`15501978141106822299752186005013707286`)
  - `SM_vlog[1] = 0x53c517d6ea901cae5dc3df8d40e54e2` (`6959330603382547099612201319209522402`)
  - `SM_vlog[2] = 0x3df28d12d1683e574eb4caa17d59f0d` (`5146394055832170400667847361817845517`)
- **Permanent base-point virtual log** (for Tate pairing $g_T = e(G, Q_2)$ bridged into $T$ via $\Psi$):
  - `vlog(g_T) = 0xcc52f8c73f33969a87f244729df9a267` (`16976515853751994057742574196035567783`)

### 3. Precomputation Summary
- **Sieving**: ~48–56 decentralized consumer RTX 4090 spot GPUs over a weekend → **29,847,890** unique relations ($B_G = 2^{28}, B_F = 2^{27}, L_G = 2^{31.5}, L_F = 2^{31.0}$).
- **Filtering & Linear Algebra**: 2-Core + SGE → **4,596,848 × 4,596,848** sparse system solved via CUDA Block Wiedemann on 8× B200 (the full matrix fits in `< 6 GB` VRAM and is also solvable entirely on consumer RTX 4090s) → **24,623,467** known $C_6$ ideal virtual logs.
- **Individual Log Descent**: ~9.2 min end-to-end (`~6 min` for any subsequent `MNT6-124` key).

---

## Binary Format Specification

### `vlogs.bin` (`524.0 MiB`)
- **Header** (`16 bytes`, `<4I`): `magic = 0x564C4F47`, `tot_cols = 32,319,605`, `n_sm = 3`, `n_known = 24,623,467`.
- **SM vlogs** (`n_sm × 16 bytes`, `<2Q` each): `(lo, hi)` forming 124-bit `sm_vlog = (hi << 64) | lo` mod $N$.
- **Known mask** (`tot_cols` bytes): `1` if virtual log is solved, `0` otherwise.
- **Virtual logs** (`tot_cols × 16 bytes`, `<2Q` each): `(lo, hi)` forming 124-bit `vlog = (hi << 64) | lo` mod $N$ for column `idx`.

### `col_map.bin` (`493.2 MiB`)
- **Header** (`16 bytes`, `<4I`): `magic = 0x434D4150`, `tot_cols = 32,319,605`, `n_sm = 3`, `reserved = 0`.
- **Entries** (`tot_cols × 16 bytes`, `<3I4B` each):
  - `uint32 p`, `uint32 rep_ra`, `uint32 rep_rz`: canonical $C_6$-orbit ideal representative.
  - `uint8 side` (`0` = $g$-side, `1` = $f$-side), `uint8 orbit_bits`, `uint8 in_2core`, `uint8 pad`.

### `verify_rels.bin` (`261.8 KiB`, included directly in `table/`)
- **Header** (`16 bytes`, `<4I`): `magic = 0x56524631`, `n_rels = 1000`, `n_sm = 3`, `reserved = 0`.
- **Records** (`n_rels` variable-length records):
  - `a0[3], a1[3]` (`6 × int64`, `<3q<3q`)
  - `uint32 ne` followed by `ne` entries `(uint32 col, int16 c0, int16 c1)` (`<Ihh`), representing $\mathbb{Z}[\omega_6]$ coefficient $c_0 + c_1 \omega_6 \pmod N$
  - `n_sm` SM coordinates `(uint64 lo, uint64 hi)` (`<2Q`)

---

## License

Released under the [Apache License 2.0](../LICENSE).
