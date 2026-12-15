#!/usr/bin/env python3
"""
Zero-dependency offline verifier for the MNT6-124 Precomputed Virtual Log Table
and ecdlp.live verification receipt (round 34829812, handle Raullen).

Checks:
  1. MNT6-124 curve & SexTNFS tower algebraic identities ([N]G == O, N | P^6 - 1).
  2. Offline ECDSA-SHA256 (IEEE P1363 low-s) verification of the ecdlp.live
     submission signature for Raullen (submission #3362, round 34829812).
  3. If vlogs.bin & col_map.bin are present in --table-dir (default: ./table):
     - Exact SHA-256 integrity checks.
     - 1000 / 1000 linear relation checks modulo N against verify_rels.bin.
"""

import argparse
import hashlib
import json
import struct
import sys
from pathlib import Path

# MNT6-124 curve parameters (ecdlp.live)
P = 0xE9A93C834234C2431400A30C6EB34C5
A = 0x73D4D36B842B49DD347B163BA234C45
B = 0x4D388CF2581CDBE8CDA76427C17882E
N = 0xE9A93C834234C246E64E13B4E5969B7
GX = 0x5
GY = 0x648A382F6F3D6663018F19F0A027C24
X_PARAM = -2202941387848489593
M_PARAM = 4 - 2 * X_PARAM  # 4405882775696979190
OMEGA6 = P % N

MAGIC_VLOGS = 0x564C4F47
MAGIC_COLMAP = 0x434D4150
MAGIC_VERIFY = 0x56524631

EXPECTED_SHA256 = {
    "vlogs.bin": "370f36b1f9f57ac6c820fd29c641767189cbea7cb858ed353b871dd3c5c24918",
    "col_map.bin": "2dc91e7b63e6c2c54f15ddc6dc3150ea8e0e7ca8d01a7d0adbf012f839b85e7b",
    "verify_rels.bin": "e1162ba84b2401dd0f085d93e026086c56bd7fe5e43c871c9fa2128011377f2b",
}


def ec_add(p1, p2):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P)) % P
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, P)) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def ec_mul(k, pt):
    res = None
    cur = pt
    while k > 0:
        if k & 1:
            res = ec_add(res, cur)
        cur = ec_add(cur, cur)
        k >>= 1
    return res


def decompress_point(hex_str: str):
    raw = bytes.fromhex(hex_str)
    prefix = raw[0]
    assert prefix in (2, 3) and len(raw) == 17
    x = int.from_bytes(raw[1:], "big")
    rhs = (pow(x, 3, P) + A * x + B) % P
    # P == 1 mod 4: Tonelli-Shanks
    q, s = P - 1, 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while pow(z, (P - 1) // 2, P) != P - 1:
        z += 1
    c = pow(z, q, P)
    t = pow(rhs, q, P)
    r = pow(rhs, (q + 1) // 2, P)
    m = s
    while t != 1:
        tt, i = t, 0
        while tt != 1:
            tt = (tt * tt) % P
            i += 1
        b = pow(c, 1 << (m - i - 1), P)
        r = (r * b) % P
        c = (b * b) % P
        t = (t * c) % P
        m = i
    if (r & 1) != (prefix & 1):
        r = P - r
    assert (r * r - rhs) % P == 0
    return (x, r)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_algebra():
    assert (GY * GY - (pow(GX, 3, P) + A * GX + B)) % P == 0
    assert ec_mul(N, (GX, GY)) is None
    assert (pow(OMEGA6, 2, N) - OMEGA6 + 1) % N == 0
    assert pow(P, 6, N) == 1
    assert (4 * X_PARAM * X_PARAM + 1) == P
    print("[PASS] 1/3 MNT6-124 curve & C_6 tower algebraic identities verified.")


def verify_ecdsa_receipt(record_path: Path):
    rec = json.loads(record_path.read_text())
    Q = decompress_point(rec["publicKeyHex"])
    assert ec_mul(N, Q) is None
    sig = bytes.fromhex(rec["signatureHex"])
    assert len(sig) == 32
    r = int.from_bytes(sig[:16], "big")
    s = int.from_bytes(sig[16:], "big")
    assert 1 <= r < N and 1 <= s <= N // 2
    # ECDSA-SHA256 truncated to bit_length(N) = 124 bits
    digest = int.from_bytes(hashlib.sha256(rec["message"].encode()).digest(), "big")
    e = digest >> (256 - N.bit_length())
    w = pow(s, -1, N)
    u1 = (e * w) % N
    u2 = (r * w) % N
    pt = ec_add(ec_mul(u1, (GX, GY)), ec_mul(u2, Q))
    assert pt is not None and (pt[0] % N) == r
    print(
        f"[PASS] 2/3 Offline ECDSA-SHA256 receipt verified for handle='{rec['handle']}' "
        f"(round={rec['round']}, submission_id={rec['submissionId']})."
    )


def verify_vlogs_table(table_dir: Path, skip_sha: bool = False):
    vpath = table_dir / "vlogs.bin"
    cpath = table_dir / "col_map.bin"
    rpath = table_dir / "verify_rels.bin"
    if not vpath.exists() or not cpath.exists():
        print(
            f"[SKIP] 3/3 {vpath} / {cpath} not found locally.\n"
            f"       Download & extract mnt6_124_vlogs_v1.tar.gz from GitHub Releases into {table_dir}/ "
            f"to run full 1000/1000 table verification."
        )
        return

    if not skip_sha:
        for fn, expected in EXPECTED_SHA256.items():
            fp = table_dir / fn
            if fp.exists():
                got = sha256_file(fp)
                assert got == expected, f"SHA-256 mismatch for {fn}: got {got}, expected {expected}"
        print("[PASS] SHA-256 checksums verified for vlogs.bin, col_map.bin, verify_rels.bin.")

    with open(vpath, "rb") as fv, open(cpath, "rb") as fc:
        magic_v, tot_cols_v, n_sm_v, n_known = struct.unpack("<4I", fv.read(16))
        magic_c, tot_cols_c, n_sm_c, _ = struct.unpack("<4I", fc.read(16))
        assert magic_v == MAGIC_VLOGS and magic_c == MAGIC_COLMAP
        assert tot_cols_v == tot_cols_c and n_sm_v == n_sm_c == 3
        sm_vlogs = [
            (hi << 64) | lo
            for lo, hi in (struct.unpack("<2Q", fv.read(16)) for _ in range(n_sm_v))
        ]
        known_mask = fv.read(tot_cols_v)
        vlogs_raw = fv.read(tot_cols_v * 16)

    with open(rpath, "rb") as fp:
        magic, n_rels, n_sm, _ = struct.unpack("<4I", fp.read(16))
        assert magic == MAGIC_VERIFY and n_sm == 3
        checked = 0
        for i in range(n_rels):
            _a0 = struct.unpack("<3q", fp.read(24))
            _a1 = struct.unpack("<3q", fp.read(24))
            (ne,) = struct.unpack("<I", fp.read(4))
            ents = [struct.unpack("<Ihh", fp.read(8)) for _ in range(ne)]
            sms = [
                (hi << 64) | lo
                for lo, hi in (struct.unpack("<2Q", fp.read(16)) for _ in range(n_sm))
            ]
            acc = 0
            for j in range(n_sm):
                acc = (acc + sms[j] * sm_vlogs[j]) % N
            for col, c0, c1 in ents:
                assert known_mask[col] != 0, f"Rel {i} references unknown col {col}"
                lo, hi = struct.unpack_from("<2Q", vlogs_raw, col * 16)
                v = (hi << 64) | lo
                acc = (acc + (c0 + c1 * OMEGA6) * v) % N
            assert acc == 0, f"Relation {i} failed modulo N (acc={acc})!"
            checked += 1

    print(
        f"[PASS] 3/3 Table verified: {n_known:,} known C_6 ideal virtual logs + {n_sm_v} SM vlogs; "
        f"{checked}/{n_rels} independent relations sum to 0 mod N!"
    )


def main():
    ap = argparse.ArgumentParser(description="Verify MNT6-124 precomputed virtual log table & receipt.")
    ap.add_argument("--table-dir", type=Path, default=Path(__file__).resolve().parent / "table")
    ap.add_argument("--skip-sha", action="store_true")
    args = ap.parse_args()
    root = Path(__file__).resolve().parent
    verify_algebra()
    verify_ecdsa_receipt(root / "records" / "submission_r34829812.json")
    verify_vlogs_table(args.table_dir, skip_sha=args.skip_sha)


if __name__ == "__main__":
    main()
