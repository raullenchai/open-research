#!/usr/bin/env python3
"""Fast, self-contained reviewer verification script (< 15s, Python 3 stdlib only).

Verifies all core mathematical claims, algebraic identities, concrete counterexamples,
weak-key byte-set cardinalities, and headline paper figures against the reference
ISO/IEC 18033-3 HIGHT cipher (`src/hight_cipher.py`) and archived experimental logs
(`results/*.json`).

Usage:
    python3 run_quick_verify.py
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC_DIR = ROOT / "src"
RES_DIR = ROOT / "results"
sys.path.insert(0, str(SRC_DIR))

import hight_cipher as hc  # noqa: E402


def mk_to_sk(mk: list[int]) -> list[int]:
    """Compute 128 round subkeys from ascending internal master key MK[0..15]."""
    sk = [0] * 128
    for i in range(8):
        for j in range(8):
            sk[16 * i + j] = (mk[(j - i) % 8] + hc.DELTA[16 * i + j]) & 0xFF
            sk[16 * i + j + 8] = (mk[8 + ((j - i) % 8)] + hc.DELTA[16 * i + j + 8]) & 0xFF
    return sk


def mk_index_for_sk(t: int) -> int:
    """Return master-key byte index j(t) appearing in SK[t] = MK[j(t)] + DELTA[t]."""
    i = t // 16
    r = t % 16
    if r < 8:
        return (r - i) % 8
    return 8 + ((r - 8 - i) % 8)


def exact_valid_sets(start: int, stop: int, dmk: list[int], dsk: list[int]) -> dict[int, list[int]]:
    """Exact Eq. (3) enumeration of subkey-compatible byte sets V_j over [start, stop)."""
    by_mk: dict[int, list[tuple[int, int]]] = {}
    for r in range(start, stop):
        for lane in range(4):
            t = 4 * r + lane
            j = mk_index_for_sk(t)
            if dmk[j] != 0:
                by_mk.setdefault(j, []).append((t, dsk[4 * (r - start) + lane]))
    out: dict[int, list[int]] = {}
    for j, conds in sorted(by_mk.items()):
        dj = dmk[j]
        valid = [
            v for v in range(256)
            if all((((v + hc.DELTA[t]) & 0xFF) ^ (((v ^ dj) + hc.DELTA[t]) & 0xFF)) == req for t, req in conds)
        ]
        out[j] = valid
    return out


def check_four_key_closure(valid_sets: dict[int, list[int]], dmk: list[int]) -> None:
    """Verify V_j is invariant under XOR with dmk[j] (four-key closure)."""
    for j, vals in valid_sets.items():
        s = set(vals)
        dj = dmk[j]
        assert all((v ^ dj) in s for v in vals), f"Closure failed on byte {j}"


def weak_key_log2(valid_sets: dict[int, list[int]]) -> float:
    prod = 1
    for vals in valid_sets.values():
        prod *= len(vals)
    return 8.0 * (16 - len(valid_sets)) + math.log2(prod)


def expand_ranges(spec: str) -> list[int]:
    """Parse Appendix A hex range notation such as '06--09, 16--19'."""
    out = []
    for part in spec.split(","):
        part = part.strip()
        if "--" in part:
            lo_s, hi_s = part.split("--")
            out.extend(range(int(lo_s, 16), int(hi_s, 16) + 1))
        else:
            out.append(int(part, 16))
    return out


# ---------------------------------------------------------------------------
# Check 1: ISO/IEC 18033-3 HIGHT KATs & LFSR Constants
# ---------------------------------------------------------------------------
def check_1_kats() -> None:
    vectors = [
        ("00112233445566778899aabbccddeeff", "0000000000000000", "00f418aed94f03f2"),
        ("ffeeddccbbaa99887766554433221100", "0011223344556677", "23ce9f72e543e6d8"),
        ("8905d40a3794f3e9f17917088f4fe388", "62c57e32180d6dd7", "dde47722312ebce4"),
    ]
    assert hc.DELTA[0] == 0x5A and hc.DELTA[127] == 0x5A and len(set(hc.DELTA[:127])) == 127
    for k_hex, p_hex, c_hex in vectors:
        cipher = hc.HIGHT(bytes.fromhex(k_hex))
        ct = cipher.encrypt(bytes.fromhex(p_hex))
        assert ct.hex() == c_hex, f"Encrypt KAT mismatch: {ct.hex()} != {c_hex}"
        pt = cipher.decrypt(ct)
        assert pt.hex() == p_hex, f"Decrypt KAT mismatch: {pt.hex()} != {p_hex}"
    # KISA Section 5.1 intermediate check
    k0 = bytes.fromhex(vectors[0][0])
    c0 = hc.HIGHT(k0)
    assert bytes(reversed(c0.sk[:4])).hex() == "e7135b59"
    st = [0] * 8
    hc.whiten(st, c0.wk[:4])
    assert bytes(reversed(st)).hex() == "0000001100220033"
    r1 = hc.round_range(st, k0, 0, 1)
    assert bytes(reversed(r1)).hex() == "00ce1138223f33e7"
    print("[PASS 1/6] All 3 ISO/IEC 18033-3 HIGHT KAT vectors (enc+dec), KISA round-0 state, and 128 LFSR constants.")


# ---------------------------------------------------------------------------
# Check 2: Exact Weak-Key Byte Sets (|V_j|) & Four-Key Closure
# ---------------------------------------------------------------------------
def check_2_weak_key_sets() -> None:
    f30 = json.loads((RES_DIR / "hight_30r_flagship.json").read_text())

    # 2a. Relay Family I baseline (0x58): E0=[2,15), E1=[19,31)
    e0_dmk, e0_dsk = f30["E0"]["dmk"], f30["E0"]["dsk"]
    e1_dmk, e1_dsk = f30["E1"]["dmk"], f30["E1"]["dsk"]
    vs_e0 = exact_valid_sets(2, 15, e0_dmk, e0_dsk)
    vs_e1_58 = exact_valid_sets(19, 31, e1_dmk, e1_dsk[:48])
    assert {j: len(v) for j, v in vs_e0.items()} == {0: 4, 4: 28, 12: 64}
    assert {j: len(v) for j, v in vs_e1_58.items()} == {3: 8, 7: 24, 15: 8}
    check_four_key_closure(vs_e0, e0_dmk)
    check_four_key_closure(vs_e1_58, e1_dmk)
    wk_p1_58 = weak_key_log2({**vs_e0, **vs_e1_58})
    assert abs(wk_p1_58 - 103.3923) < 1e-4, f"Relay Family I 0x58 size {wk_p1_58}"

    # 2b. Relay Family I upgrade (0xe8): [19,32) gives |V_15|=24 (2^104.9773); [19,31) gives |V_15|=32 (2^105.3923)
    e1_dmk_e8 = list(e1_dmk)
    e1_dmk_e8[15] = 0xE8
    vs_e1_e8_32 = exact_valid_sets(19, 32, e1_dmk_e8, e1_dsk)
    vs_e1_e8_31 = exact_valid_sets(19, 31, e1_dmk_e8, e1_dsk[:48])
    assert len(vs_e1_e8_32[15]) == 24 and len(vs_e1_e8_31[15]) == 32
    check_four_key_closure(vs_e1_e8_32, e1_dmk_e8)
    check_four_key_closure(vs_e1_e8_31, e1_dmk_e8)
    wk_p1_e8_32 = weak_key_log2({**vs_e0, **vs_e1_e8_32})
    wk_p1_e8_31 = weak_key_log2({**vs_e0, **vs_e1_e8_31})
    assert abs(wk_p1_e8_32 - 104.9773) < 1e-4
    assert abs(wk_p1_e8_31 - 105.3923) < 1e-4

    # 2c. Relay Family II Appendix A byte sets: verify cardinalities, four-key closure, and product sizes
    pair2_upper = [
        ((0x04, 0x7A, 0x0C), {
            3: expand_ranges(", ".join(f"{h:02x}--{h+1:02x}, {h+4:02x}--{h+5:02x}" for h in range(0, 256, 16))),
            7: expand_ranges("2a, 30, 4a, 50, aa, b0, ca, d0"),
            11: expand_ranges(", ".join(f"{h+4:02x}--{h+6:02x}, {h+8:02x}--{h+10:02x}" for h in range(0, 256, 16))),
        }, (64, 8, 96)),
        ((0x06, 0x0D, 0x02), {
            3: expand_ranges(", ".join(f"{h+2:02x}, {h+4:02x}" for h in range(0, 256, 16))),
            7: expand_ranges("00, 0d, 40, 4d, 80, 8d, c0, cd"),
            11: list(range(0, 256, 2)),
        }, (32, 8, 128)),
        ((0x10, 0xB8, 0x10), {
            3: expand_ranges("00--0a, 10--1a, 40--4a, 50--5a, 80--8a, 90--9a, c0--ca, d0--da"),
            7: expand_ranges("51, 69, d1, e9"),
            11: expand_ranges(", ".join(f"{h+0x0b:02x}--{h+0x0f:02x}" for h in range(0, 256, 16))),
        }, (88, 4, 80)),
    ]
    pair2_lower = [
        ((0x10, 0x98, 0x30), {
            0: expand_ranges(", ".join(f"{h+5:02x}--{h+7:02x}" for h in range(0, 256, 16))),
            4: expand_ranges("00--03, 18--1b, 40--43, 58--5b, 80--83, 98--9b, c0--c3, d8--db"),
            8: expand_ranges("10--15, 20--25, 50--55, 60--65, 90--95, a0--a5, d0--d5, e0--e5"),
        }, (48, 32, 48)),
        ((0x10, 0x98, 0xF0), {
            0: expand_ranges(", ".join(f"{h+5:02x}--{h+7:02x}" for h in range(0, 256, 16))),
            4: expand_ranges("00--03, 18--1b, 40--43, 58--5b, 80--83, 98--9b, c0--c3, d8--db"),
            8: expand_ranges("06--0e, 76--7e, 86--8e, f6--fe"),
        }, (48, 32, 36)),
    ]
    p2_sizes = []
    for (d3, d7, d11), vs_u, exp_u in pair2_upper:
        assert (len(vs_u[3]), len(vs_u[7]), len(vs_u[11])) == exp_u
        dmk_u = [0] * 16
        dmk_u[3], dmk_u[7], dmk_u[11] = d3, d7, d11
        check_four_key_closure(vs_u, dmk_u)
        for (d0, d4, d8), vs_l, exp_l in pair2_lower:
            assert (len(vs_l[0]), len(vs_l[4]), len(vs_l[8])) == exp_l
            dmk_l = [0] * 16
            dmk_l[0], dmk_l[4], dmk_l[8] = d0, d4, d8
            check_four_key_closure(vs_l, dmk_l)
            p2_sizes.append(weak_key_log2({**vs_u, **vs_l}))
    for target in (110.5363, 110.9513, 111.1699, 111.3399, 111.7549):
        assert any(abs(s - target) < 1e-4 for s in p2_sizes), f"Missing Relay Family II size {target} in {p2_sizes}"

    # 2d. Reduced-round GPU classes (23r/24r and 25r)
    vs7_gpu = [
        m for m in range(256)
        if (((m + hc.DELTA[84]) & 0xFF) ^ (((m ^ 0x20) + hc.DELTA[84]) & 0xFF)) == 0x20
    ]
    assert len(vs7_gpu) == 184
    dmk_gpu_l = [0] * 16
    dmk_gpu_l[3], dmk_gpu_l[7] = 0x0B, 0x20
    check_four_key_closure({3: list(range(256)), 7: vs7_gpu}, dmk_gpu_l)
    wk_gpu = weak_key_log2({**vs_e0, 7: vs7_gpu})
    assert abs(wk_gpu - 116.3309) < 1e-4, f"GPU 23r/24r class size {wk_gpu}"

    vs3_gpu25 = [
        m for m in range(256)
        if (((m + hc.DELTA[80]) & 0xFF) ^ (((m ^ 0x90) + hc.DELTA[80]) & 0xFF)) == 0xB0
        and sum(
            1 for u in range(256)
            if (((u + ((m + hc.DELTA[97]) & 0xFF)) & 0xFF) ^ ((u + (((m ^ 0x90) + hc.DELTA[97]) & 0xFF)) & 0xFF)) == 0x90
        ) == 128
    ]
    vs7_gpu25 = [
        m for m in range(256)
        if (((m + hc.DELTA[84]) & 0xFF) ^ (((m ^ 0x02) + hc.DELTA[84]) & 0xFF)) == 0x02
    ]
    dmk_gpu25_l = [0] * 16
    dmk_gpu25_l[3], dmk_gpu25_l[7] = 0x90, 0x02
    check_four_key_closure({3: vs3_gpu25, 7: vs7_gpu25}, dmk_gpu25_l)
    wk_gpu25 = weak_key_log2({**vs_e0, 3: vs3_gpu25, 7: vs7_gpu25})
    assert abs(wk_gpu25 - 114.8074) < 1e-4, f"GPU 25r class size {wk_gpu25}"

    print(
        f"[PASS 2/6] Exact weak-key sets & four-key closure: Relay Family I 0x58=2^{wk_p1_58:.4f}, "
        f"0xe8=2^{wk_p1_e8_32:.4f} ([19,31)=2^{wk_p1_e8_31:.4f}), Relay Family II 2^110.5363..2^111.7549, "
        f"GPU 23r/24r=2^{wk_gpu:.4f}, GPU 25r=2^{wk_gpu25:.4f}."
    )


# ---------------------------------------------------------------------------
# Check 3: Exact Residue Carry Obstruction Counterexample (Section 3.4)
# ---------------------------------------------------------------------------
def check_3_carry_obstruction() -> None:
    dmk7 = 0x03
    k_dsk = [
        k for k in range(256)
        if (((k + hc.DELTA[84]) & 0xFF) ^ (((k ^ dmk7) + hc.DELTA[84]) & 0xFF)) == 0x01
        and (((k + hc.DELTA[101]) & 0xFF) ^ (((k ^ dmk7) + hc.DELTA[101]) & 0xFF)) == 0x03
        and (((k + hc.DELTA[118]) & 0xFF) ^ (((k ^ dmk7) + hc.DELTA[118]) & 0xFF)) == 0x01
    ]
    assert hc.DELTA[101] == 4
    assert len(k_dsk) == 128
    res_dsk = sorted({((k + hc.DELTA[101]) & 0xFF) & 3 for k in k_dsk})
    assert res_dsk == [1, 2], f"Expected [1, 2], got {res_dsk}"

    sk_f0 = [
        sk for sk in range(256)
        if any((((u + sk) & 0xFF) ^ ((u + (sk ^ 0x03)) & 0xFF)) == 13 for u in range(256))
    ]
    assert len(sk_f0) == 128
    res_f0 = sorted({sk & 3 for sk in sk_f0})
    assert res_f0 == [0, 3], f"Expected [0, 3], got {res_f0}"
    assert set(res_dsk).isdisjoint(set(res_f0))

    print("[PASS 3/6] Exact F0 mod-4 residue carry obstruction: t in {84,101,118}, dMK[7]=3, {1,2} cap {0,3} = empty.")


# ---------------------------------------------------------------------------
# Check 4: Relay Family I Bottom-Whitening MK[2] Necessity Check (Section 4.1)
# ---------------------------------------------------------------------------
def check_4_mk2_necessity() -> None:
    f30 = json.loads((RES_DIR / "hight_30r_flagship.json").read_text())
    e1_dmk = f30["E1"]["dmk"]
    vs_e1 = exact_valid_sets(19, 31, e1_dmk, f30["E1"]["dsk"][:48])

    def dec_bot1(c: list[int], mk: list[int]) -> list[int]:
        """Undo final whitening and round 31 (no rotation at r=31)."""
        x = list(c)
        hc.whiten(x, mk[0:4], inverse=True)
        sk = mk_to_sk(mk)
        return hc.round_function(x, sk[124:128], inverse=True)

    rng = random.Random(20260401)
    n_trials = 1000
    mism_with_mk2 = 0
    mism_without_mk2 = 0

    for _ in range(n_trials):
        k0 = [rng.choice(vs_e1[j]) if j in vs_e1 else rng.randrange(256) for j in range(16)]
        k1 = [a ^ b for a, b in zip(k0, e1_dmk)]
        sk0, sk1 = mk_to_sk(k0), mk_to_sk(k1)
        # Start from Delta X(31) = 0 and encrypt round 31 + final whitening
        x31 = [rng.randrange(256) for _ in range(8)]
        c0 = hc.round_function(x31, sk0[124:128], inverse=False)
        hc.whiten(c0, k0[0:4], inverse=False)
        c1 = hc.round_function(x31, sk1[124:128], inverse=False)
        hc.whiten(c1, k1[0:4], inverse=False)

        # Keep {MK[2], MK[15]}, randomize all other 14 bytes -> must have 0 mismatches
        ka = [k0[j] if j in (2, 15) else rng.randrange(256) for j in range(16)]
        kb = [a ^ b for a, b in zip(ka, e1_dmk)]
        if dec_bot1(c0, ka) != dec_bot1(c1, kb):
            mism_with_mk2 += 1

        # Omit MK[2] (fix only MK[15], randomize MK[2]) -> ~75% mismatches
        kc = list(ka)
        kc[2] = rng.randrange(256)
        kd = [a ^ b for a, b in zip(kc, e1_dmk)]
        if dec_bot1(c0, kc) != dec_bot1(c1, kd):
            mism_without_mk2 += 1

    assert mism_with_mk2 == 0, f"Unexpected mismatch with MK[2]: {mism_with_mk2}"
    assert 680 <= mism_without_mk2 <= 820, f"Unexpected mismatch rate without MK[2]: {mism_without_mk2}/{n_trials}"
    print(
        f"[PASS 4/6] Relay Family I bottom-whitening MK[2] necessity: "
        f"with {{MK[2],MK[15]}}={mism_with_mk2}/{n_trials} mismatches; "
        f"without MK[2]={mism_without_mk2}/{n_trials} mismatches (~75%)."
    )


# ---------------------------------------------------------------------------
# Check 5: Relay Family II Algebraic T3.1--T3.4 MITM Equations (Section 4.2)
# ---------------------------------------------------------------------------
def check_5_pair2_mitm_equations() -> None:
    inv_f1 = [0] * 256
    for x in range(256):
        inv_f1[hc.F1_TABLE[x]] = x

    configs = [
        ((0x10, 0xB8, 0x10), 112),
        ((0x04, 0x7A, 0x0C), 28),
        ((0x06, 0x0D, 0x02), 18),
    ]
    rng = random.Random(20260402)
    total_checked = 0

    for (d3, d7, d11), del_v in configs:
        dmk0 = [0] * 16
        dmk0[3], dmk0[7], dmk0[11] = d3, d7, d11
        st0 = [0, 0, 0, 0, 0, 0, 0, del_v]
        for _ in range(200):
            k0 = [rng.randrange(256) for _ in range(16)]
            k1 = [a ^ b for a, b in zip(k0, dmk0)]
            sk0, sk1 = mk_to_sk(k0), mk_to_sk(k1)
            sa = [rng.randrange(256) for _ in range(8)]
            sb = [a ^ b for a, b in zip(sa, st0)]
            # Decrypt 3 rounds [0,3) + initial whitening
            pa, pb = list(sa), list(sb)
            for r in (2, 1, 0):
                pa = pa[1:] + pa[:1]
                pa = hc.round_function(pa, sk0[4 * r : 4 * r + 4], inverse=True)
                pb = pb[1:] + pb[:1]
                pb = hc.round_function(pb, sk1[4 * r : 4 * r + 4], inverse=True)
            hc.whiten(pa, k0[12:16], inverse=True)
            hc.whiten(pb, k1[12:16], inverse=True)

            assert pa[:4] == pb[:4], "Relay Family II top structure bytes P0..P3 must be equal"

            # T3.1: p7 ^ p7' = (F0(p6 ^ m15) + s3) ^ (F0(p6' ^ m15) + s3')
            m15 = k0[15]
            s3, s3p = sk0[3], sk1[3]
            lhs_t31 = pa[7] ^ pb[7]
            rhs_t31 = ((hc.F0_TABLE[pa[6] ^ m15] + s3) & 0xFF) ^ ((hc.F0_TABLE[pb[6] ^ m15] + s3p) & 0xFF)
            assert lhs_t31 == rhs_t31, "T3.1 failed"

            # Effective offset z = m14 + (F1(y3) ^ sk0[6]) where y3 = p3 ^ (F0(p2 ^ m13) + sk0[1])
            y3 = pa[3] ^ ((hc.F0_TABLE[pa[2] ^ k0[13]] + sk0[1]) & 0xFF)
            z = (k0[14] + (hc.F1_TABLE[y3] ^ sk0[6])) & 0xFF

            # T3.2: (p4 + z) ^ (p4' + z) = v
            x4a = (pa[4] + z) & 0xFF
            x4b = (pb[4] + z) & 0xFF
            assert (x4a ^ x4b) == del_v, "T3.2 failed"

            # T3.3: d = (F0(p4 + z) + s11) ^ (F0(p4' + z) + s11')
            s11, s11p = sk0[11], sk1[11]
            d = ((hc.F0_TABLE[x4a] + s11) & 0xFF) ^ ((hc.F0_TABLE[x4b] + s11p) & 0xFF)

            # T3.4: p6 ^ p6' = (F0(A) + s7) ^ (F0(A ^ d) + s7')
            # with A = p5 + (F1(p4 + m14) ^ s2)
            A = (pa[5] + (hc.F1_TABLE[(pa[4] + k0[14]) & 0xFF] ^ sk0[2])) & 0xFF
            Ap = (pb[5] + (hc.F1_TABLE[(pb[4] + k1[14]) & 0xFF] ^ sk1[2])) & 0xFF
            assert (A ^ Ap) == d, "A ^ A' != d"
            s7, s7p = sk0[7], sk1[7]
            rhs_t34 = ((hc.F0_TABLE[A] + s7) & 0xFF) ^ ((hc.F0_TABLE[A ^ d] + s7p) & 0xFF)
            assert (pa[6] ^ pb[6]) == rhs_t34, "T3.4 failed"

            # F1^{-1} recovery identity for MK[14]
            lhs_inv = inv_f1[((A - pa[5]) & 0xFF) ^ (((A ^ d) - pb[5]) & 0xFF)]
            rhs_inv = ((pa[4] + k0[14]) & 0xFF) ^ ((pb[4] + k0[14]) & 0xFF)
            assert lhs_inv == rhs_inv, "F1^{-1} recovery identity failed"
            total_checked += 1

    print(f"[PASS 5/6] Relay Family II algebraic T3.1--T3.4 MITM equations & F1^-1 identity: {total_checked}/{total_checked} exact.")


# ---------------------------------------------------------------------------
# Check 6: Cross-Check All Included JSON Logs Against Paper Headline Figures
# ---------------------------------------------------------------------------
def check_6_json_crosscheck() -> None:
    # 6a. Table 3: Fixed-key 256-key component measurements
    p29 = json.loads((RES_DIR / "hight_29r_platinum_verify.json").read_text())["results"]
    assert p29["E0_13r_2_15"]["hits"] == 6548 and p29["E0_13r_2_15"]["nz_keys"] == 256
    assert p29["EM_4r_15_19"]["hits"] == 23191799 and p29["EM_4r_15_19"]["nz_keys"] == 256
    assert p29["E1_12r_19_31"]["hits"] == 16516 and p29["E1_12r_19_31"]["nz_keys"] == 256

    # 6b. Section 3.3, Table 2, Table 4: Clustered 261-bridge hull & Low-Buffer Adaptive Boomerang ledger
    ch = json.loads((RES_DIR / "hight_32r_clustered_hull_results.json").read_text())
    s58 = ch["summary"]["baseline_0x58"]
    se8 = ch["summary"]["upgraded_0xe8"]
    assert abs(s58["subset_log2"] - 103.3923) < 1e-4
    assert abs(s58["clustered_total_minus_log2"] - 60.2407) < 1e-4
    assert abs(s58["ratio_clustered_over_single"] - 1.00004) < 1e-5
    assert abs(s58["bday_2_64_R_E0"] - 1.097172) < 1e-6
    assert abs(s58["bday_2_64_R_E1"] - 1.011007) < 1e-6
    assert abs(s58["unified_top5_smax"]["tau2"]["log2_T_total_with_B2_r27"] - 65.3367) < 1e-4
    assert abs(s58["unified_top5_smax"]["tau2"]["p_success"] - 0.4358) < 1e-4
    assert abs(s58["unified_top9_smax"]["tau2"]["log2_T_total_with_B2_r27"] - 65.2336) < 1e-4
    assert abs(se8["subset_log2"] - 104.9773) < 1e-4
    assert abs(se8["unified_top5_smax"]["tau2"]["log2_T_total_with_B2_r27"] - 65.5195) < 1e-4
    assert len(ch["cross_validations"]) == 4

    # 6c. Section 4.1 / Appendix B.2: Relay Family I unified 5 MB dependency & recall audit
    u5 = json.loads((RES_DIR / "hight_32r_unified_5mb_results.json").read_text())
    assert abs(u5["weak_key_class_log2"] - 103.3923) < 1e-4
    dep = u5["step2_dependency_and_minimality_proof"]
    assert all(v["mismatches_10k"] == 0 for v in dep.values() if isinstance(v, dict) and "mismatches_10k" in v)

    # 6d. Section 4.2 / Appendix B.3: Algebraic-MITM Rectangle Relay Family II corrected full-stream offline & streaming
    w111 = json.loads((RES_DIR / "hight_32r_wk111_streaming_results.json").read_text())
    rows_b = w111["step4_streaming_vs_offline_complexity"]
    assert len(rows_b) == 8
    offline_ts = sorted(r["best_offline_pairing"]["log2_T_total"] for r in rows_b)
    assert abs(offline_ts[0] - 63.6481) < 1e-4
    assert abs(offline_ts[1] - 63.6942) < 1e-4
    # Replace the archived post-(T3.2) charge by the full candidate stream.
    frontier, ram_costs, all_access_costs, table_eb = [], [], [], []
    for row in sorted((r for r in rows_b if r["span"] == [3, 31]),
                      key=lambda r: r["subset_log2"]):
        offline = row["best_offline_pairing"]
        n = 2 ** offline["log2_D_per_key"]
        k = 16  # Full shift support for stop 31.
        q_rect = k * k * n * n * 2 ** -64
        eq2_rate = 2 ** (-12 if row["dmk0"] == [6, 13, 2] else -10)
        arithmetic = 2 ** offline["log2_T_total"] + q_rect * (1 - eq2_rate) / 32
        frontier.append(round(math.log2(arithmetic), 4))
        # Algebraic A_RAM = Q_rect at rho_RAM = 1.
        ram_costs.append(math.log2(arithmetic + q_rect))
        all_accesses = 2*n + 2*k*n + 2*k*n*n*2**-64 + q_rect
        all_access_costs.append(math.log2(arithmetic + all_accesses))
        table_eb.append(2 ** offline["log2_M_blocks"] * 8 / 1e18)
    assert frontier == [63.9470, 64.0013, 64.6439, 65.0306, 65.0874], frontier
    assert [round(min(table_eb), 1), round(max(table_eb), 1)] == [88.7, 164.7]
    assert [round(min(ram_costs), 2), round(max(ram_costs), 2)] == [66.75, 68.46]
    assert [round(min(all_access_costs), 2), round(max(all_access_costs), 2)] == [67.65, 69.09]
    row_stream = [r for r in rows_b if r["span"] == [3, 31] and abs(r["subset_log2"] - 110.9513) < 1e-4][0]
    assert abs(row_stream["best_96GB_streaming"]["best_tau_row"]["log2_T_total_with_ext_tau"] - 64.0525) < 1e-4
    assert abs(row_stream["best_96GB_streaming"]["mem_struct_GB"] - 85.90) < 0.01

    # 6e. Section 4.2 / Table 1 / Appendix C.7: Multi-Tile Coverage Extension multi-tile dictionary
    td = json.loads((RES_DIR / "hight_32r_tile_dictionary_results.json").read_text())["summary"]
    assert td["high_success_5mb"]["K"] == 22079 and abs(td["high_success_5mb"]["cov_pct"] - 0.45193) < 1e-5
    assert td["practical_5mb"]["K"] == 29027 and abs(td["practical_5mb"]["cov_pct"] - 0.55617) < 1e-5
    assert td["relaxed_5mb"]["K"] == 39464 and abs(td["relaxed_5mb"]["cov_pct"] - 0.68996) < 1e-5
    assert td["relaxed_5mb"]["blind_100k_hits"] == 696

    # 6f. Section 3.1 / 3.4 / Appendix B.1: Path 1 relay, WK expansion, 21-partition sweep, and WK RK-ID ceilings
    p1r = json.loads((RES_DIR / "hight_path1_relay_boomerang_results.json").read_text())
    assert len(p1r["trails"]) > 0 and len(p1r["geometries"]) > 0
    wke = json.loads((RES_DIR / "hight_32r_wk_expansion_results.json").read_text())
    assert wke["task_b_multi_configuration_set_covering"]["f0_mod4_obstruction_proof"]["intersection_count"] == 0
    s60 = json.loads((RES_DIR / "hight_32r_sub60_relay_results.json").read_text())
    assert len(s60["part2_outer_tradeoff"]["partitions"]) == 21
    rkid = json.loads((RES_DIR / "hight_path2_wk_rk_id_results.json").read_text())["proven_round_ceilings"]
    assert rkid["standard_0_lin_w_wk_0"]["max_R_id"] == 22
    assert rkid["f0_lin_le_4_subkeys_w_wk_le_28"]["max_R_id"] == 23
    assert rkid["f0_lin_6_subkeys_w_wk_42"]["max_R_id"] == 24

    # 6g. Table 5 / results/hight_live_*.json: Live black-box CPU (16r/20r) and GPU (23r/24r/25r) recoveries
    lcpu = json.loads((RES_DIR / "hight_live_cpu_16r_20r_results.json").read_text())
    assert lcpu["local_r16_10keys"]["exact_matches"] == 10
    assert abs(lcpu["local_r16_10keys"]["mean_seconds_per_key"] - 6.5776) < 1e-4
    assert lcpu["m3_ultra_r16_10keys"]["exact_matches"] == 10
    assert abs(lcpu["m3_ultra_r16_10keys"]["mean_seconds_per_key"] - 3.7119) < 1e-4
    assert lcpu["m3_ultra_r20_5keys"]["exact_matches"] == 5
    assert abs(lcpu["m3_ultra_r20_5keys"]["mean_seconds_per_key"] - 19.5017) < 1e-4

    lgpu = json.loads((RES_DIR / "hight_live_gpu_23r_24r_results.json").read_text())
    assert lgpu["cipher_equivalence"]["random_roundtrips_checked"] == 1200
    assert lgpu["results"]["R=23"]["exact_128bit_matches"] == 3
    assert abs(lgpu["results"]["R=23"]["mean_wall_seconds"] - 355.55) < 0.01
    assert lgpu["results"]["R=24"]["exact_128bit_matches"] == 3
    assert abs(lgpu["results"]["R=24"]["mean_wall_seconds"] - 196.01) < 0.01

    # 6h. Contiguous 25-round [0, 25) live dual-GPU 128-bit recovery
    lgpu25 = json.loads((RES_DIR / "hight_live_gpu_25r_results.json").read_text())
    assert abs(lgpu25["weak_key_class_log2"] - 114.8074) < 1e-4
    assert lgpu25["cipher_equivalence"]["random_roundtrips_checked"] == 1500
    r25 = lgpu25["results"]["R=25"]
    assert r25["exact_128bit_matches"] == 3 and r25["keys_tested"] == 3
    assert abs(r25["mean_wall_seconds"] - 790.418) < 0.01
    fastest_25 = min(t["wall_total_seconds"] for t in r25["trials"])
    assert abs(fastest_25 - 683.475) < 0.01
    mean_q_25 = sum(t["total_oracle_evaluations"] for t in r25["trials"]) / len(r25["trials"])
    assert abs(math.log2(mean_q_25) - 42.0800) < 1e-4

    print(
        "[PASS 6/6] All 13 archived JSON logs match paper Tables 1--5 & Appendices A--C (execution traces: results/hight_live_*.json) "
        "(Low-Buffer Adaptive Boomerang 65.3367/65.2336/65.5195, Algebraic-MITM Rectangle offline post-(T3.2) baseline 63.6481 / pre-(T3.2) frontier 63.95--65.09, "
        "88.7--164.7 EB, A_RAM=Q_rect at rho_RAM=1: 2^66.75--2^68.46, "
        "Multi-Tile Coverage Extension 39,464 tiles, 16r/20r/23r/24r/25r live [25r: 3/3, mean 790.42s, fastest 683.48s])."
    )


def main() -> int:
    t0 = time.time()
    print("=" * 78)
    print("HIGHT FSE/ToSC Supplementary Artifact — Fast Self-Contained Verification")
    print("=" * 78)
    check_1_kats()
    check_2_weak_key_sets()
    check_3_carry_obstruction()
    check_4_mk2_necessity()
    check_5_pair2_mitm_equations()
    check_6_json_crosscheck()
    print("=" * 78)
    print(f"ALL 6 VERIFICATION SUITES PASSED in {time.time() - t0:.2f}s.")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
