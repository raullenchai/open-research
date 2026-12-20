#!/usr/bin/env python3
"""
Zero-dependency offline verification suite for the char3-163 Q27 QPT artifact.

Verifies four independent claims using only the Python 3 standard library:
  1. Exact char3-163 supersingular curve & GF(3^163) / pentanomial I(x) algebra
     (n = 3^163 + 3^82 + 1, [n]G = O, [n]Q_pub = O, I(x) irreducible of degree 163).
  2. Byte-exact SHA-256 integrity of the precomputed 44,336-orbit 259-bit virtual log table
     (table/vlogs_char3_163_q27.bin), cached vlog(g_T), and field isomorphism data.
  3. 25/25 zero-oracle degree-7 Joux relation verification directly against the published
     44,336-orbit log table over F_{3^12}[x]/(I(x)), factoring each RHS polynomial from scratch.
  4. Full offline ECDSA-SHA256 (66-byte canonical low-s) verification of the ecdlp.live
     Global First Blood signature for handle "Raullen" on round 34973812 (no private key).
"""

import hashlib
import json
import pathlib
import random
import struct
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "src"))
from verify_curve_and_pairing import GF3m, Char3Curve, int_to_f3poly, f3poly_to_int

# Official char3-163 curve parameters (ecdlp.live)
M_DEG = 163
N_ORDER = 3**163 + 3**82 + 1
W6 = pow(3, 163, N_ORDER)
W6_POW = [pow(W6, k, N_ORDER) for k in range(6)]
GX_HEX = "00b6a3d9791b9d7f2ee23e0de066dab4918cf00d4f56862f3979caa1bceb076f4b"
GY_HEX = "041190ba85e1e8b886157b2c447ef74a9f682ce8228b435c8bacb6c4a13cac9d85"

EXPECTED_SHA256 = {
    "vlogs_char3_163_q27.bin": "0cfde25ce92392ef0d59b9fd65438587c17a89793b138956083d7e42fe5d567b",
    "vlog_gT_q27.bin": "05d391ba63ef852adcf14b83ea90159a768541db8956a53f682fc978ae4c0ee0",
    "iso_data_q27.json": "5aedbdd51abe21c0142dbf6e172db52c206f195e653573e547d7337280d61bda",
}

# 25 independent general degree-7 smooth Joux (b, c, d) triples (never used in matrix training)
TEST_TRIPLES = [
    (477845, 174783, 321351), (527862, 313704, 446288), (13735, 235401, 113550),
    (15238, 300691, 32489), (236938, 397798, 61336), (473229, 150014, 465921),
    (220803, 84356, 111570), (362719, 31656, 219398), (420184, 106165, 35945),
    (470271, 330741, 212649), (13354, 317020, 428155), (93621, 45800, 371044),
    (309515, 193267, 193058), (332009, 445702, 295819), (361657, 218194, 104066),
    (485587, 18428, 194551), (316281, 227507, 415978), (174573, 307073, 188906),
    (66474, 271644, 83640), (148962, 10722, 380138), (396945, 184314, 327015),
    (266218, 167077, 299667), (343406, 331341, 276624), (429562, 181570, 95014),
    (359547, 225208, 209975),
]


def build_f312_engine(prim):
    """Build exact F_{3^12} arithmetic + 12-fold Galois orbit table from primitive poly."""
    Q = 531441
    QM1 = Q - 1
    # 6-trit add/sub tables
    add6 = [[0] * 729 for _ in range(729)]
    sub6 = [[0] * 729 for _ in range(729)]
    tr6 = []
    for a in range(729):
        t = []
        x = a
        for _ in range(6):
            t.append(x % 3)
            x //= 3
        tr6.append(t)
    p3 = [1, 3, 9, 27, 81, 243]
    for a in range(729):
        ta = tr6[a]
        ra = add6[a]
        rs = sub6[a]
        for b in range(729):
            tb = tr6[b]
            s = d = 0
            for i in range(6):
                s += ((ta[i] + tb[i]) % 3) * p3[i]
                d += ((ta[i] - tb[i]) % 3) * p3[i]
            ra[b] = s
            rs[b] = d

    # Powers of primitive element z (degree 12)
    # Build linear multiplication matrix by z via trits -> fast loop over 531440 steps
    red = [(3 - prim[i]) % 3 for i in range(12)]
    nz_red = [(i, red[i]) for i in range(12) if red[i]]
    exp_t = [0] * (2 * QM1)
    log_t = [-1] * Q
    t = [1] + [0] * 11
    for i in range(QM1):
        val = (
            t[0] + 3 * (t[1] + 3 * (t[2] + 3 * (t[3] + 3 * (t[4] + 3 * (t[5]
            + 3 * (t[6] + 3 * (t[7] + 3 * (t[8] + 3 * (t[9] + 3 * (t[10] + 3 * t[11]))))))))))
        )
        exp_t[i] = val
        exp_t[i + QM1] = val
        log_t[val] = i
        top = t[11]
        for j in range(11, 0, -1):
            t[j] = t[j - 1]
        t[0] = 0
        if top:
            for j, rj in nz_red:
                t[j] = (t[j] + top * rj) % 3

    f27_els = [0] + [exp_t[i * (QM1 // 26)] for i in range(26)]

    # Build 12-fold Galois orbits under tau: a -> a^{3^7} (skipping F_81 U F_27)
    orb_id = [-2] * Q
    orb_pow = bytearray(Q)
    n_orbs = 0
    for a in range(Q):
        if orb_id[a] != -2:
            continue
        if a == 0:
            orb_id[0] = -1
            continue
        la = log_t[a]
        # a in F_81 iff 80*la == 0 mod QM1; a in F_27 iff 26*la == 0 mod QM1
        if (la * 80) % QM1 == 0 or (la * 26) % QM1 == 0:
            orb_id[a] = -1
            continue
        oid = n_orbs
        n_orbs += 1
        cur = a
        for k in range(12):
            if orb_id[cur] != -2:
                break
            orb_id[cur] = oid
            orb_pow[cur] = k % 6
            cur = exp_t[(log_t[cur] * 2187) % QM1]
    assert n_orbs == 44336, f"Expected 44336 orbits, got {n_orbs}"
    return add6, sub6, exp_t, log_t, f27_els, orb_id, orb_pow


def main():
    t0 = time.time()
    print("=== [1/4] char3-163 Supersingular Curve & Pentanomial Algebra Check ===")
    assert N_ORDER.bit_length() == 259
    assert (W6**6) % N_ORDER == 1 and (W6**2 - W6 + 1) % N_ORDER == 0
    F_t = GF3m(163, [(163, 1), (59, 2), (0, 1)])
    C = Char3Curve(F_t, -1, N_ORDER)
    G = (int_to_f3poly(int(GX_HEX, 16), 163), int_to_f3poly(int(GY_HEX, 16), 163))
    assert C.on_curve(G) and C.mul(N_ORDER, G) is None, "[n]G != O"

    # Verify pentanomial I(x) = x^163 + 2x^136 + 2x^109 + 2x^27 + 1 is irreducible over F_3
    F_x = GF3m(163, [(163, 1), (136, 2), (109, 2), (27, 2), (0, 1)])
    x_el = [0] * 163
    x_el[1] = 1
    cur = x_el
    for _ in range(163):
        cur = F_x.cube(cur)
    assert cur == x_el, "x^{3^163} != x mod I(x)"
    iso = json.loads((HERE / "table" / "iso_data_q27.json").read_text())
    alpha = iso["alpha_of_t"]
    a_pows = [F_x.one()]
    for _ in range(163):
        a_pows.append(F_x.mul(a_pows[-1], alpha))
    chk = F_x.add(F_x.add(a_pows[163], F_x.add(a_pows[59], a_pows[59])), F_x.one())
    assert chk == F_x.zero(), "alpha isomorphism root check failed"
    print(f"  PASS: char3-163 order n ({N_ORDER.bit_length()}b), [n]G = O, I_q27(x) irreducible & isomorphic.")

    print("\n=== [2/4] SHA-256 & Binary Integrity of Precomputed Q27 Virtual Log Table ===")
    for fname, exp_sha in EXPECTED_SHA256.items():
        data = (HERE / "table" / fname).read_bytes()
        got = hashlib.sha256(data).hexdigest()
        assert got == exp_sha, f"SHA-256 mismatch on {fname}: {got} != {exp_sha}"
    raw = (HERE / "table" / "vlogs_char3_163_q27.bin").read_bytes()
    magic, cnt = struct.unpack_from("<II", raw, 0)
    assert magic == 0xC3163027 and cnt == 44336
    prim = list(raw[8:21])
    ipoly = list(raw[21:185])
    assert len(raw) == 185 + cnt * 40
    vlogs = []
    for i in range(cnt):
        w0, w1, w2, w3, w4 = struct.unpack_from("<5Q", raw, 185 + i * 40)
        vlogs.append(w0 | (w1 << 64) | (w2 << 128) | (w3 << 192) | (w4 << 256))
    assert vlogs[0] == 1 and all(0 < v < N_ORDER for v in vlogs)
    print(f"  PASS: All 3 table artifacts SHA-256 verified | 44,336 non-zero 259-bit virtual logs loaded.")

    print("\n=== [3/4] 25/25 Zero-Oracle General Degree-7 Relation Verification Against Log Table ===")
    add6, sub6, exp_t, log_t, f27_els, orb_id, orb_pow = build_f312_engine(prim)
    QM1 = 531440

    def f_add(a, b):
        return add6[a // 729][b // 729] * 729 + add6[a % 729][b % 729]

    def f_sub(a, b):
        return sub6[a // 729][b // 729] * 729 + sub6[a % 729][b % 729]

    def f_mul(a, b):
        return 0 if (a == 0 or b == 0) else exp_t[log_t[a] + log_t[b]]

    def f_div(a, b):
        return 0 if a == 0 else exp_t[log_t[a] + QM1 - log_t[b]]

    def f_frob(a, k):
        return 0 if a == 0 else exp_t[(log_t[a] * k) % QM1]

    def poly_trim(p):
        while p and p[-1] == 0:
            p.pop()
        return p

    def poly_mod(a, m):
        a = list(a)
        dm = len(m) - 1
        inv_lc = 1 if m[dm] == 1 else exp_t[QM1 - log_t[m[dm]]]
        while len(a) - 1 >= dm:
            q = a[-1] if inv_lc == 1 else f_mul(a[-1], inv_lc)
            sh = len(a) - 1 - dm
            for j in range(dm):
                if m[j]:
                    a[sh + j] = f_sub(a[sh + j], f_mul(q, m[j]))
            a.pop()
            poly_trim(a)
        return a

    def poly_div(a, m):
        a = list(a)
        dm = len(m) - 1
        q = [0] * (len(a) - dm)
        inv_lc = 1 if m[dm] == 1 else exp_t[QM1 - log_t[m[dm]]]
        while len(a) - 1 >= dm:
            qc = a[-1] if inv_lc == 1 else f_mul(a[-1], inv_lc)
            sh = len(a) - 1 - dm
            q[sh] = qc
            for j in range(dm):
                if m[j]:
                    a[sh + j] = f_sub(a[sh + j], f_mul(qc, m[j]))
            a.pop()
            poly_trim(a)
        return poly_trim(q)

    def poly_gcd(a, b):
        while b:
            a, b = b, poly_mod(a, b)
        if a and a[-1] != 1:
            iv = exp_t[QM1 - log_t[a[-1]]]
            a = [f_mul(c, iv) for c in a]
        return a

    def poly_cube_mod(p, m):
        if not p:
            return []
        r = [0] * (3 * (len(p) - 1) + 1)
        for i, c in enumerate(p):
            if c:
                r[3 * i] = f_frob(c, 3)
        return poly_mod(r, m)

    def split_linear(f, rng):
        if len(f) <= 1:
            return []
        if len(f) == 2:
            return [f[0]]
        for _ in range(100):
            al = rng.randrange(1, 531441)
            be = rng.randrange(0, 531441)
            cur = [be, al]
            tr = list(cur)
            for _ in range(11):
                cur = poly_cube_mod(cur, f)
                if len(tr) < len(cur):
                    tr.extend([0] * (len(cur) - len(tr)))
                for i, c in enumerate(cur):
                    tr[i] = f_add(tr[i], c)
            poly_trim(tr)
            for sh in (0, 1, 2):
                ts = list(tr) if tr else [0]
                ts[0] = f_add(ts[0], sh)
                poly_trim(ts)
                g = poly_gcd(f, ts)
                if 1 < len(g) < len(f):
                    return split_linear(g, rng) + split_linear(poly_div(f, g), rng)
        raise RuntimeError("Berlekamp trace failed")

    def vlog_lin(a):
        oid = orb_id[a]
        return 0 if oid < 0 else (W6_POW[orb_pow[a]] * vlogs[oid]) % N_ORDER

    h0 = [2, 1, 0, 0, 0, 0, 0]
    h1 = [0, 0, 0, 0, 2, 2, 1]
    rng = random.Random(20261220)
    passed = 0
    for b, c, d in TEST_TRIPLES:
        b27, c27, d27 = f_frob(b, 27), f_frob(c, 27), f_frob(d, 27)
        ch = [f_add(f_mul(c, h0[i]), f_mul(d, h1[i])) for i in range(7)]
        ah = [f_add(h0[i], f_mul(b, h1[i])) for i in range(7)]
        R = [0] * 8
        for i in range(7):
            if ch[i]:
                R[i] = f_add(R[i], f_mul(b27, ch[i]))
                R[i + 1] = f_add(R[i + 1], ch[i])
            if ah[i]:
                R[i] = f_sub(R[i], f_mul(d27, ah[i]))
                R[i + 1] = f_sub(R[i + 1], f_mul(c27, ah[i]))
        Rt = poly_trim([f_frob(R[i], 19683) for i in range(8)])
        iv = exp_t[QM1 - log_t[Rt[-1]]]
        Rt = [f_mul(x, iv) for x in Rt]
        rhs_roots = split_linear(Rt, rng)
        assert len(rhs_roots) == len(Rt) - 1

        lhs_sum = vlog_lin(f_div(d, c)) if c != 0 else 0
        for u in f27_els:
            lc = f_sub(1, f_mul(u, c))
            if lc == 0:
                continue
            rn = f_div(f_sub(b, f_mul(u, d)), lc)
            lhs_sum = (lhs_sum + vlog_lin(rn)) % N_ORDER
        rhs_sum = 0
        for rn in rhs_roots:
            rhs_sum = (rhs_sum + vlog_lin(rn)) % N_ORDER
        assert (lhs_sum - 27 * rhs_sum) % N_ORDER == 0, "Relation check FAILED!"
        passed += 1
    print(f"  PASS: {passed}/{len(TEST_TRIPLES)} independent general degree-7 relations satisfy LHS - 27*RHS == 0 (mod n)!")

    print("\n=== [4/4] Offline ECDSA-SHA256 Verification of ecdlp.live First Blood Receipt ===")
    rec = json.loads((HERE / "records" / "first_blood_r34973812.json").read_text())
    Qpub = (
        int_to_f3poly(int(rec["publicKey"]["xHex"], 16), 163),
        int_to_f3poly(int(rec["publicKey"]["yHex"], 16), 163),
    )
    assert C.on_curve(Qpub) and C.mul(N_ORDER, Qpub) is None, "Qpub invalid!"
    sig_bytes = bytes.fromhex(rec["submission"]["signatureHex"])
    assert len(sig_bytes) == 66
    receipt = rec["serverResponse"]["receipt"]
    assert rec["serverResponse"]["ok"] is True
    assert receipt["curveId"] == "char3-163" and receipt["round"] == 34973812
    assert receipt["handle"] == rec["submission"]["handle"]
    assert receipt["verifiedBy"] == "bigint-char3"
    r_sig = int.from_bytes(sig_bytes[:33], "big")
    s_sig = int.from_bytes(sig_bytes[33:], "big")
    assert 1 <= r_sig < N_ORDER and 1 <= s_sig <= N_ORDER // 2, "Low-s range check failed!"
    msg = rec["submission"]["message"].encode("utf-8")
    z = int.from_bytes(hashlib.sha256(msg).digest(), "big")
    w = pow(s_sig, -1, N_ORDER)
    u1 = (z * w) % N_ORDER
    u2 = (r_sig * w) % N_ORDER
    R_ver = C.add(C.mul(u1, G), C.mul(u2, Qpub))
    assert R_ver is not None and (f3poly_to_int(R_ver[0]) % N_ORDER) == r_sig, "ECDSA verify FAILED!"
    print(f"  PASS: ECDSA-SHA256 signature valid for handle={rec['submission']['handle']} round={rec['round']} (receipt id={rec['serverResponse']['receipt']['id']}).")
    print(f"\nALL 4/4 CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
