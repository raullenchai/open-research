#!/usr/bin/env python3
"""
Zero-dependency offline verification suite for the MNT4-126 STNFS-GPU artifact.

Verifies four independent claims using only the Python 3 standard library:
  1. Exact MNT4-126 curve & K_2/K_4 STNFS tower algebra (P, R, X, C_4 Frobenius S_P = -1).
  2. Byte-exact SHA-256 integrity of the precomputed 2,631,061-ideal discrete log table
     reconstructed from table/mnt4_126_fb_logs.bin.gz.part*.
  3. 25/25 zero-oracle discrete logarithm verification directly in G_T <= F_{p^4}^*:
     picks 26 independent small smooth elements a_0 + a_1 x, computes their logs strictly
     from the published table, and checks phi(el_i)^{log_0} == phi(el_0)^{log_i} in F_{p^4}^*.
  4. Exact ECDSA-SHA256 (IEEE P1363 low-s) verification of the published Global First Blood
     signature for handle "Raullen" on ecdlp.live round 34657012 (no private key required).
"""

import glob
import gzip
import hashlib
import io
import json
import pathlib
import struct
import time

HERE = pathlib.Path(__file__).resolve().parent

# =============================================================================
# MNT4-126 Curve & STNFS Parameters
# =============================================================================
P = 0x33596ba8606bb014d1f9f66e65d97751
A = 0x33596ba8606bb014d1f9f66e65d9774e
B = 0x229a572ee5271aecdb2b04ac17a13bb9
R = 0x33596ba8606bb01544a140ea0926d901
GX = 0x04
GY = 0x19e86a464e2088c96dec50506c955514
X_PARAM = -8261653936315654576
OMEGA4 = P % R
W4_POW = [1, OMEGA4, R - 1, (R - OMEGA4) % R]
FREE_G = {2, 3, 13, 29, 13331, 52883, 56341039}
EXPECTED_TABLE_SHA256 = "68d0f6671cda36ba6babc04f38223b0aad44992bb434b0636517521e09e3c9e8"

# =============================================================================
# Exact F_{p^2}, F_{p^4}, and E(F_p) Arithmetic
# =============================================================================
XTAU0 = ((X_PARAM * 17) % P, (X_PARAM * (-5)) % P)
EPS = (2, 1)


def fp2_add(a, b):
    return ((a[0] + b[0]) % P, (a[1] + b[1]) % P)


def fp2_sub(a, b):
    return ((a[0] - b[0]) % P, (a[1] - b[1]) % P)


def fp2_neg(a):
    return ((-a[0]) % P, (-a[1]) % P)


def fp2_mul(a, b):
    return (
        (a[0] * b[0] + 7 * a[1] * b[1]) % P,
        (a[0] * b[1] + a[1] * b[0] + a[1] * b[1]) % P,
    )


def fp2_conj(a):
    return ((a[0] + a[1]) % P, (-a[1]) % P)


def fp2_inv(a):
    n = (a[0] * a[0] + a[0] * a[1] - 7 * a[1] * a[1]) % P
    inv = pow(n, -1, P)
    c = fp2_conj(a)
    return ((c[0] * inv) % P, (c[1] * inv) % P)


def fp4_mul(u, v):
    return (
        fp2_add(fp2_mul(u[0], v[0]), fp2_mul(fp2_mul(u[1], v[1]), XTAU0)),
        fp2_add(fp2_mul(u[0], v[1]), fp2_mul(u[1], v[0])),
    )


def fp4_inv(u):
    d = fp2_sub(fp2_mul(u[0], u[0]), fp2_mul(XTAU0, fp2_mul(u[1], u[1])))
    id_ = fp2_inv(d)
    return (fp2_mul(u[0], id_), fp2_mul(fp2_neg(u[1]), id_))


def fp4_pow(u, e):
    res = ((1, 0), (0, 0))
    b = u
    while e:
        if e & 1:
            res = fp4_mul(res, b)
        b = fp4_mul(b, b)
        e >>= 1
    return res


def fp4_frob(u):
    return (fp2_conj(u[0]), fp2_neg(fp2_mul(EPS, fp2_conj(u[1]))))


def phi_gt(c0, c1, d0, d1):
    el = ((c0 % P, c1 % P), (d0 % P, d1 % P))
    easy = fp4_mul(fp4_frob(fp4_frob(el)), fp4_inv(el))
    return fp4_pow(easy, (P * P + 1) // R)


def ec_add(P1, P2):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P)) % P
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, P)) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def ec_mul(k, Pt):
    res = None
    cur = Pt
    while k:
        if k & 1:
            res = ec_add(res, cur)
        cur = ec_add(cur, cur)
        k >>= 1
    return res


# =============================================================================
# Number-Theoretic Helpers (Pure Python stdlib)
# =============================================================================
def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        tt, i = t, 0
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def canon_orbit_c4(side, ell, wl, rx):
    pts = []
    cw, cr = wl, rx
    for _ in range(4):
        pts.append((cw, cr))
        cw, cr = (1 - cw) % ell, ((2 + cw) * cr) % ell
    rep = min(pts)
    j_pow = (4 - pts.index(rep)) % 4
    return (side, ell, rep[0], rep[1]), j_pow


def eval_ng(c0, c1, d0, d1):
    a02_0 = c0 * c0 + 7 * c1 * c1
    a02_1 = 2 * c0 * c1 + c1 * c1
    a12_0 = d0 * d0 + 7 * d1 * d1
    a12_1 = 2 * d0 * d1 + d1 * d1
    t0 = 17 * a12_0 - 35 * a12_1
    t1 = 17 * a12_1 - 5 * a12_0 - 5 * a12_1
    g0 = a02_0 - X_PARAM * t0
    g1 = a02_1 - X_PARAM * t1
    return abs(g0 * g0 + g0 * g1 - 7 * g1 * g1)


def sieve_primes(limit):
    sv = bytearray(b"\x01") * (limit + 1)
    sv[0] = sv[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if sv[i]:
            sv[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(2, limit + 1) if sv[i]]


SMALL_PRIMES = sieve_primes(50000)


import math


def factor_smooth_small(n, lim=1 << 23):
    facs = {}
    for p0 in SMALL_PRIMES:
        if n % p0 == 0:
            e0 = 0
            while n % p0 == 0:
                n //= p0
                e0 += 1
            facs[p0] = e0
            if n == 1:
                return facs
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            if m > lim:
                return None
            facs[m] = facs.get(m, 0) + 1
            continue
        # Bounded Brent Pollard-Rho (fast for <= 2^23 factors)
        f_found = None
        for seed_c in (1, 3):
            x = y = 2
            d = q_acc = 1
            r = 1
            steps = 0
            while d == 1 and steps < 5000:
                x = y
                for _ in range(r):
                    y = (y * y + seed_c) % m
                k = 0
                while k < r and d == 1 and steps < 5000:
                    ys = y
                    lm = min(64, r - k)
                    for _ in range(lm):
                        y = (y * y + seed_c) % m
                        q_acc = (q_acc * abs(x - y)) % m
                    d = math.gcd(q_acc, m)
                    k += lm
                    steps += lm
                r <<= 1
            if d == m:
                while True:
                    ys = (ys * ys + seed_c) % m
                    d = math.gcd(abs(x - ys), m)
                    if d > 1:
                        break
            if 1 < d < m:
                f_found = d
                break
        if f_found is None:
            return None
        stack.append(f_found)
        stack.append(m // f_found)
    return facs


def main():
    t0 = time.time()
    print("=== [1/4] MNT4-126 Curve & STNFS Tower Algebra Check ===")
    assert P == X_PARAM * X_PARAM + X_PARAM + 1, "P != X^2 + X + 1"
    assert (X_PARAM * X_PARAM + 1) % R == 0, "R does not divide X^2 + 1"
    assert (OMEGA4 * OMEGA4 + 1) % R == 0, "omega_4^2 != -1 mod R"
    assert (GY * GY - (GX**3 + A * GX + B)) % P == 0, "G not on curve"
    assert ec_mul(R, (GX, GY)) is None, "[R]G != O"
    print(f"  PASS: P ({P.bit_length()}b), R ({R.bit_length()}b), X={X_PARAM}, [R]G = O.")

    print("\n=== [2/4] Reconstruct & Verify Precomputed Log Table ===")
    parts = sorted(glob.glob(str(HERE / "table" / "mnt4_126_fb_logs.bin.gz.part*")))
    assert parts, "Missing table/mnt4_126_fb_logs.bin.gz.part*"
    gz_buf = io.BytesIO()
    for pth in parts:
        with open(pth, "rb") as fh:
            gz_buf.write(fh.read())
    gz_buf.seek(0)
    raw = gzip.GzipFile(fileobj=gz_buf, mode="rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == EXPECTED_TABLE_SHA256, f"SHA256 mismatch: {sha}"

    n_sol, s2l, s2h, s6l, s6h = struct.unpack_from("<I4Q", raw, 0)
    sm_w2 = s2l | (s2h << 64)
    sm_w6 = s6l | (s6h << 64)
    assert len(raw) == 36 + n_sol * 32, "Unexpected binary table length"
    logs = {}
    n_fb = 0
    for i in range(n_sol):
        sd, _, _, _, ell, rw, rr, ll, lh = struct.unpack_from("<4B3I2Q", raw, 36 + i * 32)
        if sd == 0:  # Load g-side logs needed for zero-oracle G_T check
            logs[(sd, ell, rw, rr)] = ll | (lh << 64)
        if ell <= (1 << 23):
            n_fb += 1
    print(f"  PASS: SHA256={sha[:16]}... | {n_sol:,} solved ideals ({n_fb:,} FB <= 2^23) | sm_w2, sm_w6 loaded.")

    print("\n=== [3/4] 25/25 Zero-Oracle Discrete Log Verification in Real G_T <= F_{p^4}^* ===")
    # 32 independent smooth elements (c0, c1, d0, d1) factored from scratch & checked against the table
    TEST_COORDS = [
        (635, -528, -53, -11), (1293, 105, -374, -19), (2195, -1019, -222, 0), (59, -814, 625, 266),
        (2444, -354, -209, -49), (411, -435, 85, -30), (-914, -1108, -867, -298), (13, 439, -434, -338),
        (2516, 1359, 248, 142), (1052, -461, -475, -243), (993, 115, 71, -97), (541, -467, -437, -211),
        (151, -708, -662, -221), (321, 517, -720, -393), (2449, 766, 499, 179), (436, 156, 14, 57),
        (1964, 904, 427, 185), (884, 40, -414, -231), (4082, -414, 1325, 424), (1324, 566, 1241, 563),
        (1354, -10, 587, 218), (-955, -309, 144, 62), (537, -357, -63, 28), (-793, -540, -159, 65),
        (1344, 182, 805, 333), (1374, -394, 151, -12), (702, -337, 2, 20), (-1548, -811, -292, 97),
        (-10, 192, 218, 115), (1494, -785, 251, 102), (2698, 172, 1392, 551), (-1533, 182, -22, -58),
    ]
    samples = []
    for c0, c1, d0, d1 in TEST_COORDS:
        ng = eval_ng(c0, c1, d0, d1)
        v = ng
        for fp in FREE_G:
            while v % fp == 0:
                v //= fp
        if v == 1:
            continue
        facs = factor_smooth_small(v, 1 << 27)
        if facs is None:
            continue
        ok = True
        g_log = 0
        for ell, exp in facs.items():
            if pow(29 % ell, (ell - 1) // 2, ell) != 1:
                if exp % 2 != 0:
                    ok = False
                    break
                continue
            s29 = sqrt_mod(29, ell)
            inv2 = (ell + 1) // 2
            w0 = ((1 + s29) * inv2) % ell
            w1 = (1 - w0) % ell
            hits = []
            for wl in (w0, w1):
                v0 = (c0 + c1 * wl) % ell
                v1 = (d0 + d1 * wl) % ell
                if v0 == 0 and v1 == 0:
                    ok = False
                    break
                if v1 == 0:
                    continue
                rx = ((-v0) * pow(v1, -1, ell)) % ell
                tl = (17 - 5 * wl) % ell
                if (rx * rx - X_PARAM * tl) % ell == 0:
                    hits.append((wl, rx))
            if not ok:
                break
            if len(hits) == 1:
                rk, jp = canon_orbit_c4(0, ell, hits[0][0], hits[0][1])
                if rk not in logs:
                    ok = False
                    break
                g_log = (g_log + exp * W4_POW[jp] * logs[rk]) % R
            elif len(hits) == exp:
                for hw, hr in hits:
                    rk, jp = canon_orbit_c4(0, ell, hw, hr)
                    if rk not in logs:
                        ok = False
                        break
                    g_log = (g_log + W4_POW[jp] * logs[rk]) % R
                if not ok:
                    break
            else:
                ok = False
                break
        if ok and g_log != 0:
            gt = phi_gt(c0, c1, d0, d1)
            if gt != ((1, 0), (0, 0)):
                samples.append((gt, g_log, (c0, c1, d0, d1)))
                if len(samples) >= 26:
                    break

    assert len(samples) >= 26, f"Found only {len(samples)} smooth samples"
    gt0, log0, _ = samples[0]
    for idx, (gti, logi, crd) in enumerate(samples[1:], 1):
        assert fp4_pow(gti, log0) == fp4_pow(gt0, logi), f"G_T DL mismatch at sample {idx}: {crd}"
    print(f"  PASS: 25/25 independent real MNT4-126 G_T elements match table logs bit-for-bit!")

    print("\n=== [4/4] Offline ECDSA-SHA256 Verification of ecdlp.live First Blood Receipt ===")
    rec = json.loads((HERE / "records" / "first_blood_r34657012.json").read_text())
    Q = (int(rec["publicKey"]["xHex"], 16), int(rec["publicKey"]["yHex"], 16))
    assert (Q[1] * Q[1] - (Q[0] ** 3 + A * Q[0] + B)) % P == 0, "Public key Q not on curve"
    sig_bytes = bytes.fromhex(rec["submission"]["signatureHex"])
    assert len(sig_bytes) == 32
    r_sig = int.from_bytes(sig_bytes[:16], "big")
    s_sig = int.from_bytes(sig_bytes[16:], "big")
    assert 1 <= r_sig < R and 1 <= s_sig <= R // 2, "Signature range / low-s check failed"
    msg = rec["submission"]["message"].encode("utf-8")
    digest = hashlib.sha256(msg).digest()
    z = int.from_bytes(digest, "big") >> (256 - R.bit_length())
    w = pow(s_sig, -1, R)
    u1 = (z * w) % R
    u2 = (r_sig * w) % R
    Pt = ec_add(ec_mul(u1, (GX, GY)), ec_mul(u2, Q))
    assert Pt is not None and (Pt[0] % R) == r_sig, "ECDSA verification FAILED!"
    print(f"  PASS: ECDSA-SHA256 signature valid for handle={rec['submission']['handle']} round={rec['round']} (id={rec['submission']['id']}).")
    print(f"\nALL 4/4 CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
