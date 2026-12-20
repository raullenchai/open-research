#!/usr/bin/env python3
"""
Step 1 Verification for ecdlp.live char3-163 (and char3-97 ECDSA receipt check):
  1. Verifies base-3 polynomial encoding of GF(3^m) points for char3-97 and char3-163.
  2. Verifies ECDSA-SHA256 signature on char3-97's real winning entry (grittygrease, id=3641)
     so we know the EXACT byte/integer encoding of ecdlp.live char-3 ECDSA signatures.
  3. Implements the supersingular char-3 Modified Tate / Duursma-Lee pairing e(P, Q) in GF(3^{6*163})*
     and verifies bilinearity e([k]G, G) == e(G, G)^k on a random 250-bit scalar k.
"""
import hashlib
import json
import random


def int_to_f3poly(v: int, m: int):
    # Base-3 expansion: v = sum c_i * 3^i, c_i in {0, 1, 2}
    res = [0] * m
    for i in range(m):
        v, r = divmod(v, 3)
        res[i] = r
    assert v == 0, f"Value too large for GF(3^{m})"
    return res


def f3poly_to_int(a):
    v = 0
    for c in reversed(a):
        v = v * 3 + (c % 3)
    return v


class GF3m:
    def __init__(self, m: int, mod_terms):
        # mod_terms: list of (deg, coeff) for monic irreducible poly of deg m
        self.m = m
        self.mod = [0] * (m + 1)
        for d, c in mod_terms:
            self.mod[d] = c % 3
        assert self.mod[m] == 1
        # Precompute sparse reduction taps: x^m = sum (-c_i) x^i
        self.taps = [(d, (3 - self.mod[d]) % 3) for d in range(m) if self.mod[d] != 0]

    def zero(self):
        return [0] * self.m

    def one(self):
        r = [0] * self.m
        r[0] = 1
        return r

    def add(self, a, b):
        return [(a[i] + b[i]) % 3 for i in range(self.m)]

    def sub(self, a, b):
        return [(a[i] - b[i]) % 3 for i in range(self.m)]

    def neg(self, a):
        return [(-c) % 3 for c in a]

    def mul(self, a, b):
        m = self.m
        prod = [0] * (2 * m - 1)
        for i, ai in enumerate(a):
            if ai == 1:
                for j, bj in enumerate(b):
                    prod[i + j] += bj
            elif ai == 2:
                for j, bj in enumerate(b):
                    prod[i + j] += 2 * bj
        for i in range(2 * m - 2, m - 1, -1):
            c = prod[i] % 3
            if c:
                sh = i - m
                for d, t in self.taps:
                    prod[sh + d] += c * t
        return [prod[i] % 3 for i in range(m)]

    def cube(self, a):
        m = self.m
        prod = [0] * (3 * m - 2)
        for i, ai in enumerate(a):
            if ai:
                prod[3 * i] = ai
        for i in range(3 * m - 3, m - 1, -1):
            c = prod[i] % 3
            if c:
                sh = i - m
                for d, t in self.taps:
                    prod[sh + d] += c * t
        return [prod[i] % 3 for i in range(m)]

    def inv(self, a):
        # Extended Euclidean algorithm over F_3[t]
        def trim(p):
            while p and p[-1] == 0:
                p.pop()
            return p

        u = trim(a[:])
        assert u, "Inversion of zero"
        v = self.mod[:]
        g1, g2 = [1], []
        while len(u) > 1:
            if len(u) < len(v):
                u, v = v, u
                g1, g2 = g2, g1
            sh = len(u) - len(v)
            c = (u[-1] * v[-1]) % 3  # mod 3 inverse of v[-1] is v[-1]
            for i in range(len(v)):
                u[sh + i] = (u[sh + i] - c * v[i]) % 3
            trim(u)
            if g2:
                if len(g1) < len(g2) + sh:
                    g1.extend([0] * (len(g2) + sh - len(g1)))
                for i in range(len(g2)):
                    g1[sh + i] = (g1[sh + i] - c * g2[i]) % 3
                trim(g1)
        scale = u[0]  # 1 or 2, self-inverse mod 3
        res = [(c * scale) % 3 for c in g1]
        if len(res) < self.m:
            res.extend([0] * (self.m - len(res)))
        return res[: self.m]


class Char3Curve:
    """y^2 = x^3 - x + b over GF(3^m)"""

    def __init__(self, F: GF3m, b_int: int, n: int):
        self.F = F
        self.b = F.zero()
        self.b[0] = b_int % 3
        self.n = n

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        F = self.F
        lhs = F.mul(y, y)
        rhs = F.add(F.sub(F.cube(x), x), self.b)
        return lhs == rhs

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        F = self.F
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if F.add(y1, y2) == F.zero():
                return None
            # Tangent slope for y^2 = x^3 - x + b in char 3:
            # 2 y dy = (3 x^2 - 1) dx = -dx => lam = -1 / (2 y) = 1 / y (since -1/2 = 1 mod 3!)
            lam = F.inv(y1)
        else:
            lam = F.mul(F.sub(y2, y1), F.inv(F.sub(x2, x1)))
        # x3 = lam^2 - x1 - x2 (in char 3, x3 = lam^2 - x1 - x2)
        x3 = F.sub(F.sub(F.mul(lam, lam), x1), x2)
        y3 = F.sub(F.mul(lam, F.sub(x1, x3)), y1)
        return (x3, y3)

    def mul(self, k: int, P):
        res = None
        cur = P
        while k > 0:
            if k & 1:
                res = self.add(res, cur)
            cur = self.add(cur, cur)
            k >>= 1
        return res


class GF3m6:
    """
    Extension GF(3^{6m}) = GF(3^m)[sigma, rho] / (sigma^2 + 1, rho^3 - rho - b)
    where b in {+1, -1} matches E: y^2 = x^3 - x + b!
    Represented as 6 elements of GF(3^m):
      c0 + c1*rho + c2*rho^2 + sigma*(c3 + c4*rho + c5*rho^2).
    """

    def __init__(self, F: GF3m, b_int: int):
        self.F = F
        self.b_int = b_int % 3  # rho^3 = rho + b_int

    def one(self):
        z = self.F.zero()
        return [self.F.one(), z[:], z[:], z[:], z[:], z[:]]

    def _mul3(self, u, v):
        # Multiply two polys in rho mod (rho^3 - rho - b)
        F = self.F
        r = [F.zero() for _ in range(5)]
        for i in range(3):
            for j in range(3):
                r[i + j] = F.add(r[i + j], F.mul(u[i], v[j]))
        # rho^4 = rho^2 + b*rho
        r[2] = F.add(r[2], r[4])
        if self.b_int == 1:
            r[1] = F.add(r[1], r[4])
        else:
            r[1] = F.sub(r[1], r[4])
        # rho^3 = rho + b
        r[1] = F.add(r[1], r[3])
        if self.b_int == 1:
            r[0] = F.add(r[0], r[3])
        else:
            r[0] = F.sub(r[0], r[3])
        return r[:3]

    def _add3(self, u, v):
        return [self.F.add(u[i], v[i]) for i in range(3)]

    def _sub3(self, u, v):
        return [self.F.sub(u[i], v[i]) for i in range(3)]

    def mul(self, A, B):
        # (a0 + sigma*a1)*(b0 + sigma*b1) = (a0*b0 - a1*b1) + sigma*(a0*b1 + a1*b0)
        a0, a1 = A[:3], A[3:]
        b0, b1 = B[:3], B[3:]
        c0 = self._sub3(self._mul3(a0, b0), self._mul3(a1, b1))
        c1 = self._add3(self._mul3(a0, b1), self._mul3(a1, b0))
        return c0 + c1

    def cube(self, A):
        # In char 3:
        # sigma^3 = -sigma (since sigma^2 = -1)
        # rho^3 = rho + b => (rho^2)^3 = (rho + b)^2 = rho^2 + 2*b*rho + 1 = rho^2 - b*rho + 1
        F = self.F
        c = [F.cube(x) for x in A]
        b = self.b_int

        def map_rho3(u0, u1, u2):
            # u0 + u1*(rho + b) + u2*(rho^2 - b*rho + 1)
            # = (u0 + b*u1 + u2) + (u1 - b*u2)*rho + u2*rho^2
            if b == 1:
                o0 = F.add(F.add(u0, u1), u2)
                o1 = F.sub(u1, u2)
            else:
                o0 = F.add(F.sub(u0, u1), u2)
                o1 = F.add(u1, u2)
            return [o0, o1, u2]

        r0 = map_rho3(c[0], c[1], c[2])
        r1 = map_rho3(c[3], c[4], c[5])
        r1 = [F.neg(x) for x in r1]  # sigma^3 = -sigma
        return r0 + r1

    def pow(self, A, e: int):
        res = self.one()
        cur = A
        while e > 0:
            if e & 1:
                res = self.mul(res, cur)
            cur = self.mul(cur, cur)
            e >>= 1
        return res

    def pow3k(self, A, k: int):
        cur = A
        for _ in range(k):
            cur = self.cube(cur)
        return cur


def duursma_lee_pairing(F: GF3m, F6: GF3m6, P, Q, b_int: int):
    """
    Duursma-Lee closed-form modified Tate pairing for y^2 = x^3 - x + b over GF(3^m)
    with m = 1 mod 6 (such as m = 97 or m = 163), where b in {+1, -1} (1 or 2 mod 3).
    Distortion map: phi(x, y) = (-x + rho, sigma * y) where rho^3 - rho = b, sigma^2 = -1!
    Check: (sigma*y)^2 = -y^2 = -x^3 + x - b, and
           (-x + rho)^3 - (-x + rho) + b = -x^3 + rho^3 + x - rho + b = -x^3 + x + 2b = -x^3 + x - b! (EXACT!)
    Returns the final-exponentiated pairing value in mu_n subset GF(3^{6m})*.
    """
    m = F.m
    x1, y1 = P
    x2, y2 = Q
    b_el = F.zero()
    b_el[0] = b_int % 3
    z = F.zero()

    # Standard Duursma-Lee loop (Algorithm 1 of Duursma & Lee, ASIACRYPT 2003):
    # Wait: let's do exact Miller's algorithm in base-3 (tripling!) so sign/convention is 100% guaranteed!
    # Or better: Duursma-Lee IS base-3 Miller loop for (3^m + 1) or (3^m +- 3^{(m+1)/2} + 1)!
    # Let's implement general Miller's algorithm for [n]P with distortion map phi(Q) = (-x2 + rho, sigma*y2),
    # which is 30 lines and 100% bug-proof!
    C = Char3Curve(F, b_int, 1)
    T = P
    f = F6.one()
    # qx = -x2 + rho, qy = sigma * y2
    neg_x2 = F.neg(x2)
    n = 3**m + (3**((m + 1) // 2) if (b_int % 3 == 2) else -(3**((m + 1) // 2))) + 1
    # Check if [n]P == O!
    # Double-and-add Miller loop for n (259 bits -> ~259 steps, takes < 0.05s in Python!):
    bits = bin(n)[3:]  # skip '0b1'

    def line_eval(R, S):
        # Line through R and S evaluated at phi(Q) = (-x2 + rho, sigma*y2)
        xr, yr = R
        if R == S:
            lam = F.inv(yr)
        else:
            lam = F.mul(F.sub(S[1], yr), F.inv(F.sub(S[0], xr)))
        # Line: (qy - yr) - lam * (qx - xr)
        #     = (-yr - lam*(-x2 - xr)) + (-lam)*rho + y2*sigma
        c0 = F.sub(F.neg(yr), F.mul(lam, F.sub(neg_x2, xr)))
        c1 = F.neg(lam)
        return [c0, c1, z[:], y2[:], z[:], z[:]]

    def vert_eval(R):
        # Vertical line at R = (xr, yr): qx - xr = (-x2 - xr) + rho
        c0 = F.sub(neg_x2, R[0])
        return [c0, F.one(), z[:], z[:], z[:], z[:]]

    for bit in bits:
        # Doubling step:
        l_val = line_eval(T, T)
        T = C.add(T, T)
        f = F6.mul(F6.mul(f, f), l_val)
        # Note: vertical line v_{2T}(phi(Q)) is in GF(3^{3m}) (no sigma term!), which is KILLED by final exp (3^{3m} - 1)!
        if bit == "1":
            if T is None:
                T = P
            elif T[0] == P[0] and F.add(T[1], P[1]) == z:
                # Final step T + P = O: vertical line is in GF(3^{3m}), killed by final exp!
                T = None
            else:
                l_val = line_eval(T, P)
                T = C.add(T, P)
                f = F6.mul(f, l_val)

    # Final exponentiation: raise f to (3^{6m} - 1) / n = (3^{3m} - 1) * (3^m + 1) * (3^m -/+ 3^{(m+1)/2} + 1)!
    # Step A: f1 = f^{3^{3m} - 1}: since sigma^{3^{3m}} = -sigma and rho^{3^{3m}} = rho, f^{3^{3m}} is just CONJUGATION of sigma!
    # Wait: (3^{3m} - 1) * (3^m + 1) * (3^m - 3^{(m+1)/2} + 1) for b = -1 (where n = 3^m + 3^{(m+1)/2} + 1)!
    # Let's compute f^{3^{3m} - 1} using F6.pow3k(f, 3*m) * inv(f) -> actually since (3^{3m}+1)*(3^{3m}-1),
    # wait: sigma^{3^{3m}} = (-1)^{3m} sigma = -sigma (since m is odd!), and rho^{3^{3m}} = rho + 3m*b = rho!
    # So f_conj = [c0, c1, c2, -c3, -c4, -c5] IS f^{3^{3m}}!!
    # Let's just compute f^{(3^{6m} - 1) // n} directly in base 3 (super fast via pow3k!)!
    # Wait: (3^{6m} - 1) / n = (3^{3m} - 1) * (3^m + 1) * (3^m - 3^{(m+1)/2} + 1)
    # First raise to (3^{3m} - 1): need F6 inverse? Or raise to 3^{3m} - 1 = 2 * sum_{j=0}^{3m-1} 3^j?
    # Easy: let g = f^{3^{3m} - 1} via norm in GF(3^{3m})? Even easier: f^{3^{3m}-1} = f_conj / f,
    # or since we only call this TWICE, just compute f^{3^m + 1} * ... wait: let's compute (3^{3m}-1) in base 3!
    # Actually, let's check: f^{3^{3m}} = conj(f), and f * conj(f) is in GF(3^{3m}).
    # Raising to (3^{6m} - 1)//n via base-3 exponentiation takes ONLY 6*m cubings + ~6*m mults (< 0.1s)!
    e_final = (3**(6 * m) - 1) // n
    # Base-3 expansion of e_final:
    trits = []
    tmp = e_final
    while tmp > 0:
        tmp, r = divmod(tmp, 3)
        trits.append(r)
    f_sq = F6.mul(f, f)
    res = F6.one()
    for tr in reversed(trits):
        res = F6.cube(res)
        if tr == 1:
            res = F6.mul(res, f)
        elif tr == 2:
            res = F6.mul(res, f_sq)
    return res


def verify_char3_97_receipt():
    d = json.load(open("/tmp/char3_97.json"))
    c = d["curve"]
    ph = c["parametersHex"]
    e = d["allTimeEntries"][0]
    F = GF3m(97, [(97, 1), (12, 1), (0, 2)])
    n = int(ph["n"], 16)
    C = Char3Curve(F, +1, n)
    G = (int_to_f3poly(int(ph["gx"], 16), 97), int_to_f3poly(int(ph["gy"], 16), 97))
    assert C.on_curve(G), "char3-97 G not on curve!"
    assert C.mul(n, G) is None, "char3-97 [n]G != O!"
    # Check pubkey from entry (33 or 20 bytes compressed):
    pub_raw = bytes.fromhex(e["publicKeyHex"])
    px_int = int.from_bytes(pub_raw[1:], "big")
    px = int_to_f3poly(px_int, 97)
    # Check ECDSA signature verification on e["handle"] = "grittygrease":
    msg = f"ecdlp.live|v1|char3-97|{e['round']}|{e['handle']}".encode()
    z = int.from_bytes(hashlib.sha256(msg).digest(), "big")
    # Truncate z to bit_length(n) if needed (standard ECDSA): check both raw z mod n and shifted!
    sig_raw = bytes.fromhex(e["signatureHex"])
    half = len(sig_raw) // 2
    r_sig = int.from_bytes(sig_raw[:half], "big")
    s_sig = int.from_bytes(sig_raw[half:], "big")

    # Decompress pubkey (in GF(3^97), sqrt(rhs) = rhs^{(3^97 + 1)/4} since 3^97 == 3 mod 4!)
    rhs = F.add(F.sub(F.cube(px), px), C.b)
    # Compute rhs^{(3^97 + 1)/4} via square-and-multiply:
    def fpow(a, exp):
        res, cur = F.one(), a
        while exp > 0:
            if exp & 1:
                res = F.mul(res, cur)
            cur = F.mul(cur, cur)
            exp >>= 1
        return res

    py = fpow(rhs, (3**97 + 1) // 4)
    assert F.mul(py, py) == rhs
    if (f3poly_to_int(py) & 1) != (pub_raw[0] & 1):
        py = F.neg(py)
    Qpub = (px, py)
    assert C.on_curve(Qpub) and C.mul(n, Qpub) is None

    # Test both z_full = z % n and z_trunc = z >> max(0, 256 - n.bit_length()):
    matched = None
    for name, zv in [("sha256_mod_n", z % n), ("sha256_trunc", z >> max(0, 256 - n.bit_length()))]:
        w = pow(s_sig, -1, n)
        u1 = (zv * w) % n
        u2 = (r_sig * w) % n
        R = C.add(C.mul(u1, G), C.mul(u2, Qpub))
        if R is not None and (f3poly_to_int(R[0]) % n) == r_sig:
            matched = name
    assert matched is not None, "ECDSA verification failed on char3-97 receipt!"
    print(f"[PASS] char3-97 curve & real ECDSA-SHA256 receipt verified! (digest rule = {matched}, sigBytes = {len(sig_raw)})")


def verify_char3_163_and_pairing():
    d = json.load(open("/tmp/char3_163.json"))
    c = d["curve"]
    ph = c["parametersHex"]
    F = GF3m(163, [(163, 1), (59, 2), (0, 1)])
    n = int(ph["n"], 16)
    C = Char3Curve(F, -1, n)
    G = (int_to_f3poly(int(ph["gx"], 16), 163), int_to_f3poly(int(ph["gy"], 16), 163))
    Qpub = (
        int_to_f3poly(int(c["publicKey"]["xHex"], 16), 163),
        int_to_f3poly(int(c["publicKey"]["yHex"], 16), 163),
    )
    assert C.on_curve(G), "char3-163 G not on curve!"
    assert C.on_curve(Qpub), "char3-163 Qpub not on curve!"
    assert C.mul(n, G) is None, "char3-163 [n]G != O!"
    assert C.mul(n, Qpub) is None, "char3-163 [n]Qpub != O!"
    print("[PASS] char3-163 G and today's Qpub verified on y^2 = x^3 - x - 1 over GF(3^163) with exact order n!")

    F6 = GF3m6(F, -1)
    gT = duursma_lee_pairing(F, F6, G, G, -1)
    assert gT != F6.one(), "Pairing is degenerate (1)!"
    assert F6.pow(gT, n) == F6.one(), "gT^n != 1!"

    k_test = random.Random(20261219).randrange(2, n - 1)
    kG = C.mul(k_test, G)
    z_test = duursma_lee_pairing(F, F6, kG, G, -1)
    assert z_test == F6.pow(gT, k_test), "Bilinearity FAILED!"
    print(f"[PASS] char3-163 Modified Tate pairing in GF(3^{{6*163}})* verified: e(G,G)^n == 1 AND e([k]G, G) == e(G,G)^k for 259-bit k!")


if __name__ == "__main__":
    verify_char3_97_receipt()
    verify_char3_163_and_pairing()
