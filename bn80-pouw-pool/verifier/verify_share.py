#!/usr/bin/env python3
"""
Zero-Trust Cryptographic PoUW Relation Verifier for Multi-Curve BN STNFS.

Supports BOTH coupled degree-6 totally-real base fields:
  - K6_35 = Q(phi, eta), phi^2 = phi + 1, eta^3 = -eta^2 + 2*eta + 1,
            basis [1, eta, eta^2, phi, phi*eta, phi*eta^2], tau0 = phi - 3
            (exact match with ../bn80-filtering-poc/ target-bn80)
  - K6_13 = Q(zeta_13 + zeta_13^-1), h_13(a) = a^6 + a^5 - 5a^4 - 4a^3 + 6a^2 + 3a - 1,
            basis [1, a, a^2, a^3, a^4, a^5], tau0 = a - 2
            (exact match with ecdlp.live/curve/bn-96 and bn-128)

Given a candidate relation (a0[0..5], a1[0..5]) submitted by an untrusted miner:
  1. Verifies non-triviality and exact algebraic coprimality over O_{K_6}.
  2. Computes exact arbitrary-precision norms N_g(a0, a1) and N_f(a0, a1) in Z
     using exact polynomial / tower arithmetic (ZERO floating point!).
  3. Verifies exact (B_g, L_g, max_lp) and (B_f, L_f, max_lp) smoothness via
     deterministic trial division + Pollard-Rho + Miller-Rabin.
  4. Computes the canonical C_12 Galois + projective unit deduplication key
     over a 61-bit inert prime Q_HASH so miners cannot submit Galois duplicates
     or unit-scaled clones of an already-credited relation.
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple


# ============================================================================
# Deterministic Primality & Integer Factorization (Pure Python, Exact)
# ============================================================================

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    # Deterministic for n < 3.3e24 (more than enough for <= 64-bit L bounds)
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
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


# Hard caps so forged huge composites cannot stall the verifier (pre-auth DoS guard)
RHO_MAX_STEPS_PER_COMPOSITE = 30000
RHO_MAX_STEPS_PER_SIDE = 150000
MAX_COORD_ABS = 10 ** 18
MAX_EXTRA_HINTS = 32
MAX_Q_HINT = 1 << 62


def _pollard_rho_brent(n: int, max_steps: int = RHO_MAX_STEPS_PER_COMPOSITE,
                       budget: Optional[List[int]] = None) -> int:
    """
    Brent-Pollard-Rho. EVERY iteration is counted; total work <= max_steps (and <= budget[0] if a
    shared one-element budget list is supplied, which is decremented by the steps actually used).
    Returns a non-trivial factor or 0.
    """
    if (n & 1) == 0:
        return 2
    cap = max_steps if budget is None else min(max_steps, max(0, budget[0]))
    used = 0
    found = 0
    for c in (1, 3, 5, 7, 11, 13, 17, 19, 23, 29):
        if used >= cap:
            break
        y, r, q, g = 2, 1, 1, 1
        x = ys = y
        while g == 1 and used < cap:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            used += r
            k = 0
            while k < r and g == 1 and used < cap:
                ys = y
                lim = min(128, r - k)
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = math.gcd(q, n)
                k += lim
                used += lim
            r <<= 1
        if g == n:
            g = 1
            for _ in range(256):
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
                if g != 1:
                    break
        if 1 < g < n:
            found = g
            break
    if budget is not None:
        budget[0] -= used
    return found


_SMALL_PRIMES: List[int] = []


def _init_small_primes(limit: int = 10000) -> List[int]:
    global _SMALL_PRIMES
    if _SMALL_PRIMES:
        return _SMALL_PRIMES
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, int(limit ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p : limit + 1 : p] = b"\x00" * (((limit - p * p) // p) + 1)
    _SMALL_PRIMES = [i for i, v in enumerate(sieve) if v]
    return _SMALL_PRIMES


def prime_residue_degree(p: int, base_field: Optional[str]) -> int:
    """
    Residue degree f_K(p) of a rational prime p in the degree-6 totally real base field K, i.e. every
    prime ideal of O_K above p has norm p^{f_K(p)} (ramified primes are reported with f_K = 1).
      K6_35 = Q(sqrt5) . Q(zeta_7)^+ :  f = f_phi * f_eta  (f_phi in {1,2} by p mod 5, f_eta in {1,3} by p mod 7)
      K6_13 = Q(zeta_13)^+           :  f = order of p in (Z/13)^* / {+-1}
    Mirrors ../bn80-filtering-poc/include/factor_base.hpp (s5/s7 split flags).
    """
    if base_field is None:
        return 1
    if base_field == "K6_35":
        if p in (5, 7):
            return 1
        s5 = (p % 5) in (1, 4)
        s7 = (p % 7) in (1, 6)
        if s5 and s7:
            return 1
        if s7:  # p%5 in {2,3}
            return 2
        if s5:  # p%7 in {2,3,4,5}
            return 3
        return 6
    if base_field == "K6_13":
        if p == 13:
            return 1
        for k in range(1, 7):
            if pow(p, k, 13) in (1, 12):
                return k
        return 6
    raise ValueError(f"unsupported base_field {base_field!r}")


def _ramified_primes(base_field: Optional[str]) -> Tuple[int, ...]:
    return {"K6_35": (5, 7), "K6_13": (13,)}.get(base_field or "", ())


def _factor_composite_stack(n: int, budget: List[int], limit_each: int = RHO_MAX_STEPS_PER_COMPOSITE) -> Optional[Dict[int, int]]:
    """Completely factor n (> 1, no tiny factors required) with an explicit work-stack. None if budget exhausted."""
    out: Dict[int, int] = {}
    stack = [n]
    while stack:
        cur = stack.pop()
        if cur == 1:
            continue
        if is_prime(cur):
            out[cur] = out.get(cur, 0) + 1
            continue
        fac = _pollard_rho_brent(cur, limit_each, budget)
        if fac == 0 or fac == cur:
            return None
        stack.append(fac)
        stack.append(cur // fac)
    return out


def check_bl_smooth(
    n: int,
    B: int,
    L: int,
    max_lp: int = 2,
    hints: Optional[List[int]] = None,
    base_field: Optional[str] = None,
    rho_budget: int = RHO_MAX_STEPS_PER_SIDE,
) -> Tuple[bool, List[int], str]:
    """
    Verify |n| = |N_{K/Q}(x)| is (B, L, max_lp)-smooth.

    Without `base_field`: rational-prime semantics (every prime <= L, at most max_lp primes > B).
    With `base_field` ("K6_35" / "K6_13"): exact PRIME-IDEAL semantics.  A prime p | n has ideal norm
    p^{f_K(p)} in O_K and v_p(n) // f_K(p) such ideals, so we require
        p <= L   and   p^{f_K(p)} <= L          (matches factor_base.hpp: ell^2 <= max_ideal_norm for f_K = 2)
    and count each ideal with p^{f_K(p)} > B as one large prime (max_lp total, counted with multiplicity).
    Optional `hints` speed up verification without trusting the miner (primality + exact division tested).
    Total Pollard-Rho work is capped (RHO_MAX_STEPS_PER_COMPOSITE per composite, `rho_budget` per call).
    Returns (ok, sorted_large_primes, reason); large primes are rational primes, repeated per ideal.
    """
    n = abs(int(n))
    if n == 0:
        return False, [], "zero_norm"
    if n == 1:
        return True, [], "ok"

    ramified = _ramified_primes(base_field)
    exps: Dict[int, int] = {}
    seen_lp: set = set()
    budget = [int(rho_budget)]

    def note_prime(p: int) -> Optional[str]:
        """Early (monotone) rejections as soon as a prime is discovered."""
        if p > L:
            return f"prime_gt_L({p.bit_length()}b)"
        fk = prime_residue_degree(p, base_field)
        if fk > 1 and p ** fk > L:
            return f"ideal_norm_gt_L(p^{fk},{p.bit_length()}b)"
        if p ** fk > B:
            seen_lp.add(p)
            if len(seen_lp) > max_lp:
                return "too_many_lp"
        return None

    # 1. Trial division by all primes <= 10000 (needed for exact f_K bookkeeping, not only up to B)
    for p in _init_small_primes():
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            exps[p] = exps.get(p, 0) + e
            bad = note_prime(p)
            if bad:
                return False, sorted(seen_lp), bad
            if n == 1:
                break

    # 2. Optional untrusted prime hints (must be prime, <= L, and exactly divide)
    if n > 1 and hints:
        for h in hints:
            h = int(h)
            if h <= 1 or h > L:
                continue
            if n % h == 0 and is_prime(h):
                e = 0
                while n % h == 0:
                    n //= h
                    e += 1
                exps[h] = exps.get(h, 0) + e
                bad = note_prime(h)
                if bad:
                    return False, sorted(seen_lp), bad
                if n == 1:
                    break

    # 3. Work-stack exact factorization of the remaining cofactor (all prime factors > 10000)
    stack = [n] if n > 1 else []
    while stack:
        cur = stack.pop()
        if cur == 1:
            continue
        if is_prime(cur):
            exps[cur] = exps.get(cur, 0) + 1
            bad = note_prime(cur)
            if bad:
                return False, sorted(seen_lp), bad
            continue
        fac = _pollard_rho_brent(cur, RHO_MAX_STEPS_PER_COMPOSITE, budget)
        if fac == 0 or fac == cur:
            if cur <= B:
                # Only reachable for B > 1e8 (a composite <= B with no factor <= 1e4): every prime factor
                # is <= B <= L, so smoothness is certain; f_K bookkeeping is skipped for it.
                continue
            return False, sorted(seen_lp), f"unfactored_composite({cur.bit_length()}b)"
        stack.append(fac)
        stack.append(cur // fac)

    # 4. Final exact ideal bookkeeping (v_p(N) must be a multiple of f_K(p) for unramified p)
    lps: List[int] = []
    for p in sorted(exps):
        v = exps[p]
        fk = prime_residue_degree(p, base_field)
        if base_field is not None and p not in ramified and v % fk != 0:
            return False, sorted(lps), f"valuation_not_multiple_of_fK(p={p},v={v},f={fk})"
        n_ideals = v if base_field is None or p in ramified else v // fk
        if p ** fk > B:
            lps.extend([p] * n_ideals)
            if len(lps) > max_lp:
                return False, sorted(lps), "too_many_lp"
    return True, sorted(lps), "ok"


# ============================================================================
# Exact K6_35 Arithmetic & Norm (Matches ../bn80-filtering-poc/k635_ring.hpp)
# ============================================================================

def k3_35_mul(a: Tuple[int, int, int], b: Tuple[int, int, int]) -> Tuple[int, int, int]:
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0]
    c3 = a[1] * b[2] + a[2] * b[1]
    c4 = a[2] * b[2]
    return (c0 + c3 - c4, c1 + 2 * c3 - c4, c2 - c3 + 3 * c4)


def k6_35_add(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    return tuple(a[i] + b[i] for i in range(6))


def k6_35_sub(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    return tuple(a[i] - b[i] for i in range(6))


def k6_35_scale(a: Tuple[int, ...], s: int) -> Tuple[int, ...]:
    return tuple(x * s for x in a)


def k6_35_mul(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    ua, va = (a[0], a[1], a[2]), (a[3], a[4], a[5])
    ub, vb = (b[0], b[1], b[2]), (b[3], b[4], b[5])
    uu = k3_35_mul(ua, ub)
    vv = k3_35_mul(va, vb)
    uv = k3_35_mul(ua, vb)
    vu = k3_35_mul(va, ub)
    return (
        uu[0] + vv[0],
        uu[1] + vv[1],
        uu[2] + vv[2],
        uv[0] + vu[0] + vv[0],
        uv[1] + vu[1] + vv[1],
        uv[2] + vu[2] + vv[2],
    )


def k6_35_norm(z: Tuple[int, ...]) -> int:
    u = (z[0], z[1], z[2])
    v = (z[3], z[4], z[5])
    u2 = k3_35_mul(u, u)
    uv = k3_35_mul(u, v)
    v2 = k3_35_mul(v, v)
    y0 = u2[0] + uv[0] - v2[0]
    y1 = u2[1] + uv[1] - v2[1]
    y2 = u2[2] + uv[2] - v2[2]
    t1 = y0 * ((y0 + 2 * y2) * (y0 - y1 + 3 * y2) - (2 * y1 - y2) * (y1 - y2))
    t2 = y2 * (y1 * (y0 - y1 + 3 * y2) - (2 * y1 - y2) * y2)
    t3 = (y1 - y2) * (y1 * (y1 - y2) - (y0 + 2 * y2) * y2)
    return t1 - t2 + t3


# Galois automorphisms of K_{6,35}^+
def k6_35_sigma2(a: Tuple[int, ...]) -> Tuple[int, ...]:
    # phi -> 1 - phi, eta -> eta
    return (a[0] + a[3], a[1] + a[4], a[2] + a[5], -a[3], -a[4], -a[5])


def k6_35_sigma3(a: Tuple[int, ...]) -> Tuple[int, ...]:
    # eta -> eta^2 - 2, eta^2 -> (eta^2 - 2)^2 = 3 - eta - eta^2
    def s3(u0: int, u1: int, u2: int) -> Tuple[int, int, int]:
        return (u0 - 2 * u1 + 3 * u2, -u2, u1 - u2)

    lo = s3(a[0], a[1], a[2])
    hi = s3(a[3], a[4], a[5])
    return lo + hi


# ============================================================================
# Exact K6_13 Arithmetic & Norm (Exact Integer Resultant / Matrix Det)
# h_13(x) = x^6 + x^5 - 5*x^4 - 4*x^3 + 6*x^2 + 3*x - 1
# ============================================================================

# Precomputed reduction of x^6..x^10 mod h_13(x)
_H13_MOD = [
    (1, -3, -6, 4, 5, -1),  # x^6
]
for _ in range(4):
    prev = _H13_MOD[-1]
    shifted = (0,) + prev[:5]
    c6 = prev[5]
    red = tuple(shifted[i] + c6 * _H13_MOD[0][i] for i in range(6))
    _H13_MOD.append(red)


def k6_13_add(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    return tuple(a[i] + b[i] for i in range(6))


def k6_13_sub(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    return tuple(a[i] - b[i] for i in range(6))


def k6_13_scale(a: Tuple[int, ...], s: int) -> Tuple[int, ...]:
    return tuple(x * s for x in a)


def k6_13_mul(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    prod = [0] * 11
    for i in range(6):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(6):
            prod[i + j] += ai * b[j]
    res = list(prod[:6])
    for k in range(6, 11):
        ck = prod[k]
        if ck:
            rk = _H13_MOD[k - 6]
            for i in range(6):
                res[i] += ck * rk[i]
    return tuple(res)


def _bareiss_det_6x6(M: List[List[int]]) -> int:
    A = [row[:] for row in M]
    n = 6
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = -1
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv < 0:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        pk = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * pk - A[i][k] * A[k][j]) // prev
        prev = pk
    return sign * A[n - 1][n - 1]


def k6_13_norm(z: Tuple[int, ...]) -> int:
    # Exact norm = det of multiplication-by-z matrix on Z[a]/(h_13(a))
    cols: List[Tuple[int, ...]] = []
    cur = z
    x_el = (0, 1, 0, 0, 0, 0)
    for _ in range(6):
        cols.append(cur)
        cur = k6_13_mul(cur, x_el)
    mat = [[cols[c][r] for c in range(6)] for r in range(6)]
    return _bareiss_det_6x6(mat)


def k6_13_galois_step(a: Tuple[int, ...]) -> Tuple[int, ...]:
    # Generator of Gal(K_{6,13}^+/Q) ~= C_6: alpha -> alpha^2 - 2
    img_a = (-2, 0, 1, 0, 0, 0)
    res = (a[0], 0, 0, 0, 0, 0)
    pw = (1, 0, 0, 0, 0, 0)
    for j in range(1, 6):
        pw = k6_13_mul(pw, img_a)
        if a[j]:
            res = k6_13_add(res, k6_13_scale(pw, a[j]))
    return res


# ============================================================================
# Unified Multi-Curve Verifier
# ============================================================================

@dataclass
class VerifyResult:
    ok: bool
    reason: str
    canonical_key: str = ""
    ng: int = 0
    nf: int = 0
    ng_bits: int = 0
    nf_bits: int = 0
    g_lps: List[int] = None
    f_lps: List[int] = None


class BNRelationVerifier:
    def __init__(self, curve_cfg: Dict):
        self.cfg = curve_cfg
        self.curve_id: str = curve_cfg["curve_id"]
        self.u: int = int(curve_cfg["u"])
        self.p: int = 36 * self.u**4 + 36 * self.u**3 + 24 * self.u**2 + 6 * self.u + 1
        self.r: int = 36 * self.u**4 + 36 * self.u**3 + 18 * self.u**2 + 6 * self.u + 1
        assert str(self.p) == str(curve_cfg["p_dec"]), "p_dec mismatch with P_BN(u)"
        assert str(self.r) == str(curve_cfg["r_dec"]), "r_dec mismatch with R_BN(u)"
        assert is_prime(self.p) and is_prime(self.r), "p or r is not prime"

        self.base_field: str = curve_cfg["base_field"]
        assert self.base_field in ("K6_35", "K6_13"), f"Unsupported base_field: {self.base_field}"

        sd = curve_cfg["sieve_defaults"]
        self.B_g: int = int(round(2.0 ** float(sd["log2_Bg"])))
        self.B_f: int = int(round(2.0 ** float(sd["log2_Bf"])))
        self.L_g: int = int(round(2.0 ** float(sd["log2_Lg"])))
        self.L_f: int = int(round(2.0 ** float(sd["log2_Lf"])))
        self.max_lp: int = int(sd.get("max_lp", 2))

        if self.base_field == "K6_35":
            assert self.p % 12 == 7 and self.p % 5 in (2, 3) and self.p % 7 in (2, 3, 4, 5)
            self.tau0 = (-3, 0, 0, 1, 0, 0)
            self._mul = k6_35_mul
            self._add = k6_35_add
            self._sub = k6_35_sub
            self._scale = k6_35_scale
            self._norm = k6_35_norm
            # Exact inert 61-bit prime for K_{6,35}^+ (matches k635_ring.hpp Q_HASH!)
            self.q_hash = 2305843009213693723
            # Gamma_12 unit twist: sigma_2(tau0) = phi^2 * tau0, sigma_3(tau0) = tau0, so
            # (a0, a1) -> (sigma_2(a0), phi*sigma_2(a1)) preserves (N_g, N_f) and maps r = a0/a1 to
            # phi^{-1} * sigma_2(r), with phi^{-1} = phi - 1.
            self.phi_inv = (-1, 0, 0, 1, 0, 0)
            assert k6_35_mul((0, 0, 0, 1, 0, 0), self.phi_inv) == (1, 0, 0, 0, 0, 0), "phi * (phi-1) != 1"
            assert k6_35_sigma2(self.tau0) == k6_35_mul(k6_35_mul((0, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, 0)), self.tau0)
            assert k6_35_sigma3(self.tau0) == self.tau0
        else:
            # Verify K_{6,13}^+ is inert mod p (p mod 13 has order 6 in (Z/13Z)*/{+-1})
            rem13 = self.p % 13
            assert rem13 in (2, 6, 7, 11), f"K6_13 not inert mod p: p%13={rem13}"
            self.tau0 = (-2, 1, 0, 0, 0, 0)
            self._mul = k6_13_mul
            self._add = k6_13_add
            self._sub = k6_13_sub
            self._scale = k6_13_scale
            self._norm = k6_13_norm
            # Inert 61-bit prime for K_{6,13}^+ (q_hash % 13 == 2)
            self.q_hash = 2305843009213693133
            assert is_prime(self.q_hash) and self.q_hash % 13 == 2
            # sigma(a) = a^2 - 2  =>  sigma(tau0) = (a+2)*tau0 = c_6^2 * tau0 with c_6 a unit of norm -1, so
            # (a0, a1) -> (sigma(a0), c_6*sigma(a1)) preserves (N_g, N_f) and maps r -> c_6^{-1} * sigma(r).
            self.c6 = (-1, -3, 3, 4, -1, -1)
            assert k6_13_mul(self.c6, self.c6) == (2, 1, 0, 0, 0, 0), "c_6^2 != a + 2"
            assert k6_13_norm(self.c6) == -1, "N(c_6) != -1"
            assert k6_13_galois_step(self.tau0) == k6_13_mul((2, 1, 0, 0, 0, 0), self.tau0)
            self.c6_inv = self._k6_inv_mod(tuple(x % self.q_hash for x in self.c6), self.q_hash)
            assert self.c6_inv is not None

    def eval_norms(self, a0: Tuple[int, ...], a1: Tuple[int, ...]) -> Tuple[int, int]:
        """
        Compute exact integer norms N_g(a0 + a1*X) and N_f(a0 + a1*X) in Z:
          A = a0^2, B = tau0 * a1^2 in O_{K_6}
          ng_K = A - u*B
          nf_K = (6*A^2 + 3*A*B + B^2)^2 + 3*(A*B)^2
               = 36*A^4 + 36*A^3*B + 24*A^2*B^2 + 6*A*B^3 + B^4
        """
        A = self._mul(a0, a0)
        B = self._mul(self.tau0, self._mul(a1, a1))
        ng_k = self._sub(A, self._scale(B, self.u))

        A2 = self._mul(A, A)
        B2 = self._mul(B, B)
        AB = self._mul(A, B)
        e1 = self._add(self._add(self._scale(A2, 6), self._scale(AB, 3)), B2)
        nf_k = self._add(self._mul(e1, e1), self._scale(self._mul(AB, AB), 3))

        return abs(self._norm(ng_k)), abs(self._norm(nf_k))

    def _k6_mul_mod(self, a: Tuple[int, ...], b: Tuple[int, ...], mod: int) -> Tuple[int, ...]:
        p = self._mul(a, b)
        return tuple(x % mod for x in p)

    def _k6_inv_mod(self, a: Tuple[int, ...], mod: int) -> Optional[Tuple[int, ...]]:
        # Invert in F_{mod^6} via Frobenius norm: a^{-1} = a^{(mod^6-1)/(mod-1) - 1} / N(a)
        # Since F_{mod^6} is a field for inert mod, linear solve over F_mod is faster & exact (6x6 Gauss)
        cols: List[Tuple[int, ...]] = []
        basis = [
            (1, 0, 0, 0, 0, 0),
            (0, 1, 0, 0, 0, 0),
            (0, 0, 1, 0, 0, 0),
            (0, 0, 0, 1, 0, 0),
            (0, 0, 0, 0, 1, 0),
            (0, 0, 0, 0, 0, 1),
        ]
        for e in basis:
            cols.append(self._k6_mul_mod(a, e, mod))
        M = [[cols[c][r] % mod for c in range(6)] + ([1] if r == 0 else [0]) for r in range(6)]
        for col in range(6):
            piv = -1
            for row in range(col, 6):
                if M[row][col] != 0:
                    piv = row
                    break
            if piv < 0:
                return None
            M[col], M[piv] = M[piv], M[col]
            inv_p = pow(M[col][col], mod - 2, mod)
            for j in range(col, 7):
                M[col][j] = (M[col][j] * inv_p) % mod
            for row in range(6):
                if row != col and M[row][col] != 0:
                    f = M[row][col]
                    for j in range(col, 7):
                        M[row][j] = (M[row][j] - f * M[col][j]) % mod
        return tuple(M[r][6] for r in range(6))

    def c12_orbit(self, r: Tuple[int, ...]) -> List[Tuple[int, ...]]:
        """
        The 12 images of r = a0/a1 (mod q_hash) under the TWISTED C_12 = Gamma_12 x {+-1} action.

        A Galois conjugate relation is (sigma(a0), u_sigma*sigma(a1)) where sigma(tau0) = u_sigma^2 * tau0:
          K6_35: sigma_3: u = 1;  sigma_2: u = phi  =>  r -> phi^{-1} * sigma_2(r),  phi^{-1} = phi - 1
          K6_13: sigma (a -> a^2-2): u = c_6      =>  r -> c_6^{-1} * sigma(r)   (N(c_6) = -1)
        Each element is also negated (X -> -X).
        """
        q = self.q_hash
        orbit: List[Tuple[int, ...]] = []
        cur = tuple(x % q for x in r)
        if self.base_field == "K6_35":
            for _ in range(3):  # sigma_3^j(r), j = 0..2   (tau0 untwisted)
                twisted = self._k6_mul_mod(self.phi_inv, k6_35_sigma2(cur), q)
                for v in (cur, twisted):
                    orbit.append(v)
                    orbit.append(tuple((-x) % q for x in v))
                cur = tuple(x % q for x in k6_35_sigma3(cur))
        else:
            for _ in range(6):
                orbit.append(cur)
                orbit.append(tuple((-x) % q for x in cur))
                cur = self._k6_mul_mod(self.c6_inv, k6_13_galois_step(cur), q)
        return orbit

    def canonical_c12_key_ex(self, a0: Tuple[int, ...], a1: Tuple[int, ...]) -> Tuple[Optional[str], str]:
        """
        Projective unit + twisted C_12 Galois invariant hash over F_{q_hash^6}.
        Returns (key, "ok") or (None, reason) with reason in {"q_hash_non_invertible", "subfield_degenerate_orbit"}.
        Mirrors compute_projective_c12_key() in ../bn80-filtering-poc/include/k635_ring.hpp
        (which rejects orbit size < 12, see filter_upsge.cpp:767).
        """
        q = self.q_hash
        a0m = tuple(x % q for x in a0)
        a1m = tuple(x % q for x in a1)
        inv_a1 = self._k6_inv_mod(a1m, q)
        if inv_a1 is None:
            return None, "q_hash_non_invertible"
        r = self._k6_mul_mod(a0m, inv_a1, q)
        orbit = self.c12_orbit(r)
        if len(set(orbit)) < 12:
            return None, "subfield_degenerate_orbit"
        best = min(orbit)
        raw = f"{self.curve_id}|" + ",".join(str(x) for x in best)
        return hashlib.sha256(raw.encode("ascii")).hexdigest()[:32], "ok"

    def canonical_c12_key(self, a0: Tuple[int, ...], a1: Tuple[int, ...]) -> Optional[str]:
        """Canonical C_12 + projective-unit key, or None (non-invertible a1 or subfield-degenerate orbit)."""
        return self.canonical_c12_key_ex(a0, a1)[0]

    @staticmethod
    def _validate_vec(v: object) -> Tuple[Optional[Tuple[int, ...]], str]:
        """Strict type gate for untrusted coordinates: list of exactly 6 real ints (no bool), |x| <= 1e18."""
        if not isinstance(v, list):
            return None, "bad_type"
        if len(v) != 6:
            return None, "bad_dimension"
        for x in v:
            if type(x) is not int:  # rejects bool, float, str, None, nested lists, int subclasses
                return None, "non_integer_coord"
            if abs(x) > MAX_COORD_ABS:
                return None, "coord_out_of_range"
        return tuple(v), "ok"

    def verify_relation(
        self, a0: List[int], a1: List[int], q_hint: int = 1, extra_hints: Optional[List[int]] = None
    ) -> VerifyResult:
        try:
            return self._verify_relation(a0, a1, q_hint, extra_hints)
        except (TypeError, ValueError, OverflowError, RecursionError, MemoryError):
            return VerifyResult(False, "malformed_input")

    def _verify_relation(
        self, a0: List[int], a1: List[int], q_hint: int = 1, extra_hints: Optional[List[int]] = None
    ) -> VerifyResult:
        t0, why0 = self._validate_vec(a0)
        if t0 is None:
            return VerifyResult(False, why0)
        t1, why1 = self._validate_vec(a1)
        if t1 is None:
            return VerifyResult(False, why1)

        if type(q_hint) is not int or q_hint < 0 or q_hint > MAX_Q_HINT:
            return VerifyResult(False, "bad_q_hint")
        l_max = max(self.L_g, self.L_f)
        if extra_hints is not None:
            if not isinstance(extra_hints, list) or len(extra_hints) > MAX_EXTRA_HINTS:
                return VerifyResult(False, "bad_hints")
            for h in extra_hints:
                if type(h) is not int or h <= 1 or h > l_max:
                    return VerifyResult(False, "bad_hints")

        if all(x == 0 for x in t0) or all(x == 0 for x in t1):
            return VerifyResult(False, "degenerate_zero_side")

        # Integer content check (reject non-primitive Z-multiples)
        g_int = 0
        for x in t0 + t1:
            g_int = math.gcd(g_int, abs(x))
        if g_int != 1:
            return VerifyResult(False, f"non_primitive_content({g_int})")

        # Cheap O(1) structural gate first: twisted-C_12 orbit must have 12 distinct elements
        # (subfield-degenerate relations are dropped by the filter, filter_upsge.cpp:767).
        ckey, ckey_reason = self.canonical_c12_key_ex(t0, t1)
        if ckey is None:
            return VerifyResult(False, ckey_reason)

        # Exact O_K coprimality guard: gcd(N_K(a0), N_K(a1)) == 1 is sufficient;
        na0 = abs(self._norm(t0))
        na1 = abs(self._norm(t1))
        if na0 == 0 or na1 == 0:
            return VerifyResult(False, "zero_element_norm")

        ng, nf = self.eval_norms(t0, t1)
        if ng == 0 or nf == 0:
            return VerifyResult(False, "zero_tower_norm")

        # Reject non-coprime norms where a0, a1 share a prime ideal of O_K
        g_norm = math.gcd(na0, na1)
        if g_norm > 1:
            if math.gcd(g_norm, math.gcd(ng, nf)) > 1:
                if not self._are_coprime_ok(t0, t1, g_norm):
                    return VerifyResult(False, "non_coprime_OK_ideal")

        hints: List[int] = []
        if q_hint > 1:
            hints.append(q_hint)
        if extra_hints:
            hints.extend(extra_hints)

        ok_g, g_lps, r_g = check_bl_smooth(ng, self.B_g, self.L_g, self.max_lp, hints, base_field=self.base_field)
        if not ok_g:
            return VerifyResult(False, f"g_not_smooth:{r_g}", ng=ng, nf=nf, ng_bits=ng.bit_length(), nf_bits=nf.bit_length())

        ok_f, f_lps, r_f = check_bl_smooth(nf, self.B_f, self.L_f, self.max_lp, hints, base_field=self.base_field)
        if not ok_f:
            return VerifyResult(False, f"f_not_smooth:{r_f}", ng=ng, nf=nf, ng_bits=ng.bit_length(), nf_bits=nf.bit_length())

        return VerifyResult(
            ok=True,
            reason="ok",
            canonical_key=ckey,
            ng=ng,
            nf=nf,
            ng_bits=ng.bit_length(),
            nf_bits=nf.bit_length(),
            g_lps=g_lps,
            f_lps=f_lps,
        )

    def _are_coprime_ok(self, a0: Tuple[int, ...], a1: Tuple[int, ...], g_norm: int) -> bool:
        """Exact ideal coprimality check in O_K: returns False if a0, a1 share a prime ideal."""
        # Completely factor g_norm: trial division, then an explicit work-stack (is_prime / capped Pollard-Rho)
        rem = g_norm
        primes = set()
        for p in _init_small_primes():
            if rem % p == 0:
                primes.add(p)
                while rem % p == 0:
                    rem //= p
                if rem == 1:
                    break
        if rem > 1:
            fac = _factor_composite_stack(rem, [RHO_MAX_STEPS_PER_SIDE])
            if fac is None:
                return False  # cannot certify coprimality within the work budget -> reject
            primes.update(fac.keys())

        # For each rational prime ell | gcd(N(a0), N(a1)), check if (a0, a1) generates O_K / (ell)
        # i.e. rank of [M_{a0} | M_{a1}] mod ell == 6!
        basis = [tuple(1 if i == j else 0 for i in range(6)) for j in range(6)]
        for ell in sorted(primes):
            # Build 6 x 12 matrix over F_ell
            cols = [self._k6_mul_mod(a0, e, ell) for e in basis] + [self._k6_mul_mod(a1, e, ell) for e in basis]
            M = [[cols[c][r] % ell for c in range(12)] for r in range(6)]
            rank = 0
            for col in range(12):
                if rank == 6:
                    break
                piv = -1
                for row in range(rank, 6):
                    if M[row][col] != 0:
                        piv = row
                        break
                if piv < 0:
                    continue
                M[rank], M[piv] = M[piv], M[rank]
                inv_p = pow(M[rank][col], ell - 2, ell)
                for j in range(col, 12):
                    M[rank][j] = (M[rank][j] * inv_p) % ell
                for row in range(rank + 1, 6):
                    if M[row][col] != 0:
                        f = M[row][col]
                        for j in range(col, 12):
                            M[row][j] = (M[row][j] - f * M[rank][j]) % ell
                rank += 1
            if rank < 6:
                return False
        return True


def load_curve_config(path: str) -> Dict:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


if __name__ == "__main__":
    import argparse
    import sys

    parser = argparse.ArgumentParser(description="Verify BN STNFS JSONL relations (zero-trust PoUW)")
    parser.add_argument("--curve", required=True, help="Path to curve JSON config")
    parser.add_argument("--jsonl", required=True, help="Path to JSONL relations file")
    args = parser.parse_args()

    cfg = load_curve_config(args.curve)
    ver = BNRelationVerifier(cfg)
    seen = set()
    total = valid = dupes = invalid = 0
    with open(args.jsonl, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            total += 1
            obj = json.loads(line)
            res = ver.verify_relation(obj["a0"], obj["a1"], obj.get("q", 1))
            if not res.ok:
                invalid += 1
                print(f"[INVALID #{total}] {res.reason}")
            elif res.canonical_key in seen:
                dupes += 1
            else:
                seen.add(res.canonical_key)
                valid += 1
    print(
        f"[verify_share] curve={ver.curve_id} total={total} valid_unique={valid} "
        f"c12_dupes={dupes} invalid={invalid}"
    )
    sys.exit(0 if invalid == 0 else 1)
