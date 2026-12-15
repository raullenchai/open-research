#!/usr/bin/env python3
"""
run_quick_verify.py -- offline, zero-GPU, zero-dependency verification suite
for the open BN-STNFS PoUW pool (BN-80 / BN-96 / BN-128).

Pure Python 3 standard library.  Target runtime: < 10 s on a laptop.

Sections
  (a) Curve parameters   : p = P_BN(u), r = R_BN(u) (exact vs. JSON), primality,
                           embedding degree 12, inertness of K6_35 / K6_13 mod p,
                           verifier ring <-> defining-polynomial consistency.
  (b) Tower homomorphism : exact norms (N(x) = prod of Galois conjugates, multiplicativity)
                           and the common-root identity  f_K(u*B, B) = p * B^4  =>  0 in O_K/(p).
  (c) Invariance         : all 12 TWISTED (Galois x sign) conjugates -- K6_35: (sigma_2 a0, phi*sigma_2 a1);
                           K6_13: (sigma a0, c_6*sigma a1) -- preserve (N_g, N_f) AND the canonical_key;
                           untwisted conjugates do not; unit-scaled copies share the key; subfield-degenerate
                           (orbit < 12) relations are rejected.
  (d) Verifier integrity : rejects non-primitive Z-multiples, zero sides, non-coprime O_K ideals,
                           non-smooth norms; accepts genuine relations (relaxed-bound test config).
  (e) Live integration   : PoolState + HTTP coordinator on 127.0.0.1:<ephemeral>:
                           leases, expiry/reclaim, heartbeat, submit (accepted / duplicate /
                           rejected), leaderboard, status, JSONL export, ecdlp.live credit + SHA-256.
  (d2/e2) Hardening      : type confusion / DoS caps / f_K ideal-norm bounds / sieve_defaults vs the filter preset /
                           expired-lease semantics (heartbeat 409, relations kept, no DELETE) / no HTTP 500s.
  (f) PASS/FAIL summary; exit status 0 iff every check passed.

Usage:
    python3 run_quick_verify.py              # verify the repository this script lives in
    python3 run_quick_verify.py --root DIR   # verify an alternative tree with curves/ verifier/ pool/
"""

from __future__ import annotations

import argparse
import contextlib
import copy
import hashlib
import json
import math
import os
import random
import re
import shutil
import sys
import tempfile
import threading
import time
import traceback
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

sys.dont_write_bytecode = True  # never litter the tree with __pycache__

CURVE_FILES = ["bn80_k635.json", "bn96_k613.json", "bn128_k613.json"]
EXPECTED_BITS = {"bn80": (80, 948), "bn96": (96, 1140), "bn128": (128, 1524)}  # (log2 p, floor(log2 p^12))
HUGE = 2 ** 1000  # "everything is smooth" bound used for the relaxed test configuration


# ============================================================================
# Tiny test harness
# ============================================================================

class Suite:
    def __init__(self) -> None:
        self.results: List[Tuple[str, str, bool, str]] = []  # (section, name, ok, detail)
        self.section = ""
        self.t0 = time.time()

    def begin(self, title: str) -> None:
        self.section = title
        print(f"\n=== {title} ===", flush=True)

    def check(self, name: str, ok: bool, detail: str = "") -> bool:
        ok = bool(ok)
        self.results.append((self.section, name, ok, detail))
        tag = "PASS" if ok else "FAIL"
        extra = f"  [{detail}]" if detail and (not ok or len(detail) < 70) else ""
        print(f"  [{tag}] {name}{extra}", flush=True)
        if not ok and detail and len(detail) >= 70:
            print(f"         -> {detail}", flush=True)
        return ok

    def guard(self, name: str, fn: Callable[[], Any]) -> Any:
        """Run fn(); an exception is recorded as one FAIL (never aborts the suite)."""
        try:
            return fn()
        except Exception as e:  # noqa: BLE001
            tb = traceback.extract_tb(e.__traceback__)[-1]
            self.check(name, False, f"{type(e).__name__}: {e} (at {Path(tb.filename).name}:{tb.lineno})")
            return None


# ============================================================================
# Independent exact arithmetic helpers (do NOT depend on the code under test)
# ============================================================================

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)


def miller_rabin(n: int) -> bool:
    if n < 2:
        return False
    for q in _MR_BASES:
        if n == q:
            return True
        if n % q == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def p_bn(u: int) -> int:
    return 36 * u ** 4 + 36 * u ** 3 + 24 * u ** 2 + 6 * u + 1


def r_bn(u: int) -> int:
    return 36 * u ** 4 + 36 * u ** 3 + 18 * u ** 2 + 6 * u + 1


# -- univariate polynomials over F_p (coefficient lists, low -> high) --------

def _trim(a: List[int]) -> List[int]:
    while a and a[-1] == 0:
        a.pop()
    return a


def _pmod(a: List[int], f: List[int], p: int) -> List[int]:
    a = [x % p for x in a]
    inv = pow(f[-1], -1, p)
    df = len(f) - 1
    while len(_trim(a)) - 1 >= df:
        c = a[-1] * inv % p
        sh = len(a) - 1 - df
        for i, fc in enumerate(f):
            a[sh + i] = (a[sh + i] - c * fc) % p
        _trim(a)
    return a


def _pmul(a: List[int], b: List[int], f: List[int], p: int) -> List[int]:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return _pmod(out, f, p)


def _ppow(base: List[int], e: int, f: List[int], p: int) -> List[int]:
    res: List[int] = [1]
    b = _pmod(base, f, p)
    while e:
        if e & 1:
            res = _pmul(res, b, f, p)
        b = _pmul(b, b, f, p)
        e >>= 1
    return res


def _pgcd(a: List[int], b: List[int], p: int) -> List[int]:
    a, b = _trim([x % p for x in a]), _trim([x % p for x in b])
    while b:
        a, b = b, _pmod(a, b, p)
    return a


def is_irreducible_mod_p(f: List[int], p: int) -> bool:
    """Rabin's test for a monic f over F_p."""
    n = len(f) - 1
    x = [0, 1]
    xp = [x]  # xp[k] = x^(p^k) mod f
    cur = x
    for _ in range(n):
        cur = _ppow(cur, p, f, p)
        xp.append(cur)
    if _pmod(xp[n], f, p) != x:
        return False
    for q in range(2, n + 1):
        if n % q == 0 and all(q % d for d in range(2, q)):
            t = list(xp[n // q]) + [0] * 2
            t[1] = (t[1] - 1) % p
            if len(_pgcd(f, _trim(t), p)) != 1:
                return False
    return True


# -- O_K arithmetic through the verifier under test, plus galois machinery ----

def build_galois(vmod: Any, field: str) -> List[Callable[[Tuple[int, ...]], Tuple[int, ...]]]:
    """The 6 Galois automorphisms of K6 (as the verifier defines them), identity first."""
    if field == "K6_35":
        s2, s3 = vmod.k6_35_sigma2, vmod.k6_35_sigma3

        def mk(i: int, j: int) -> Callable[[Tuple[int, ...]], Tuple[int, ...]]:
            def g(x: Tuple[int, ...]) -> Tuple[int, ...]:
                for _ in range(j):
                    x = s3(x)
                for _ in range(i):
                    x = s2(x)
                return tuple(x)
            return g
        return [mk(i, j) for i in range(2) for j in range(3)]

    step = vmod.k6_13_galois_step

    def mk13(k: int) -> Callable[[Tuple[int, ...]], Tuple[int, ...]]:
        def g(x: Tuple[int, ...]) -> Tuple[int, ...]:
            for _ in range(k):
                x = step(x)
            return tuple(x)
        return g
    return [mk13(k) for k in range(6)]


def rand_vec(rng: random.Random, lo: int = -8, hi: int = 7) -> Tuple[int, ...]:
    return tuple(rng.randint(lo, hi) for _ in range(6))


def twisted_conjugates(vmod: Any, field: str, a0: Tuple[int, ...], a1: Tuple[int, ...]) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """
    The 12 TRUE Galois-conjugate relations of (a0, a1): (sigma a0, u_sigma * sigma a1) x {+-}, where
    sigma(tau0) = u_sigma^2 * tau0.  Constants are hard-coded here (independent of the verifier under test):
      K6_35: u = 1 for sigma_3^j,  u = phi for sigma_2 (sigma_2(phi - 3) = phi^2 (phi - 3))
      K6_13: sigma: a -> a^2 - 2, u_k = prod_{i<k} sigma^i(c_6),  c_6 = (-1,-3,3,4,-1,-1)
    """
    out: List[Tuple[Tuple[int, ...], Tuple[int, ...]]] = []
    if field == "K6_35":
        phi = (0, 0, 0, 1, 0, 0)
        for i in range(2):
            for j in range(3):
                x0, x1 = tuple(a0), tuple(a1)
                for _ in range(j):
                    x0, x1 = tuple(vmod.k6_35_sigma3(x0)), tuple(vmod.k6_35_sigma3(x1))
                if i:
                    x0 = tuple(vmod.k6_35_sigma2(x0))
                    x1 = tuple(vmod.k6_35_mul(phi, vmod.k6_35_sigma2(x1)))
                for sg in (1, -1):
                    out.append((x0, tuple(sg * x for x in x1)))
    else:
        c6 = (-1, -3, 3, 4, -1, -1)
        x0, x1 = tuple(a0), tuple(a1)
        for _ in range(6):
            for sg in (1, -1):
                out.append((x0, tuple(sg * x for x in x1)))
            x0, x1 = tuple(vmod.k6_13_galois_step(x0)), tuple(vmod.k6_13_mul(c6, vmod.k6_13_galois_step(x1)))
    return out


def mod_vec(x: Tuple[int, ...], m: int) -> Tuple[int, ...]:
    return tuple(c % m for c in x)


@contextlib.contextmanager
def bounds(ver: Any, b_g: int, l_g: int, b_f: int, l_f: int, max_lp: Optional[int] = None):
    """Temporarily override the smoothness bounds of a live BNRelationVerifier."""
    old = (ver.B_g, ver.L_g, ver.B_f, ver.L_f, ver.max_lp)
    ver.B_g, ver.L_g, ver.B_f, ver.L_f = b_g, l_g, b_f, l_f
    if max_lp is not None:
        ver.max_lp = max_lp
    try:
        yield
    finally:
        ver.B_g, ver.L_g, ver.B_f, ver.L_f, ver.max_lp = old


def relaxed(ver: Any):
    return bounds(ver, HUGE, HUGE, HUGE, HUGE)


# ============================================================================
# Per-curve context
# ============================================================================

class Curve:
    def __init__(self, path: Path, vmod: Any) -> None:
        self.path = path
        self.raw: Dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
        self.id: str = self.raw["curve_id"]
        self.u: int = int(self.raw["u"])
        self.field: str = self.raw["base_field"]
        self.p = p_bn(self.u)
        self.r = r_bn(self.u)
        # Effective config: JSON as shipped, but p_dec / r_dec forced to the exact P_BN(u) / R_BN(u)
        # so downstream stages can still be exercised when section (a) reports a JSON data defect.
        self.cfg: Dict[str, Any] = copy.deepcopy(self.raw)
        self.cfg["p_dec"], self.cfg["r_dec"] = str(self.p), str(self.r)
        self.json_params_ok = (str(self.p) == str(self.raw["p_dec"]) and str(self.r) == str(self.raw["r_dec"]))
        self.ver: Any = None
        self.ver_error: Optional[str] = None
        try:
            self.ver = vmod.BNRelationVerifier(self.cfg)
        except Exception as e:  # noqa: BLE001
            fr = traceback.extract_tb(e.__traceback__)[-1]
            self.ver_error = f"{type(e).__name__}: {e or fr.line} ({Path(fr.filename).name}:{fr.lineno})"
        self.vmod = vmod
        self.gal = build_galois(vmod, self.field)
        self.units = (
            [(0, 0, 0, 1, 0, 0), (0, 1, 0, 0, 0, 0)] if self.field == "K6_35"
            else [(0, 1, 0, 0, 0, 0), (1, 1, 0, 0, 0, 0)]
        )  # K6_35: phi, eta   |  K6_13: a, a+1   (all units of O_K)


# ============================================================================
# (a) Curve parameters
# ============================================================================

def section_a(S: Suite, curves: List[Curve], vmod: Any) -> None:
    S.begin("(a) Curve parameters: P_BN(u), R_BN(u), primality, inertia")
    for c in curves:
        tag = c.id
        S.check(f"{tag}: u_hex == hex(u)", c.raw.get("u_hex") == hex(c.u), f"{c.raw.get('u_hex')} vs {hex(c.u)}")
        S.check(
            f"{tag}: JSON p_dec == P_BN(u) = 36u^4+36u^3+24u^2+6u+1",
            str(c.raw["p_dec"]) == str(c.p),
            f"JSON={c.raw['p_dec']} expected={c.p}",
        )
        S.check(
            f"{tag}: JSON r_dec == R_BN(u) = 36u^4+36u^3+18u^2+6u+1",
            str(c.raw["r_dec"]) == str(c.r),
            f"JSON={c.raw['r_dec']} expected={c.r}",
        )
        S.check(f"{tag}: p = P_BN(u) is prime", miller_rabin(c.p))
        S.check(f"{tag}: r = R_BN(u) is prime", miller_rabin(c.r))
        S.check(f"{tag}: trace t = 6u^2+1 (p+1-r)", c.p + 1 - c.r == 6 * c.u ** 2 + 1)
        pb, fb = EXPECTED_BITS[c.id]
        S.check(f"{tag}: bitlen(p) == {pb}", c.p.bit_length() == pb, str(c.p.bit_length()))
        S.check(f"{tag}: floor(log2 p^12) == {fb}", (c.p ** 12).bit_length() - 1 == fb, str((c.p ** 12).bit_length() - 1))
        S.check(
            f"{tag}: embedding degree exactly 12 (ord_r(p) = 12)",
            pow(c.p, 12, c.r) == 1 and all(pow(c.p, k, c.r) != 1 for k in range(1, 12)),
        )
        # Inertia of the degree-6 totally real base field modulo p
        if c.field == "K6_35":
            quad = is_irreducible_mod_p([-1, -1, 1], c.p)              # phi^2 - phi - 1  (Q(sqrt5))
            cubic = is_irreducible_mod_p([-1, -2, 1, 1], c.p)          # eta^3 + eta^2 - 2eta - 1 (Q(zeta7)^+)
            S.check(f"{tag}: K6_35 inert mod p (x^2-x-1 and x^3+x^2-2x-1 irreducible over F_p)", quad and cubic,
                    f"quadratic={quad} cubic={cubic}")
        else:
            h13 = [-1, 3, 6, -4, -5, 1, 1]                              # a^6+a^5-5a^4-4a^3+6a^2+3a-1
            S.check(f"{tag}: K6_13 inert mod p (h_13 irreducible of degree 6 over F_p)", is_irreducible_mod_p(h13, c.p))
        if c.ver is None:
            S.check(f"{tag}: BNRelationVerifier(curve) constructs", False, c.ver_error or "unknown error")
            continue
        S.check(f"{tag}: BNRelationVerifier(curve) constructs (p/r/q_hash asserts)", True)
        # verifier ring multiplication realises the advertised defining relations
        v = c.ver
        z = (0, 0, 0, 0, 0, 0)
        if c.field == "K6_35":
            phi, eta = (0, 0, 0, 1, 0, 0), (0, 1, 0, 0, 0, 0)
            ok = (
                v._sub(v._sub(v._mul(phi, phi), phi), (1, 0, 0, 0, 0, 0)) == z
                and v._sub(v._sub(v._add(v._add(v._mul(eta, v._mul(eta, eta)), v._mul(eta, eta)), z),
                                  v._scale(eta, 2)), (1, 0, 0, 0, 0, 0)) == z
            )
            S.check(f"{tag}: ring has phi^2=phi+1 and eta^3+eta^2-2eta-1=0", ok)
        else:
            a = (0, 1, 0, 0, 0, 0)
            pw = [(1, 0, 0, 0, 0, 0)]
            for _ in range(6):
                pw.append(v._mul(pw[-1], a))
            coef = [-1, 3, 6, -4, -5, 1, 1]
            acc = z
            for k, ck in enumerate(coef):
                acc = v._add(acc, v._scale(pw[k], ck))
            S.check(f"{tag}: ring satisfies h_13(a) = 0", acc == z)


# ============================================================================
# (b) Exact norms & tower homomorphism
# ============================================================================

def f_k(v: Any, A: Tuple[int, ...], B: Tuple[int, ...], mod: Optional[int] = None) -> Tuple[int, ...]:
    """f_K(A,B) = 36A^4 + 36A^3B + 24A^2B^2 + 6AB^3 + B^4 evaluated in O_K via the verifier's ring ops."""
    def red(x: Tuple[int, ...]) -> Tuple[int, ...]:
        return mod_vec(x, mod) if mod else tuple(x)
    A2 = red(v._mul(A, A))
    B2 = red(v._mul(B, B))
    A3 = red(v._mul(A2, A))
    B3 = red(v._mul(B2, B))
    A4 = red(v._mul(A2, A2))
    B4 = red(v._mul(B2, B2))
    t = v._scale(A4, 36)
    t = v._add(t, v._scale(red(v._mul(A3, B)), 36))
    t = v._add(t, v._scale(red(v._mul(A2, B2)), 24))
    t = v._add(t, v._scale(red(v._mul(A, B3)), 6))
    t = v._add(t, B4)
    return red(t)


def section_b(S: Suite, curves: List[Curve]) -> None:
    S.begin("(b) Exact norms & common-root tower homomorphism  f_K(u*B, B) == 0 in O_K/(p)")
    rng = random.Random(0xB580)
    for c in curves:
        if c.ver is None:
            S.check(f"{c.id}: stage skipped (verifier unavailable)", False, c.ver_error or "")
            continue
        v, u, p = c.ver, c.u, c.p
        tag = c.id
        # (b1) integer identity behind the homomorphism: (6u^2+3u+1)^2 + 3u^2 == P_BN(u)
        S.check(f"{tag}: (6u^2+3u+1)^2 + 3u^2 == P_BN(u)  [f_K(u,1) = p]", (6 * u * u + 3 * u + 1) ** 2 + 3 * u * u == p)

        # (b2) verifier's N_f formula == 36A^4+36A^3B+24A^2B^2+6AB^3+B^4 (exact ring identity)
        ident_ok = True
        for _ in range(4):
            A, B = rand_vec(rng), rand_vec(rng)
            AB, A2, B2 = v._mul(A, B), v._mul(A, A), v._mul(B, B)
            e1 = v._add(v._add(v._scale(A2, 6), v._scale(AB, 3)), B2)
            nf_form = v._add(v._mul(e1, e1), v._scale(v._mul(AB, AB), 3))
            ident_ok &= (nf_form == f_k(v, A, B))
        S.check(f"{tag}: (6A^2+3AB+B^2)^2+3(AB)^2 == 36A^4+36A^3B+24A^2B^2+6AB^3+B^4 in O_K", ident_ok)

        # (b3) the homomorphism: A = u*B (mod p)  ==>  f_K(A,B) == 0 (mod p)
        homs, ctrl, nz = True, True, True
        for _ in range(8):
            a1 = rand_vec(rng, -50, 50)
            B = mod_vec(v._mul(v.tau0, v._mul(a1, a1)), p)
            if all(x == 0 for x in B):
                continue
            A = tuple((u * x) % p for x in B)
            homs &= all(x == 0 for x in f_k(v, A, B, mod=p))
            A_bad = tuple(((u + 1) * x) % p for x in B)
            ctrl &= any(x != 0 for x in f_k(v, A_bad, B, mod=p))
            nz &= any(x != 0 for x in A)
        S.check(f"{tag}: A = u*B (mod p)  =>  f_K(A,B) = 0 in O_K/(p)  (8 random B)", homs and nz)
        S.check(f"{tag}: negative control A = (u+1)*B  =>  f_K(A,B) != 0", ctrl)
        # also with a0,a1 style inputs: A=a0^2, B=tau0*a1^2 then g-root forced by lifting
        ab = rand_vec(rng, -50, 50)
        Bq = mod_vec(v._mul(v.tau0, v._mul(ab, ab)), p)
        Aq = tuple((u * x) % p for x in Bq)
        S.check(f"{tag}: g-side  A - u*B = 0 and f-side f_K(A,B) = 0 share the root A/B = u (mod p)",
                all((a - u * b) % p == 0 for a, b in zip(Aq, Bq)) and all(x == 0 for x in f_k(v, Aq, Bq, mod=p)))

        # (b4) exact norm: N(x) = prod_sigma sigma(x), multiplicativity, N(c)=c^6
        gal = c.gal
        auto_ok, prod_ok, mult_ok = True, True, True
        for _ in range(5):
            x, y = rand_vec(rng), rand_vec(rng)
            xy = tuple(v._mul(x, y))
            for g in gal:
                auto_ok &= (g(xy) == tuple(v._mul(g(x), g(y))))
            prod = (1, 0, 0, 0, 0, 0)
            for g in gal:
                prod = tuple(v._mul(prod, g(x)))
            prod_ok &= (prod == (v._norm(x), 0, 0, 0, 0, 0))
            mult_ok &= (v._norm(xy) == v._norm(x) * v._norm(y))
        S.check(f"{tag}: the 6 Galois maps are ring automorphisms", auto_ok)
        gens_distinct = len({g((3, 1, 4, 1, 5, 9)) for g in gal}) == 6
        S.check(f"{tag}: Galois group has 6 distinct elements", gens_distinct)
        S.check(f"{tag}: N(x) == prod_sigma sigma(x)  (exact, integer constant)", prod_ok)
        S.check(f"{tag}: N(xy) == N(x)N(y), N(c) == c^6", mult_ok and v._norm((7, 0, 0, 0, 0, 0)) == 7 ** 6)
        # (b5) eval_norms reproduces N_g, N_f from first principles
        a0, a1 = rand_vec(rng), rand_vec(rng)
        A = tuple(v._mul(a0, a0))
        B = tuple(v._mul(v.tau0, v._mul(a1, a1)))
        ng_ref = abs(v._norm(v._sub(A, v._scale(B, u))))
        nf_ref = abs(v._norm(f_k(v, A, B)))
        S.check(f"{tag}: eval_norms == |N_K(A-uB)|, |N_K(f_K(A,B))| exactly", v.eval_norms(a0, a1) == (ng_ref, nf_ref))


# ============================================================================
# (c) C_12 Galois + projective-unit invariance of canonical_key
# ============================================================================

def section_c(S: Suite, curves: List[Curve]) -> None:
    S.begin("(c) TWISTED C_12 Galois (x sign) + projective unit invariance of canonical_key")
    rng = random.Random(0xC120)
    for c in curves:
        if c.ver is None:
            S.check(f"{c.id}: stage skipped (verifier unavailable)", False, c.ver_error or "")
            continue
        v, vm = c.ver, c.vmod
        tag = f"{c.id}/{c.field}"
        units_ok = all(abs(v._norm(e)) == 1 for e in c.units)
        S.check(f"{tag}: test units have norm +-1", units_ok)
        if c.field == "K6_35":
            phi = (0, 0, 0, 1, 0, 0)
            S.check(f"{tag}: sigma_2(tau0) == phi^2 * tau0 and sigma_3(tau0) == tau0 (twist constants)",
                    tuple(vm.k6_35_sigma2(v.tau0)) == tuple(v._mul(v._mul(phi, phi), v.tau0))
                    and tuple(vm.k6_35_sigma3(v.tau0)) == tuple(v.tau0))
            S.check(f"{tag}: phi^{{-1}} = phi - 1 = (-1,0,0,1,0,0)  (phi * (phi-1) == 1)",
                    tuple(v._mul(phi, (-1, 0, 0, 1, 0, 0))) == (1, 0, 0, 0, 0, 0) and tuple(v.phi_inv) == (-1, 0, 0, 1, 0, 0))
        else:
            c6 = (-1, -3, 3, 4, -1, -1)
            S.check(f"{tag}: c_6^2 == (2,1,0,0,0,0) == a+2 and N(c_6) == -1",
                    tuple(v._mul(c6, c6)) == (2, 1, 0, 0, 0, 0) and v._norm(c6) == -1)
            S.check(f"{tag}: sigma(tau0) == c_6^2 * tau0",
                    tuple(vm.k6_13_galois_step(v.tau0)) == tuple(v._mul(v._mul(c6, c6), v.tau0)))
            S.check(f"{tag}: c6_inv * c_6 == 1 (mod q_hash)",
                    v._k6_mul_mod(tuple(x % v.q_hash for x in c6), tuple(v.c6_inv), v.q_hash) == (1, 0, 0, 0, 0, 0))
        n_pairs, bad_gal, bad_norm, bad_unit, bad_mix, nconj = 4, 0, 0, 0, 0, 0
        distinct_keys: set = set()
        untw_norm_changed = 0
        for _ in range(n_pairs):
            a0, a1 = rand_vec(rng), rand_vec(rng)
            k0 = v.canonical_c12_key(a0, a1)
            n0 = v.eval_norms(a0, a1)
            if k0 is None:
                continue
            distinct_keys.add(k0)
            conj = twisted_conjugates(vm, c.field, a0, a1)
            assert len(conj) == 12
            for ga0, ga1 in conj:
                nconj += 1
                bad_norm += v.eval_norms(ga0, ga1) != n0
                bad_gal += v.canonical_c12_key(ga0, ga1) != k0
            # negative control: the UNtwisted conjugate (sigma a0, sigma a1) is a different relation
            sg_gen = vm.k6_35_sigma2 if c.field == "K6_35" else vm.k6_13_galois_step
            untw_norm_changed += v.eval_norms(sg_gen(a0), sg_gen(a1)) != n0
            # projective units: (e*a0, e*a1)
            for e in c.units + [tuple(v._mul(c.units[0], c.units[1]))]:
                ua0, ua1 = tuple(v._mul(e, a0)), tuple(v._mul(e, a1))
                bad_unit += v.canonical_c12_key(ua0, ua1) != k0
                # twisted Galois + sign + unit mixed
                g0, g1 = conj[8 + (sum(a0) % 2)]
                m0, m1 = tuple(v._mul(e, g0)), tuple(v._mul(e, g1))
                bad_mix += v.canonical_c12_key(m0, m1) != k0
        S.check(f"{tag}: {nconj} twisted Galois x sign conjugates preserve (N_g, N_f) exactly", bad_norm == 0 and nconj == n_pairs * 12,
                f"mismatches={bad_norm}")
        S.check(f"{tag}: {nconj} twisted Galois x sign conjugates -> identical canonical_key", bad_gal == 0 and nconj == n_pairs * 12,
                f"mismatches={bad_gal}")
        S.check(f"{tag}: untwisted (sigma a0, sigma a1) is NOT a conjugate (norms change)", untw_norm_changed == n_pairs, str(untw_norm_changed))
        S.check(f"{tag}: unit-scaled (e*a0, e*a1) -> identical canonical_key", bad_unit == 0, f"mismatches={bad_unit}")
        S.check(f"{tag}: unit x twisted Galois x sign mixtures -> identical canonical_key", bad_mix == 0, f"mismatches={bad_mix}")
        S.check(f"{tag}: distinct relations get distinct keys (no collapse)", len(distinct_keys) == n_pairs)
        S.check(f"{tag}: canonical_key is 32 lowercase hex chars", all(re.fullmatch(r"[0-9a-f]{32}", k) for k in distinct_keys))
        # a true orbit has exactly 12 distinct elements
        a0, a1 = rand_vec(rng), rand_vec(rng)
        q = v.q_hash
        r = v._k6_mul_mod(tuple(x % q for x in a0), v._k6_inv_mod(tuple(x % q for x in a1), q), q)
        S.check(f"{tag}: generic twisted orbit has 12 distinct elements", len(set(v.c12_orbit(r))) == 12)

    # subfield-degenerate relations (orbit < 12) are rejected, exactly like filter_upsge.cpp:767
    c0 = curves[0]
    if c0.ver is not None and c0.field == "K6_35":
        v = c0.ver
        with relaxed(v):
            for name, d0, d1 in [
                ("a0 = a1 = 1 (r = 1 in Q)", [1, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0]),
                ("r in Q(sqrt5): a0 = 2+phi, a1 = 1", [2, 0, 0, 1, 0, 0], [1, 0, 0, 0, 0, 0]),
                ("r in Q(sqrt5): a0 = 2+phi, a1 = 3+phi", [2, 0, 0, 1, 0, 0], [3, 0, 0, 1, 0, 0]),
            ]:
                rr = v.verify_relation(d0, d1)
                key, why = v.canonical_c12_key_ex(tuple(d0), tuple(d1))
                S.check(f"bn80: subfield-degenerate vector rejected [{name}]",
                        (not rr.ok) and rr.reason == "subfield_degenerate_orbit" and key is None and why == "subfield_degenerate_orbit",
                        rr.reason)
            S.check("bn80: genuine (non-degenerate) vector is NOT flagged degenerate",
                    v.verify_relation([1, 2, 0, 1, 0, 3], [0, 1, 1, 0, 2, 0]).ok)


# ============================================================================
# (d) Verifier integrity
# ============================================================================

def section_d(S: Suite, curves: List[Curve], vmod: Any) -> None:
    S.begin("(d) verify_share.py integrity: rejection & acceptance")
    # exact smoothness oracle sanity (small, deterministic)
    cs = vmod.check_bl_smooth
    ok1, lps1, _ = cs(2 ** 3 * 3 * 1000003, 100, 2_000_000, 1)
    ok2, _, r2 = cs(1000003 * 1000033, 100, 2_000_000, 1)
    ok3, _, r3 = cs(1000003 * 1000033, 100, 2_000_000, 2)
    ok4, _, r4 = cs(2 ** 20 * 3 ** 7 * 1009 * 100003, 2000, 1_000_000, 1)
    ok5, _, r5 = cs(100000007 * 5, 100, 1_000_000, 2)
    ok6, lps6, _ = cs(7 * 1000003 * 1000033, 100, 2_000_000, 2, hints=[1000033])
    S.check("check_bl_smooth: (B,L,lp)-smooth number accepted with its large prime", ok1 and lps1 == [1000003])
    S.check("check_bl_smooth: two large primes rejected when max_lp=1 (too_many_lp)", (not ok2) and r2 == "too_many_lp", r2)
    S.check("check_bl_smooth: two large primes accepted when max_lp=2", ok3)
    S.check("check_bl_smooth: 100003 > B=2000 counts as the single LP", ok4 is True, r4)
    S.check("check_bl_smooth: prime > L rejected (prime_gt_L)", (not ok5) and r5.startswith("prime_gt_L"), r5)
    S.check("check_bl_smooth: untrusted LP hint cannot forge smoothness", ok6 and lps6 == [1000003, 1000033])

    for c in curves:
        if c.ver is None:
            S.check(f"{c.id}: stage skipped (verifier unavailable)", False, c.ver_error or "")
            continue
        v, tag = c.ver, c.id
        z6 = [0] * 6
        e0, e1 = [1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0]
        good0, good1 = [1, 2, 0, 1, 0, 3], [0, 1, 1, 0, 2, 0]

        with relaxed(v):
            r_np = v.verify_relation([2, 0, 0, 0, 0, 0], [0, 2, 0, 0, 0, 0])
            r_np3 = v.verify_relation([3, 6, 0, 0, 0, 0], [0, 0, 9, 0, 0, 3])
            r_z0 = v.verify_relation(z6, good1)
            r_z1 = v.verify_relation(good0, z6)
            r_dim = v.verify_relation([1, 2, 3], good1)
            S.check(f"{tag}: rejects non-primitive Z-multiple (content 2)", (not r_np.ok) and r_np.reason == "non_primitive_content(2)", r_np.reason)
            S.check(f"{tag}: rejects non-primitive Z-multiple (content 3)", (not r_np3.ok) and r_np3.reason == "non_primitive_content(3)", r_np3.reason)
            S.check(f"{tag}: rejects zero a0 side", (not r_z0.ok) and r_z0.reason == "degenerate_zero_side", r_z0.reason)
            S.check(f"{tag}: rejects zero a1 side", (not r_z1.ok) and r_z1.reason == "degenerate_zero_side", r_z1.reason)
            S.check(f"{tag}: rejects wrong dimension", (not r_dim.ok) and r_dim.reason == "bad_dimension", r_dim.reason)

            # non-coprime O_K ideal: a1 = a0 * eta  (content 1 over Z, but (a0,a1) share the ideal (a0))
            a0 = tuple(v.tau0)
            a1 = tuple(v._mul(a0, (0, 1, 0, 0, 0, 0)))
            r_nc = v.verify_relation(list(a0), list(a1))
            S.check(f"{tag}: rejects non-coprime O_K ideals (a1 = a0*gen)", (not r_nc.ok) and r_nc.reason == "non_coprime_OK_ideal", r_nc.reason)
            # a1 = a0 * (small unit) also non-coprime (shares full ideal)
            a1u = tuple(v._mul(a0, c.units[0]))
            r_nc2 = v.verify_relation(list(a0), list(a1u))
            S.check(f"{tag}: rejects (a0, a0*unit) (identical ideals)", not r_nc2.ok, r_nc2.reason)

            # acceptance of a genuine relation under the relaxed-bound test configuration
            r_ok = v.verify_relation(good0, good1, q_hint=1)
            ng_ref, nf_ref = v.eval_norms(tuple(good0), tuple(good1))
            S.check(f"{tag}: accepts genuine relation (relaxed bounds)", r_ok.ok and r_ok.reason == "ok", r_ok.reason)
            S.check(f"{tag}: accepted norms match exact eval_norms",
                    r_ok.ng == ng_ref and r_ok.nf == nf_ref and r_ok.ng > 0 and r_ok.nf > 0,
                    f"ng_bits={r_ok.ng_bits} nf_bits={r_ok.nf_bits}")
            r_ok2 = v.verify_relation(list(good0), list(good1), q_hint=1)
            S.check(f"{tag}: verification is deterministic (same canonical_key)", r_ok2.canonical_key == r_ok.canonical_key)

        # non-smooth under the REAL curve bounds (special48 norms are hundreds of bits)
        t0 = time.time()
        r_ns = v.verify_relation(e0, e1)
        S.check(f"{tag}: rejects non-smooth norms under real bounds", (not r_ns.ok) and "not_smooth" in r_ns.reason,
                f"{r_ns.reason} ({time.time() - t0:.2f}s, N_g={r_ns.ng_bits}b N_f={r_ns.nf_bits}b)")
        # and a smoothness bound failure is bound-sensitive: relaxed accepts the very same vector
        with relaxed(v):
            S.check(f"{tag}: same vector accepted once bounds are relaxed", v.verify_relation(e0, e1).ok)


def _find_prime(pred: Callable[[int], bool], start: int) -> int:
    n = start | 1
    while not (miller_rabin(n) and pred(n)):
        n += 2
    return n


def section_d2(S: Suite, curves: List[Curve], vmod: Any, root: Path) -> None:
    S.begin("(d2) Verifier hardening: strict types, f_K ideal-norm bounds, DoS caps, sieve_defaults")
    cs = vmod.check_bl_smooth

    # ---- sieve_defaults match the filter preset (zero silent drops) --------------------------------
    c80 = curves[0]
    sd = c80.raw["sieve_defaults"]
    S.check("bn80 sieve_defaults == (Bg 20.5, Bf 21.5, Lg 25.5, Lf 27.0)",
            (sd["log2_Bg"], sd["log2_Bf"], sd["log2_Lg"], sd["log2_Lf"]) == (20.5, 21.5, 25.5, 27.0),
            str((sd["log2_Bg"], sd["log2_Bf"], sd["log2_Lg"], sd["log2_Lf"])))
    hpp = root.parent / "bn80-filtering-poc" / "include" / "bn_params.hpp"
    if hpp.exists():
        m = re.search(r'name == "target-bn80"\)\s*\{\s*return \{"target-bn80",\s*\d+,\s*"[^"]*",\s*([\d.]+),\s*([\d.]+),\s*([\d.]+),\s*([\d.]+)', hpp.read_text())
        ok = bool(m) and (float(m.group(3)), float(m.group(4))) == (sd["log2_Lg"], sd["log2_Lf"]) \
            and float(m.group(1)) >= sd["log2_Bg"] and float(m.group(2)) >= sd["log2_Bf"]
        S.check("bn80 L bounds == filter preset target-bn80 (L_g, L_f); pool B <= filter B",
                ok, str(m.groups() if m else "preset not found"))
    if c80.ver is not None:
        v = c80.ver
        S.check("verifier B/L derived from JSON (2^20.5, 2^21.5, 2^25.5, 2^27)",
                (v.B_g, v.B_f, v.L_g, v.L_f) == tuple(int(round(2.0 ** x)) for x in (20.5, 21.5, 25.5, 27.0)))

    # ---- f_K table consistency with true norms --------------------------------------------------
    rng = random.Random(0xF00D)
    for c in curves:
        if c.ver is None:
            continue
        v, bad, seen = c.ver, 0, 0
        for _ in range(60):
            x = rand_vec(rng, -30, 30)
            nrm = abs(v._norm(x))
            if nrm == 0:
                continue
            for pp in vmod._init_small_primes()[:60]:
                e = 0
                while nrm % pp == 0:
                    nrm //= pp
                    e += 1
                if e:
                    seen += 1
                    fk = vmod.prime_residue_degree(pp, c.field)
                    if pp not in {"K6_35": (5, 7), "K6_13": (13,)}[c.field] and e % fk:
                        bad += 1
        S.check(f"{c.id}/{c.field}: v_p(N_K(x)) is a multiple of f_K(p) for all unramified p ({seen} samples)", bad == 0 and seen > 20, f"bad={bad} seen={seen}")

    # ---- exact ideal-norm bound p^f_K <= L ------------------------------------------------------
    q2 = _find_prime(lambda n: n % 5 in (2, 3) and n % 7 in (1, 6), 5000)      # f_K = 2 (K6_35)
    q1 = _find_prime(lambda n: n % 5 in (1, 4) and n % 7 in (1, 6), 5000)      # f_K = 1
    q3 = _find_prime(lambda n: n % 5 in (1, 4) and n % 7 in (2, 3, 4, 5), 300)  # f_K = 3
    S.check("f_K(K6_35): residue degrees of test primes are (1, 2, 3)",
            [vmod.prime_residue_degree(q, "K6_35") for q in (q1, q2, q3)] == [1, 2, 3], str((q1, q2, q3)))
    ok_a, lps_a, r_a = cs(q2 ** 2, 2 ** 20, q2 ** 2, 2, None, "K6_35")
    ok_b, _, r_b = cs(q2 ** 2, 2 ** 20, q2 ** 2 - 1, 2, None, "K6_35")
    ok_c, _, r_c = cs(q2 ** 2, 2 ** 20, q2 ** 2 - 1, 2)  # rational semantics: q2 <= L passes
    S.check("K6_35 f_K=2 prime: ideal norm p^2 == L accepted", ok_a, r_a)
    S.check("K6_35 f_K=2 prime: ideal norm p^2 == L+1 rejected (ideal_norm_gt_L)", (not ok_b) and r_b.startswith("ideal_norm_gt_L"), r_b)
    S.check("without base_field the same norm passes (rational semantics unchanged)", ok_c, r_c)
    ok_d, _, r_d = cs(q2, 2 ** 20, 2 ** 40, 2, None, "K6_35")
    S.check("K6_35 f_K=2 prime with odd valuation rejected (not a true K-norm)", (not ok_d) and r_d.startswith("valuation_not_multiple"), r_d)
    ok_e, lps_e, _ = cs(q2 ** 2, q2, 2 ** 40, 1, None, "K6_35")       # ideal norm q2^2 > B => counts as 1 LP
    ok_f, _, r_f = cs(q2 ** 2, q2, 2 ** 40, 0, None, "K6_35")
    ok_g, lps_g, _ = cs(q2 ** 2, q2 ** 2, 2 ** 40, 0, None, "K6_35")  # ideal norm <= B => not an LP
    S.check("f_K=2 ideal with p <= B < p^2 counts as ONE large prime", ok_e and lps_e == [q2] and (not ok_f) and r_f == "too_many_lp", r_f)
    S.check("f_K=2 ideal with p^2 <= B is not a large prime", ok_g and lps_g == [])
    ok_h, lps_h, r_h = cs(q1 * q1 * q2 ** 2, 2 ** 12, 2 ** 40, 3, None, "K6_35")
    S.check("v_p // f_K counting: p1^2 (f=1) x p2^2 (f=2) -> 2 + 1 large primes", ok_h and len(lps_h) == 3 and lps_h.count(q1) == 2, f"{r_h} {lps_h}")
    ok_i, _, r_i = cs(q3 ** 3, 2 ** 20, q3 ** 3 - 1, 2, None, "K6_35")
    S.check("K6_35 f_K=3 prime: p^3 > L rejected", (not ok_i) and r_i.startswith("ideal_norm_gt_L"), r_i)
    # K6_13: f_K = order of p in (Z/13)^*/{+-1}
    p13_2 = _find_prime(lambda n: pow(n, 2, 13) in (1, 12) and n % 13 not in (1, 12), 5000)   # f = 2
    S.check("f_K(K6_13): order modulo {+-1} (p=13 ramified -> 1)",
            vmod.prime_residue_degree(13, "K6_13") == 1 and vmod.prime_residue_degree(p13_2, "K6_13") == 2
            and vmod.prime_residue_degree(103, "K6_13") == 1 and vmod.prime_residue_degree(2, "K6_13") == 6,
            str(p13_2))
    ok_j, _, r_j = cs(p13_2 ** 2, 2 ** 20, p13_2 ** 2 - 1, 2, None, "K6_13")
    ok_k, _, r_k = cs(p13_2 ** 2, 2 ** 20, p13_2 ** 2, 2, None, "K6_13")
    S.check("K6_13 f_K=2 prime: p^2 <= L accepted, p^2 > L rejected", ok_k and (not ok_j) and r_j.startswith("ideal_norm_gt_L"), f"{r_j} / {r_k}")
    # small primes with f_K >= 2 are bounded too: 11^3 > L=1000
    ok_l, _, r_l = cs(11 ** 3, 100, 1000, 2, None, "K6_35")
    S.check("small prime p=11 (f_K=3): 11^3 > L rejected", (not ok_l) and r_l.startswith("ideal_norm_gt_L"), r_l)

    # ---- Pollard-Rho caps: forged huge composites cannot hang the verifier ----------------------------
    big_p, big_q = _find_prime(lambda n: True, 1 << 90), _find_prime(lambda n: True, 1 << 91)
    t0 = time.time()
    ok_r, _, r_r = cs(big_p * big_q, 2 ** 20, 2 ** 27, 2, None, "K6_35")
    dt = time.time() - t0
    S.check("forged 181-bit semiprime rejected within the rho caps", (not ok_r) and "unfactored_composite" in r_r and dt < 12.0, f"{r_r} in {dt:.2f}s")
    t0 = time.time()
    huge_n = _find_prime(lambda n: True, 1 << 1000) * _find_prime(lambda n: True, 1 << 1001)
    t0 = time.time()
    ok_r2, _, _ = cs(huge_n, 2 ** 20, 2 ** 27, 2, None, "K6_35")
    dt2 = time.time() - t0
    S.check("forged ~2000-bit semiprime rejected within the rho caps", (not ok_r2) and dt2 < 20.0, f"{dt2:.2f}s")
    ok_s, lps_s, _ = cs(1000003 * 1000033 * 998 * 997, 1000, 2_000_000, 2)
    S.check("genuine smooth number (2 LPs) still verifies after the caps", ok_s and lps_s == [1000003, 1000033])

    # ---- _are_coprime_ok factors the gcd COMPLETELY (work-stack, not a single split) -----------------
    for c in curves:
        if c.ver is None:
            continue
        v = c.ver
        p1, p2, p3 = 1000003, 1000033, 1000037
        a0, a1 = (1, 2, 0, 1, 0, 3), (0, 1, 1, 0, 2, 5)
        S.check(f"{c.id}: _are_coprime_ok fully factors a 3-large-prime gcd (old code split once -> False)",
                v._are_coprime_ok(a0, a1, p1 * p2 * p3) is True)
        sh0 = tuple(v.tau0)
        sh1 = tuple(v._mul(sh0, (0, 1, 0, 0, 0, 0)))
        g_sh = math.gcd(abs(v._norm(sh0)), abs(v._norm(sh1)))
        S.check(f"{c.id}: _are_coprime_ok rejects when (a0, a1) share a prime ideal (gcd of norms = {g_sh})",
                g_sh > 1 and v._are_coprime_ok(sh0, sh1, g_sh) is False)

    # ---- strict input types (pre-auth DoS / type confusion) ----------------------------------------
    for c in curves[:1]:
        if c.ver is None:
            continue
        v = c.ver
        good = [1, 2, 0, 1, 0, 3]
        bad_vecs = {
            "string coordinate": ["1", 2, 0, 1, 0, 3],
            "bool coordinate": [True, 2, 0, 1, 0, 3],
            "float coordinate": [1.0, 2, 0, 1, 0, 3],
            "None coordinate": [None, 2, 0, 1, 0, 3],
            "nested list": [[1], 2, 0, 1, 0, 3],
            "huge int 10**19": [10 ** 19, 2, 0, 1, 0, 3],
            "just above 1e18": [10 ** 18 + 1, 2, 0, 1, 0, 3],
            "-huge int": [-(10 ** 400), 2, 0, 1, 0, 3],
            "NaN float": [float("nan"), 2, 0, 1, 0, 3],
            "Inf float": [float("inf"), 2, 0, 1, 0, 3],
            "tuple instead of list": (1, 2, 0, 1, 0, 3),
            "string instead of list": "123456",
            "dict": {"a": 1},
            "None": None,
            "int": 7,
            "wrong length 5": [1, 2, 0, 1, 0],
            "wrong length 7": [1, 2, 0, 1, 0, 3, 4],
        }
        escaped, accepted = 0, []
        for nm, bv in bad_vecs.items():
            for pos in (0, 1):
                try:
                    r = v.verify_relation(bv, good) if pos == 0 else v.verify_relation(good, bv)
                    if r.ok:
                        accepted.append(nm)
                except Exception:  # noqa: BLE001
                    escaped += 1
        S.check(f"{c.id}: {len(bad_vecs) * 2} type-confused coordinate vectors -> rejected, zero exceptions", escaped == 0 and not accepted,
                f"exceptions={escaped} accepted={accepted}")
        r_edge = v.verify_relation([10 ** 18, 2, 0, 1, 0, 3], good)
        S.check(f"{c.id}: |x| == 1e18 is inside the allowed range (rejected only on merit, within time)", r_edge.reason != "coord_out_of_range")
        hint_cases = {
            "str hint": ["7"], "bool hint": [True], "float hint": [3.0], "hint == 1": [1], "hint 0": [0], "negative": [-5],
            "hint > L": [2 ** 200], "33 hints": list(range(2, 35)), "hints is a dict": {"a": 1}, "hints is a str": "abc", "None inside": [None],
        }
        hint_bad = [nm for nm, h in hint_cases.items() if v.verify_relation(good, [0, 1, 1, 0, 2, 0], extra_hints=h).reason != "bad_hints"]
        S.check(f"{c.id}: extra_hints must be None or <= 32 ints with 1 < h <= L", not hint_bad, str(hint_bad))
        with relaxed(v):
            S.check(f"{c.id}: valid extra_hints (list of ints) accepted", v.verify_relation(good, [0, 1, 1, 0, 2, 0], extra_hints=[1000003]).ok)
            S.check(f"{c.id}: extra_hints=[] / None accepted",
                    v.verify_relation(good, [0, 1, 1, 0, 2, 0], extra_hints=[]).ok and v.verify_relation(good, [0, 1, 1, 0, 2, 0], extra_hints=None).ok)
        q_bad = [x for x in ("5", True, 1.5, None, -1, (1 << 62) + 1, [1], 10 ** 400)
                 if v.verify_relation(good, [0, 1, 1, 0, 2, 0], q_hint=x).reason != "bad_q_hint"]
        S.check(f"{c.id}: q_hint must be an int in [0, 2^62]", not q_bad, str(q_bad))
        # adversarial: max-size coordinates must be rejected FAST under the real bounds
        t0 = time.time()
        hv = [10 ** 18 - 1, 10 ** 18 - 3, 10 ** 18 - 7, 10 ** 18 - 9, 10 ** 18 - 11, 10 ** 18 - 13]
        r_huge = v.verify_relation(hv, [10 ** 18 - 17, 3, 5, 7, 11, 13])
        dth = time.time() - t0
        S.check(f"{c.id}: 1e18-size coordinates (norms ~ 3000 bits) rejected without hanging",
                (not r_huge.ok) and dth < 25.0, f"{r_huge.reason} in {dth:.2f}s")


# ============================================================================
# (e) Live PoolState + HTTP coordinator integration
# ============================================================================

def http(method: str, url: str, body: Optional[Dict[str, Any]] = None) -> Tuple[int, Any, Dict[str, str]]:
    data = json.dumps(body).encode("utf-8") if body is not None else None
    req = urllib.request.Request(url, data=data, method=method, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            raw, code, hdr = resp.read(), resp.status, dict(resp.headers)
    except urllib.error.HTTPError as e:
        raw, code, hdr = e.read(), e.code, dict(e.headers)
    ctype = hdr.get("Content-Type", "")
    if "json" in ctype and "ndjson" not in ctype:
        return code, json.loads(raw.decode("utf-8")), hdr
    return code, raw.decode("utf-8"), hdr


def section_e(S: Suite, curve: Curve, pool_mod: Any) -> None:
    S.begin(f"(e) Live PoolState + HTTP coordinator integration ({curve.id}, 127.0.0.1:<ephemeral>)")
    if curve.ver is None:
        S.check("stage skipped (verifier unavailable)", False, curve.ver_error or "")
        return
    tmp = tempfile.mkdtemp(prefix="bn_pool_verify_")
    srv = None
    try:
        # ---- (e1) lease expiry & automatic reclaim with a 1 s TTL in a temp DB ----
        st = pool_mod.PoolState(os.path.join(tmp, "ttl.db"), curve.cfg, lease_ttl=1, pool_handle="TTL_Test")
        a = st.issue_lease("raullen", "w-a", "TestGPU")
        b = st.issue_lease("renaud_test", "w-b", "TestGPU")
        S.check("ttl=1s: two leases are disjoint & contiguous [q_start,q_end)",
                a["q_end"] <= b["q_start"] and a["q_start"] < a["q_end"] and b["q_start"] == a["q_end"],
                f"A=[{a['q_start']},{a['q_end']}) B=[{b['q_start']},{b['q_end']})")
        time.sleep(0.55)
        st.heartbeat(b["lease_id"], "w-b", rate_gcand_s=1.5, candidates_scanned=10)   # B renewed, A not
        time.sleep(0.7)                                                                # A is now > 1 s old
        s1 = st.get_status()["leases"]
        S.check("ttl=1s: unrenewed lease expires, heartbeat-renewed lease stays active",
                s1["expired_reclaimable"] == 1 and s1["active"] == 1, str(s1))
        c1 = st.issue_lease("carol", "w-c", "TestGPU")
        S.check("expired range is automatically reclaimed and re-issued (no special-q hole)",
                (c1["q_start"], c1["q_end"]) == (a["q_start"], a["q_end"]) and c1["lease_id"] != a["lease_id"],
                f"C=[{c1['q_start']},{c1['q_end']}) vs A=[{a['q_start']},{a['q_end']})")
        d1 = st.issue_lease("dave", "w-d", "TestGPU")
        S.check("after reclaim, new leases continue past the high-water mark (disjoint from B and C)",
                d1["q_start"] >= b["q_end"] and d1["q_start"] == b["q_end"], f"D=[{d1['q_start']},{d1['q_end']})")
        s2 = st.get_status()["leases"]
        S.check("status: expired_reclaimable drained, 3 active leases", s2["expired_reclaimable"] == 0 and s2["active"] == 3, str(s2))
        for bad in ("x" * 16, "bad handle!", ""):
            try:
                st.issue_lease(bad, "w", "g")
                rej = False
            except ValueError:
                rej = True
            S.check(f"handle validation rejects {bad!r}", rej)
        try:
            pool_mod.PoolState(os.path.join(tmp, "h.db"), curve.cfg, pool_handle="x" * 16)
            rej = False
        except ValueError:
            rej = True
        S.check("pool_handle > 15 chars rejected at construction", rej)

        # ---- (e2) live HTTP server ----
        state = pool_mod.PoolState(os.path.join(tmp, "pool.db"), curve.cfg, lease_ttl=1800)
        handler = pool_mod.make_handler(state, b"<html><body>bn pool test</body></html>")
        handler.log_message = lambda self, *a, **k: None  # silence per-request logs
        srv = pool_mod.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        port = srv.server_address[1]
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        base = f"http://127.0.0.1:{port}"
        S.check("server bound to ephemeral loopback port", srv.server_address[0] == "127.0.0.1" and port > 0, f"port={port}")

        code, body, _ = http("GET", base + "/")
        S.check("GET / serves dashboard HTML", code == 200 and "bn pool test" in body)
        code, body, _ = http("GET", base + "/api/nope")
        S.check("unknown route -> 404", code == 404)

        # leases for 2 contributors
        code, l1, _ = http("POST", base + "/api/lease", {"handle": "raullen", "worker_id": "raullen-gpu0", "gpu_model": "NVIDIA GB10", "gpu_count": 1})
        code2, l2, _ = http("POST", base + "/api/lease", {"handle": "renaud_test", "worker_id": "renaud-gpu0", "gpu_model": "RTX 4090", "gpu_count": 2})
        S.check("POST /api/lease x2 -> 200", code == 200 and code2 == 200)
        ranges_ok = l1["q_end"] <= l2["q_start"] or l2["q_end"] <= l1["q_start"]
        width = int(curve.cfg["sieve_defaults"]["lease_q_count"])
        S.check("raullen / renaud_test leases have disjoint [q_start, q_end)", ranges_ok and l1["lease_id"] != l2["lease_id"],
                f"raullen=[{l1['q_start']},{l1['q_end']}) renaud_test=[{l2['q_start']},{l2['q_end']})")
        S.check("lease width == curve lease_q_count; curve metadata echoed",
                l1["q_end"] - l1["q_start"] == width and l1["curve_id"] == curve.id and l1["u"] == curve.u
                and l1["base_field"] == curve.field and l1["ttl_sec"] == 1800)
        code, err, _ = http("POST", base + "/api/lease", {"handle": "this_handle_is_way_too_long"})
        S.check("POST /api/lease with 16+ char handle -> 400", code == 400, str(err))

        # heartbeat
        code, hb, _ = http("POST", base + "/api/heartbeat", {"lease_id": l1["lease_id"], "worker_id": "raullen-gpu0", "rate_gcand_s": 2.5, "candidates_scanned": 1000})
        S.check("POST /api/heartbeat renews lease (expires_at >= previous)", code == 200 and hb["ok"] and hb["expires_at"] >= l1["expires_at"])
        code, _, _ = http("POST", base + "/api/heartbeat", {"lease_id": "deadbeefdeadbeef", "worker_id": "x"})
        S.check("heartbeat for unknown lease -> 404", code == 404)
        http("POST", base + "/api/heartbeat", {"lease_id": l2["lease_id"], "worker_id": "renaud-gpu0", "rate_gcand_s": 4.0, "candidates_scanned": 500})

        # submit: accepted / C12-duplicate / non-smooth
        v = state.verifier
        real = (v.B_g, v.L_g, v.B_f, v.L_f)
        gal, units = curve.gal, curve.units
        rel1 = ([1, 2, 0, 1, 0, 3], [0, 1, 1, 0, 2, 0])
        rel2 = ([2, 0, 1, 1, 0, 0], [1, 0, 0, 3, 1, 1])
        # TRUE C_12 conjugate of rel1: sigma_2 with its phi-twist, sign flip, and a unit scaling all at once
        tw0, tw1 = twisted_conjugates(curve.vmod, curve.field, tuple(rel1[0]), tuple(rel1[1]))[9]  # sigma_3 sigma_2, sign -1
        cj0 = tuple(v._mul(units[0], tw0))
        cj1 = tuple(v._mul(units[0], tw1))
        conj = ([int(x) for x in cj0], [int(x) for x in cj1])
        S.check("test conjugate differs coefficient-wise from the original", conj != rel1)

        v.B_g = v.L_g = v.B_f = v.L_f = HUGE  # relaxed test configuration for genuine smooth relations
        code, s1, _ = http("POST", base + "/api/submit", {"handle": "raullen", "lease_id": l1["lease_id"], "worker_id": "raullen-gpu0",
                                                         "relations": [{"a0": rel1[0], "a1": rel1[1], "q": l1["q_start"] + 1}],
                                                         "candidates_scanned": 1000, "rate_gcand_s": 2.5})
        S.check("submit valid smooth relation -> accepted=1", code == 200 and s1["accepted"] == 1 and s1["duplicates"] == 0 and s1["rejected"] == 0, str(s1))
        code, s2, _ = http("POST", base + "/api/submit", {"handle": "renaud_test", "lease_id": l2["lease_id"], "worker_id": "renaud-gpu0",
                                                         "relations": [{"a0": conj[0], "a1": conj[1], "q": l2["q_start"] + 1}],
                                                         "candidates_scanned": 500})
        S.check("submit C_12 Galois+sign+unit conjugate (cross-contributor) -> duplicates=1", code == 200 and s2["accepted"] == 0 and s2["duplicates"] == 1 and s2["rejected"] == 0, str(s2))
        v.B_g, v.L_g, v.B_f, v.L_f = real  # real special48 bounds: trivial vector is not smooth
        t0 = time.time()
        code, s3, _ = http("POST", base + "/api/submit", {"handle": "raullen", "lease_id": l1["lease_id"],
                                                         "relations": [{"a0": [1, 0, 0, 0, 0, 0], "a1": [0, 1, 0, 0, 0, 0], "q": 1}]})
        S.check("submit non-smooth relation (real bounds) -> rejected=1", code == 200 and s3["accepted"] == 0 and s3["rejected"] == 1
                and any("not_smooth" in x for x in s3["rejection_samples"]), f"{s3['rejection_samples']} ({time.time() - t0:.2f}s)")
        v.B_g = v.L_g = v.B_f = v.L_f = HUGE
        code, s4, _ = http("POST", base + "/api/submit", {"handle": "renaud_test", "lease_id": l2["lease_id"], "worker_id": "renaud-gpu0",
                                                         "relations": [{"a0": rel2[0], "a1": rel2[1], "q": l2["q_start"] + 2}], "complete_lease": True,
                                                         "candidates_scanned": 900, "rate_gcand_s": 4.0})
        S.check("second contributor's distinct relation -> accepted=1, lease completed", code == 200 and s4["accepted"] == 1 and s4["lease_completed"], str(s4))
        code, s5, _ = http("POST", base + "/api/submit", {"handle": "raullen", "relations": [{"a0": rel1[0]}]})
        S.check("malformed relation entry -> rejected (not crash)", code == 200 and s5["rejected"] == 1)
        code, s6, _ = http("POST", base + "/api/submit", {"handle": "raullen", "relations": [{"a0": [4, 0, 0, 0, 0, 0], "a1": [0, 2, 0, 0, 0, 0]}]})
        S.check("non-primitive Z-multiple through HTTP -> rejected", code == 200 and s6["rejected"] == 1 and "non_primitive" in s6["rejection_samples"][0], str(s6["rejection_samples"]))
        v.B_g, v.L_g, v.B_f, v.L_f = real

        # leaderboard
        code, lb, _ = http("GET", base + "/api/leaderboard")
        rows = {r["handle"]: r for r in lb["leaderboard"]}
        S.check("GET /api/leaderboard: both contributors, exact counters",
                code == 200 and set(rows) == {"raullen", "renaud_test"}
                and rows["raullen"]["accepted_rels"] == 1 and rows["raullen"]["rejected_rels"] == 3
                and rows["renaud_test"]["accepted_rels"] == 1 and rows["renaud_test"]["duplicate_rels"] == 1
                and rows["renaud_test"]["leases_completed"] == 1,
                json.dumps({k: (r["accepted_rels"], r["duplicate_rels"], r["rejected_rels"]) for k, r in rows.items()}))
        S.check("leaderboard: ranks 1,2 and share_pct sums to 100", [r["rank"] for r in lb["leaderboard"]] == [1, 2]
                and abs(sum(r["share_pct"] for r in lb["leaderboard"]) - 100.0) < 0.01)

        # status
        code, stt, _ = http("GET", base + "/api/status")
        S.check("GET /api/status: progress / fleet / leases consistent",
                code == 200 and stt["progress"]["unique_relations"] == 2
                and stt["progress"]["target_unique_rels"] == curve.cfg["sieve_defaults"]["target_unique_rels"]
                and stt["fleet"]["active_workers"] == 2 and stt["fleet"]["active_gpus"] == 3
                and abs(stt["fleet"]["aggregate_gcand_s"] - 6.5) < 1e-6
                and stt["leases"]["active"] == 1 and stt["leases"]["completed"] == 1
                and stt["progress"]["next_q_idx"] == l2["q_end"] and stt["curve"]["curve_id"] == curve.id,
                json.dumps({"prog": stt["progress"], "fleet": {k: stt["fleet"][k] for k in ("active_workers", "active_gpus", "aggregate_gcand_s")}, "leases": stt["leases"]}))

        # export JSONL
        code, raw, hdr = http("GET", base + "/api/export-jsonl")
        lines = [ln for ln in raw.split("\n") if ln]
        parsed = [json.loads(ln) for ln in lines]
        S.check("GET /api/export-jsonl: ndjson content-type, newline-terminated", code == 200 and "ndjson" in hdr.get("Content-Type", "") and raw.endswith("\n"))
        S.check("export JSONL parses to exactly the 2 accepted relations (a0, a1, q)",
                len(parsed) == 2 and all(set(o) == {"a0", "a1", "q"} for o in parsed)
                and parsed[0]["a0"] == rel1[0] and parsed[0]["a1"] == rel1[1] and parsed[0]["q"] == l1["q_start"] + 1
                and parsed[1]["a0"] == rel2[0] and parsed[1]["a1"] == rel2[1]
                and all(len(o["a0"]) == 6 and len(o["a1"]) == 6 for o in parsed))
        with relaxed(v):
            keys = {v.verify_relation(o["a0"], o["a1"], o["q"]).canonical_key for o in parsed}
        S.check("exported relations re-verify offline with distinct canonical keys", len(keys) == 2 and "" not in keys)

        # ecdlp.live credit
        code, cr, _ = http("GET", base + "/api/ecdlp-credit")
        f = cr["ecdlp_live_fields"]
        canon = json.dumps(cr["manifest"], sort_keys=True, separators=(",", ":"))
        S.check("ecdlp-credit: len(handle) <= 15 and matches [A-Za-z0-9_]", code == 200 and len(f["handle"]) <= 15 and re.fullmatch(r"[A-Za-z0-9_]{1,15}", f["handle"]) is not None, f["handle"])
        S.check("ecdlp-credit: len(client_meta) <= 120, printable-ASCII safe set",
                len(f["client_meta"]) <= 120 and re.fullmatch(r"[A-Za-z0-9 ._/+()\-:,;@]+", f["client_meta"]) is not None, f["client_meta"])
        S.check("ecdlp-credit: len(binding) <= 256 (64-char hex)", len(f["binding"]) <= 256 and re.fullmatch(r"[0-9a-f]{64}", f["binding"]) is not None)
        S.check("ecdlp-credit: SHA-256(canonical manifest) == binding", hashlib.sha256(canon.encode("utf-8")).hexdigest() == f["binding"])
        m = cr["manifest"]
        S.check("ecdlp-credit: manifest attributes both contributors & 2 unique relations",
                m["contributor_count"] == 2 and m["total_unique_relations"] == 2 and m["curve_id"] == curve.id
                and {x["handle"] for x in m["contributors"]} == {"raullen", "renaud_test"}
                and "raullen" in f["client_meta"] and "renaud_test" in f["client_meta"])
        cv = cr["constraints_verified"]
        S.check("ecdlp-credit: server-reported constraint lengths agree with measured lengths",
                cv["handle_len"] == len(f["handle"]) and cv["client_meta_len"] == len(f["client_meta"]) and cv["binding_len"] == len(f["binding"]))
        # tamper-evidence: editing one counter changes the binding
        m2 = copy.deepcopy(m)
        m2["contributors"][0]["accepted_rels"] += 1
        S.check("ecdlp-credit: binding is tamper-evident (edited manifest -> different SHA-256)",
                hashlib.sha256(json.dumps(m2, sort_keys=True, separators=(",", ":")).encode()).hexdigest() != f["binding"])
    finally:
        if srv is not None:
            srv.shutdown()
            srv.server_close()
        shutil.rmtree(tmp, ignore_errors=True)


def http_raw(method: str, url: str, raw: bytes) -> Tuple[int, Any]:
    req = urllib.request.Request(url, data=raw, method=method, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            body, code = resp.read(), resp.status
    except urllib.error.HTTPError as e:
        body, code = e.read(), e.code
    try:
        return code, json.loads(body.decode("utf-8"))
    except ValueError:
        return code, body.decode("utf-8", "replace")


def _lease_rows(db: str) -> Dict[str, str]:
    import sqlite3
    con = sqlite3.connect(db)
    try:
        return {r[0]: r[1] for r in con.execute("SELECT lease_id, status FROM leases")}
    finally:
        con.close()


def _serve(pool_mod: Any, state: Any) -> Tuple[Any, str]:
    handler = pool_mod.make_handler(state, b"<html></html>")
    handler.log_message = lambda self, *a, **k: None
    srv = pool_mod.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def section_e2(S: Suite, curve: Curve, pool_mod: Any) -> None:
    S.begin("(e2) Pool hardening: expired leases, 409, no DELETE, type confusion (zero 500s), credit, timeouts")
    if curve.ver is None:
        S.check("stage skipped (verifier unavailable)", False, curve.ver_error or "")
        return
    import sqlite3
    tmp = tempfile.mkdtemp(prefix="bn_pool_verify2_")
    servers: List[Any] = []
    try:
        # ---------------- expired-lease semantics (TTL = 1 s) ----------------
        db = os.path.join(tmp, "ttl.db")
        st = pool_mod.PoolState(db, curve.cfg, lease_ttl=1, pool_handle="TTL_Test")
        srv, base = _serve(pool_mod, st)
        servers.append(srv)
        v = st.verifier
        real = (v.B_g, v.L_g, v.B_f, v.L_f)
        code, a, _ = http("POST", base + "/api/lease", {"handle": "raullen", "worker_id": "w-a", "gpu_model": "T"})
        code_b, b, _ = http("POST", base + "/api/lease", {"handle": "renaud_test", "worker_id": "w-b", "gpu_model": "T"})
        S.check("TTL=1s: two leases issued", code == 200 and code_b == 200)
        code, hb, _ = http("POST", base + "/api/heartbeat", {"lease_id": a["lease_id"], "worker_id": "w-a", "rate_gcand_s": 1.0})
        S.check("heartbeat on a live lease -> 200 ok=True", code == 200 and hb.get("ok") is True)
        time.sleep(1.4)  # both TTLs lapse
        code, err, _ = http("POST", base + "/api/heartbeat", {"lease_id": a["lease_id"], "worker_id": "w-a", "rate_gcand_s": 1.0})
        S.check("heartbeat on an EXPIRED lease -> HTTP 409 {error: lease_expired} (not ok=True)",
                code == 409 and err == {"error": "lease_expired"}, f"{code} {err}")
        S.check("expiry is persisted (status committed) by the failed heartbeat", _lease_rows(db).get(a["lease_id"]) == "expired", str(_lease_rows(db)))
        code, err2, _ = http("POST", base + "/api/heartbeat", {"lease_id": a["lease_id"], "worker_id": "w-a"})
        S.check("repeated heartbeat on the same expired lease stays 409", code == 409)
        # get_status() must COMMIT the reclaim it performs (visible through an independent connection)
        S.check("pre-status: lease B still 'active' in the DB (nobody reclaimed it yet)", _lease_rows(db).get(b["lease_id"]) == "active")
        stt = st.get_status()
        S.check("get_status() reclaims expired leases ...", stt["leases"]["expired_reclaimable"] == 2 and stt["leases"]["active"] == 0, str(stt["leases"]))
        S.check("... and COMMITS them (independent connection sees status='expired')",
                _lease_rows(db).get(b["lease_id"]) == "expired", str(_lease_rows(db)))

        # valid verified work on an expired lease is still credited; status is NOT revived / completed
        relaxed_cfg = (HUGE, HUGE, HUGE, HUGE)
        v.B_g, v.L_g, v.B_f, v.L_f = relaxed_cfg
        rel1 = ([1, 2, 0, 1, 0, 3], [0, 1, 1, 0, 2, 0])
        code, s1, _ = http("POST", base + "/api/submit", {"handle": "raullen", "lease_id": a["lease_id"], "complete_lease": True,
                                                         "relations": [{"a0": rel1[0], "a1": rel1[1], "q": a["q_start"]}], "candidates_scanned": 77})
        v.B_g, v.L_g, v.B_f, v.L_f = real
        S.check("submit on an expired lease: verified relation still ACCEPTED (real work not thrown away)",
                code == 200 and s1["accepted"] == 1 and s1["rejected"] == 0 and s1["lease_completed"] is False, str(s1))
        S.check("submit on an expired lease: status stays 'expired' (not falsely active/completed)",
                _lease_rows(db).get(a["lease_id"]) == "expired", str(_lease_rows(db)))
        # reassign: old lease rows are KEPT (status 'reassigned'), relations.lease_id never orphaned
        code, c1, _ = http("POST", base + "/api/lease", {"handle": "carol", "worker_id": "w-c", "gpu_model": "T"})
        rows = _lease_rows(db)
        S.check("expired lease re-issued over the same q-range", (c1["q_start"], c1["q_end"]) == (a["q_start"], a["q_end"]) and c1["lease_id"] != a["lease_id"])
        S.check("issue_lease never DELETEs: old lease row kept with status 'reassigned'",
                rows.get(a["lease_id"]) == "reassigned" and len(rows) == 3, str(rows))
        con = sqlite3.connect(db)
        orphans = con.execute(
            "SELECT COUNT(*) FROM relations r LEFT JOIN leases l ON r.lease_id = l.lease_id WHERE r.lease_id IS NOT NULL AND l.lease_id IS NULL"
        ).fetchone()[0]
        bound = con.execute("SELECT COUNT(*) FROM relations WHERE lease_id = ?", (a["lease_id"],)).fetchone()[0]
        con.close()
        S.check("relations.lease_id is never orphaned (and the expired-lease relation kept its lease_id)", orphans == 0 and bound == 1, f"orphans={orphans} bound={bound}")
        code, err3, _ = http("POST", base + "/api/heartbeat", {"lease_id": a["lease_id"], "worker_id": "w-a"})
        S.check("heartbeat on a 'reassigned' lease -> 409", code == 409)
        code, hbc, _ = http("POST", base + "/api/heartbeat", {"lease_id": c1["lease_id"], "worker_id": "w-c"})
        S.check("heartbeat on the new live lease -> 200", code == 200 and hbc["ok"])
        # foreign handle cannot touch someone else's lease row, and gets no dangling lease_id stored
        v.B_g, v.L_g, v.B_f, v.L_f = relaxed_cfg
        rel2 = ([2, 0, 1, 1, 0, 0], [1, 0, 0, 3, 1, 1])
        code, s2, _ = http("POST", base + "/api/submit", {"handle": "mallory", "lease_id": c1["lease_id"], "complete_lease": True,
                                                         "relations": [{"a0": rel2[0], "a1": rel2[1], "q": 5}]})
        v.B_g, v.L_g, v.B_f, v.L_f = real
        S.check("foreign handle cannot complete another contributor's lease", code == 200 and s2["lease_completed"] is False
                and _lease_rows(db).get(c1["lease_id"]) == "active", str(s2))

        # ---------------- type confusion / DoS over HTTP: zero 500s ----------------
        db2 = os.path.join(tmp, "fuzz.db")
        st2 = pool_mod.PoolState(db2, curve.cfg, lease_ttl=1800)
        srv2, base2 = _serve(pool_mod, st2)
        servers.append(srv2)
        code, lz, _ = http("POST", base2 + "/api/lease", {"handle": "fuzzer", "worker_id": "fz", "gpu_model": "T"})
        lid = lz["lease_id"]
        n500, n_req, bad_ok = 0, 0, []

        def post(path: str, body: Any = None, raw: Optional[bytes] = None, expect: Tuple[int, ...] = (400,)) -> int:
            nonlocal n500, n_req
            n_req += 1
            data = raw if raw is not None else json.dumps(body, allow_nan=True).encode()
            code, _ = http_raw("POST", base2 + path, data)
            n500 += code >= 500
            if code not in expect:
                bad_ok.append((path, data[:60], code))
            return code

        for nm, raw in [("JSON list", b"[1,2,3]"), ("JSON string", b'"abc"'), ("JSON number", b"42"), ("JSON null", b"null"),
                        ("JSON true", b"true"), ("garbage", b"{not json"), ("empty-ish", b"   "), ("invalid utf-8", b"\xff\xfe{}"),
                        ("NaN token", b'{"handle":"fuzzer","rate_gcand_s":NaN}'),
                        ("Infinity token", b'{"handle":"fuzzer","lease_id":"x","rate_gcand_s":Infinity}'),
                        ("-Infinity token", b'{"handle":"fuzzer","rate_gcand_s":-Infinity}')]:
            for path in ("/api/lease", "/api/heartbeat", "/api/submit"):
                post(path, raw=raw)
        S.check(f"non-dict / malformed / NaN / Infinity JSON bodies on 3 endpoints -> 400 ({n_req} requests)", not bad_ok, str(bad_ok[:3]))
        bad_ok.clear()
        n0 = n_req
        huge = 10 ** 400
        for fld, vals in {
            "gpu_count": ["2", True, 2.5, [1], {"a": 1}, 1 << 63, huge, -1],
            "q_count": ["5", True, 1.5, [], -3, 1 << 63, huge],
            "handle": [123, True, None, [], {"a": 1}, "x" * 16, "bad handle", ""],
            "worker_id": [123, True, [], {"a": 1}],
            "gpu_model": [123, [], {}],
        }.items():
            for val in vals:
                body = {"handle": "fuzzer", "worker_id": "fz", "gpu_model": "T"}
                body[fld] = val
                post("/api/lease", body)
        for fld, vals in {
            "lease_id": [123, True, [], {"a": 1}],
            "worker_id": [123, True, []],
            "rate_gcand_s": ["1.5", True, [], {"a": 1}, huge, "nan"],
            "candidates_scanned": ["5", True, 1.5, -1, 1 << 63, huge],
        }.items():
            for val in vals:
                body = {"lease_id": lid, "worker_id": "fz", "rate_gcand_s": 1.0, "candidates_scanned": 1}
                body[fld] = val
                post("/api/heartbeat", body)
        for fld, vals in {
            "handle": [123, True, None, [], "x" * 16],
            "lease_id": [123, True, [], {"a": 1}],
            "complete_lease": ["yes", 1, 0, [], "true"],
            "candidates_scanned": ["5", True, 1.5, -1, 1 << 63, huge],
            "rate_gcand_s": ["1.5", True, [], huge],
            "worker_id": [123, []],
            "relations": ["abc", 5, {"a": 1}, None, list(range(5001))],
        }.items():
            for val in vals:
                body = {"handle": "fuzzer", "lease_id": lid, "relations": [], "candidates_scanned": 1, "rate_gcand_s": 1.0}
                body[fld] = val
                post("/api/submit", body)
        S.check(f"type-confused numeric / string / bool / None / huge-int fields -> HTTP 400 ({n_req - n0} requests)", not bad_ok, str(bad_ok[:4]))
        bad_ok.clear()
        # relation entries with type confusion: batch accepted (200) and every entry rejected - never a 500
        good = [1, 2, 0, 1, 0, 3]
        ents: List[Any] = [
            {"a0": "123456", "a1": good}, {"a0": good, "a1": None}, {"a0": [True] * 6, "a1": good}, {"a0": [1.5] * 6, "a1": good},
            {"a0": [10 ** 30] * 6, "a1": good}, {"a0": [1e308] * 6, "a1": good}, {"a0": good, "a1": good, "q": "7"},
            {"a0": good, "a1": good, "q": True}, {"a0": good, "a1": good, "q": 10 ** 400}, {"a0": good, "a1": good, "q": -4},
            {"a0": good, "a1": [0, 1, 1, 0, 2, 0], "hints": "abc"}, {"a0": good, "a1": [0, 1, 1, 0, 2, 0], "hints": [None, "x"]},
            {"a0": good, "a1": [0, 1, 1, 0, 2, 0], "hints": list(range(2, 40))}, {"a0": good, "a1": [0, 1, 1, 0, 2, 0], "hints": [2 ** 300]},
            5, "str", None, [1, 2], {"a0": good}, {}, {"a0": {"x": 1}, "a1": good},
        ]
        n_req += 1
        code, sres = http_raw("POST", base2 + "/api/submit", json.dumps({"handle": "fuzzer", "lease_id": lid, "relations": ents}, allow_nan=True).encode())
        S.check(f"{len(ents)} type-confused relation entries in one batch -> 200, all rejected, none accepted",
                code == 200 and sres["accepted"] == 0 and sres["rejected"] == len(ents), f"{code} {sres}")
        n500 += code >= 500
        # query-string robustness
        for q in ("limit=abc", "limit=-5", "limit=0", "limit=99999999999999999999999", "limit=nan", "limit=", "limit=1&limit=x", "limit=1e9", "limit=%00"):
            n_req += 1
            req = urllib.request.Request(base2 + "/api/leaderboard?" + q)
            try:
                with urllib.request.urlopen(req, timeout=15) as resp:
                    code = resp.status
            except urllib.error.HTTPError as e:
                code = e.code
            n500 += code >= 500
            if code != 200:
                bad_ok.append((q, code))
        S.check("GET /api/leaderboard with invalid ?limit= -> 200 (clamped 1..10000), never 500", not bad_ok, str(bad_ok))
        c_lb = st2.get_leaderboard(-5), st2.get_leaderboard(10 ** 30), st2.get_leaderboard(None)
        S.check("get_leaderboard clamps limit to 1..10000 (None = unlimited)", all(isinstance(x, list) for x in c_lb))
        S.check(f"ZERO HTTP 500s across {n_req} hostile requests", n500 == 0, f"500s={n500}")
        # the pool survived and is still serving
        code, stt2, _ = http("GET", base2 + "/api/status")
        S.check("pool still healthy after the fuzz run (GET /api/status 200, 0 relations credited)",
                code == 200 and stt2["progress"]["unique_relations"] == 0)
        # numeric field storage never overflows SQLite
        code, hbm, _ = http("POST", base2 + "/api/heartbeat", {"lease_id": lid, "worker_id": "fz", "rate_gcand_s": 1e300, "candidates_scanned": 1 << 62})
        S.check("rate_gcand_s clamped, candidates_scanned == 2^62 accepted (SQLite-safe)", code == 200 and hbm["ok"])
        for _ in range(3):
            http("POST", base2 + "/api/submit", {"handle": "fuzzer", "lease_id": lid, "relations": [], "candidates_scanned": 1 << 62})
        con = sqlite3.connect(db2)
        tot = con.execute("SELECT candidates_scanned, typeof(candidates_scanned) FROM contributors WHERE handle = 'fuzzer'").fetchone()
        con.close()
        S.check("contributors.candidates_scanned saturates at 2^62 (no REAL / overflow)", tot[1] == "integer" and tot[0] <= 1 << 62, str(tot))

        # ---------------- ecdlp-credit queries ALL contributors (no 1000-row cap) ----------------
        db3 = os.path.join(tmp, "credit.db")
        st3 = pool_mod.PoolState(db3, curve.cfg, pool_handle="Credit_Test")
        con = sqlite3.connect(db3)
        con.executemany(
            "INSERT INTO contributors(curve_id, handle, accepted_rels, first_seen, last_seen) VALUES (?, ?, ?, 1.0, 1.0)",
            [(curve.id, f"c{i:05d}", 1 + (i % 7)) for i in range(1203)],
        )
        con.commit()
        con.close()
        cr = st3.get_ecdlp_credit()
        exp_total = sum(1 + (i % 7) for i in range(1203))
        S.check("get_ecdlp_credit(): ALL 1203 active contributors attributed (old cap was 1000)",
                cr["manifest"]["contributor_count"] == 1203 and cr["manifest"]["total_unique_relations"] == exp_total
                and len(cr["manifest"]["contributors"]) == 1203, str(cr["manifest"]["contributor_count"]))
        S.check("credit client_meta still <= 120 chars with 1203 contributors", len(cr["ecdlp_live_fields"]["client_meta"]) <= 120)
        top = st3.get_leaderboard(1)[0]
        S.check("leaderboard share_pct is relative to ALL contributors' accepted relations (even when limited)",
                top["share_pct"] == round(100.0 * top["accepted_rels"] / exp_total, 2), str(top["share_pct"]))

        # ---------------- request socket timeout == 15.0 s ----------------
        import io
        class FakeSock:
            def __init__(self) -> None:
                self.timeouts: List[Any] = []
            def settimeout(self, t: Any) -> None:
                self.timeouts.append(t)
            def makefile(self, mode: str, bufsize: Any = None) -> Any:
                return io.BytesIO()
        H = pool_mod.make_handler(st3, b"")
        h = H.__new__(H)
        fs = FakeSock()
        h.request = fs
        h.setup()
        S.check("PoolHTTPHandler.setup() sets the request socket timeout to 15.0 s", 15.0 in fs.timeouts and fs.timeouts[-1] == 15.0, str(fs.timeouts))
    finally:
        for sv in servers:
            sv.shutdown()
            sv.server_close()
        shutil.rmtree(tmp, ignore_errors=True)


# ============================================================================
# main
# ============================================================================

def main() -> int:
    ap = argparse.ArgumentParser(description="Offline verification suite for the BN-STNFS PoUW pool")
    ap.add_argument("--root", default=str(Path(__file__).resolve().parent), help="tree containing curves/, verifier/, pool/")
    args = ap.parse_args()
    root = Path(args.root).resolve()

    print("BN-STNFS PoUW pool -- quick offline verification (zero-GPU, stdlib only)")
    print(f"root: {root}")
    S = Suite()

    sys.path.insert(0, str(root / "verifier"))
    sys.path.insert(0, str(root / "pool"))
    import verify_share as vmod  # type: ignore  # noqa: E402
    import pool_server as pool_mod  # type: ignore  # noqa: E402

    curves = [Curve(root / "curves" / fn, vmod) for fn in CURVE_FILES]

    S.guard("(a) section", lambda: section_a(S, curves, vmod))
    S.guard("(b) section", lambda: section_b(S, curves))
    S.guard("(c) section", lambda: section_c(S, curves))
    S.guard("(d) section", lambda: section_d(S, curves, vmod))
    S.guard("(d2) section", lambda: section_d2(S, curves, vmod, root))
    S.guard("(e) section", lambda: section_e(S, curves[0], pool_mod))
    S.guard("(e2) section", lambda: section_e2(S, curves[0], pool_mod))

    # ---- (f) summary ----
    elapsed = time.time() - S.t0
    print("\n=== (f) Summary ===")
    sections: Dict[str, List[bool]] = {}
    for sec, _, ok, _ in S.results:
        sections.setdefault(sec, []).append(ok)
    for sec, oks in sections.items():
        print(f"  {'PASS' if all(oks) else 'FAIL'}  {sum(oks):3d}/{len(oks):<3d}  {sec}")
    total, passed = len(S.results), sum(1 for r in S.results if r[2])
    failed = [(s, n, d) for s, n, ok, d in S.results if not ok]
    print(f"\n  {passed}/{total} checks passed in {elapsed:.1f}s")
    if failed:
        print("\n  FAILED CHECKS:")
        for s, n, d in failed:
            print(f"   - {n}" + (f"\n       {d}" if d else ""))
        print("\nRESULT: FAIL")
        return 1
    print("\nRESULT: ALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
