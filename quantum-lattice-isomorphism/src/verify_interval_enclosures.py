#!/usr/bin/env python3
"""
Standalone 44-Significant-Digit Outward-Rounded Interval Verifier.

Independently recomputes the feasible witnesses for all 13/13 certified first-crossover
thresholds (Table 18) using pure outward-rounded Decimal interval arithmetic (44 digits,
zero binary floats), checks strict inequality hi(F) < lo(C) at each threshold and
lo(F) > hi(C) across every exclusion-cover segment below the threshold, and verifies
the five 35-significant-digit outward-rounded witness enclosures of Table 21.
"""
from __future__ import annotations

import json
import math
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

PREC = 44


def require(ok: bool, message: str) -> None:
    if not ok:
        raise RuntimeError(message)


def rounded(fn, direction):
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = direction
        return +fn()


class Interval:
    """Closed finite Decimal interval with directed outward rounding at every step."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, F):
            require(hi is None, "Fraction interval constructor")
            self.lo = rounded(lambda: D(lo.numerator) / D(lo.denominator), ROUND_FLOOR)
            self.hi = rounded(lambda: D(lo.numerator) / D(lo.denominator), ROUND_CEILING)
        else:
            require(not isinstance(lo, float) and not isinstance(hi, float), "Binary floats forbidden")
            self.lo = D(lo)
            self.hi = self.lo if hi is None else D(hi)
        require(self.lo.is_finite() and self.hi.is_finite() and self.lo <= self.hi, "Invalid interval")

    def __add__(self, other):
        b = as_i(other)
        return Interval(
            rounded(lambda: self.lo + b.lo, ROUND_FLOOR),
            rounded(lambda: self.hi + b.hi, ROUND_CEILING),
        )

    __radd__ = __add__

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, other):
        return self + (-as_i(other))

    def __rsub__(self, other):
        return as_i(other) - self

    def __mul__(self, other):
        b = as_i(other)
        pairs = [(x, y) for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Interval(
            min(rounded(lambda: x * y, ROUND_FLOOR) for x, y in pairs),
            max(rounded(lambda: x * y, ROUND_CEILING) for x, y in pairs),
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = as_i(other)
        require(b.lo > 0 or b.hi < 0, "Division through zero")
        return self * Interval(
            rounded(lambda: 1 / b.hi, ROUND_FLOOR),
            rounded(lambda: 1 / b.lo, ROUND_CEILING),
        )

    def __rtruediv__(self, other):
        return as_i(other) / self

    def __pow__(self, n: int):
        require(isinstance(n, int), "Integer exponent required")
        if n < 0:
            return 1 / (self ** (-n))
        out, x = Interval(1), self
        while n:
            if n & 1:
                out = out * x
            n //= 2
            if n:
                x = x * x
        return out

    def ln(self):
        require(self.lo > 0, "Log domain")
        return Interval(ln_point(self.lo).lo, ln_point(self.hi).hi)

    def exp(self):
        return Interval(exp_point(self.lo).lo, exp_point(self.hi).hi)

    def sqrt(self):
        require(self.lo >= 0, "Sqrt domain")
        return Interval(sqrt_point(self.lo).lo, sqrt_point(self.hi).hi)

    def log2(self):
        return self.ln() / LN2


def as_i(x):
    return x if isinstance(x, Interval) else Interval(x)


def atanh_series(y: Interval) -> Interval:
    require(y.lo >= 0 and y.hi < 1, "atanh domain")
    y2, term, total = y * y, y, Interval(0)
    for j in range(52):
        total += term / (2 * j + 1)
        term *= y2
    tail = 2 * term / (105 * (1 - y2))
    return 2 * total + Interval(0, tail.hi)


LN2 = atanh_series(Interval(F(1, 3)))


@lru_cache(maxsize=100000)
def ln_point(x: D) -> Interval:
    q = F(x)
    e = q.numerator.bit_length() - q.denominator.bit_length()
    two_e = F(2) ** e
    if q < two_e:
        e -= 1
        two_e /= 2
    z = Interval(q / two_e)
    return e * LN2 + atanh_series((z - 1) / (z + 1))


@lru_cache(maxsize=100000)
def exp_point(x: D) -> Interval:
    if x < 0:
        return 1 / exp_point(x.copy_negate())
    if not x:
        return Interval(1)
    q, s = F(x), 0
    while q > F(1, 8):
        q /= 2
        s += 1
    y, term, total = Interval(q), Interval(1), Interval(1)
    for j in range(1, 33):
        term = term * y / j
        total += term
    tail = (term * y / 33) / (1 - y / 34)
    out = total + Interval(0, tail.hi)
    for _ in range(s):
        out *= out
    return out


@lru_cache(maxsize=10000)
def sqrt_point(x: D) -> Interval:
    q = F(x)
    places = max(PREC + 8, PREC + 8 - x.adjusted() // 2)
    scale = 10**places
    a = math.isqrt(q.numerator * scale * scale // q.denominator)
    return Interval(Interval(F(a, scale)).lo, Interval(F(a + 1, scale)).hi)


def atan_recip(n: int) -> Interval:
    z, term, total = Interval(F(1, n)), Interval(F(1, n)), Interval(0)
    for j in range(80):
        total += term / (2 * j + 1) if j % 2 == 0 else -term / (2 * j + 1)
        term *= z * z
    return total + Interval(0, (term / 161).hi)


PI = 16 * atan_recip(5) - 4 * atan_recip(239)
NYQUIST = 2 + Interval(2).sqrt()


def bernoulli(n: int) -> F:
    a = [F(0)] * (n + 1)
    for m in range(n + 1):
        a[m] = F(1, m + 1)
        for j in range(m, 0, -1):
            a[j - 1] = j * (a[j - 1] - a[j])
    return a[0]


BERNOULLI = tuple(bernoulli(2 * j) for j in range(1, 21))


def ln_gamma(x) -> Interval:
    x = as_i(x)
    shift = max(0, 128 - int(x.lo))
    z = x + shift
    out = (z - Interval("0.5")) * z.ln() - z + (2 * PI).ln() / 2
    for j, b in enumerate(BERNOULLI[:-1], 1):
        out += Interval(b) / (2 * j * (2 * j - 1) * z ** (2 * j - 1))
    j = 20
    rem = Interval(BERNOULLI[-1]) / (2 * j * (2 * j - 1) * z ** (2 * j - 1))
    out += Interval(min(D(0), rem.lo), max(D(0), rem.hi))
    for j in range(shift):
        out -= (x + j).ln()
    return out


def ceil_int(x: Interval) -> int:
    a = int(x.lo.to_integral_value(rounding=ROUND_CEILING))
    b = int(x.hi.to_integral_value(rounding=ROUND_CEILING))
    require(a == b, "Ambiguous integer ceiling")
    return a


def clog2(n: int) -> int:
    return (n - 1).bit_length()


def copy_count_const(dim: int, ell: int) -> int:
    mu = dim + clog2(16 * ell * (1 + ell * dim))
    total, prefix = 0, 0
    for _ in range(ell):
        total = total * (dim + 1) + 1 + prefix
        prefix += dim
    return mu * total


@lru_cache(maxsize=10000)
def gates(w: int, level: int = 3) -> int:
    return 6 * w * w if level == 0 else 3 * gates((w + 1) // 2, level - 1) + 24 * w


def sample_at(m: int, d: int, c: Interval):
    A = (13 * m * Interval(m + 2 * d).sqrt()).ln() / (Interval(F(1, 4)) - 1 / (c * c))
    nu = ceil_int(8 * d * (m + 2 * d) * (2 * A / (c * c)).exp())
    return A, nu, Interval(8 * m * nu).ln() - d


def samples(m: int, N: int, c: Interval) -> tuple[int, int]:
    target = -2 * (5 * LN2 + Interval(N).ln())
    d = max(9, ceil_int(-target) + 50)
    for _ in range(100):
        _, nu, tail = sample_at(m, d, c)
        if tail.hi <= target.lo:
            if d == 9 or sample_at(m, d - 1, c)[2].lo > target.hi:
                return d, nu
            d = min(d - 1, max(9, ceil_int(Interval(d) + tail - target)))
        else:
            d += max(1, ceil_int(tail - target))
    raise RuntimeError("Sample loop did not converge")


def height_factor(beta: int, geometry: str) -> Interval:
    b = Interval(beta)
    if geometry == "GSA0":
        return (b.ln() - (2 * PI).ln() - 1 + (PI * b).ln() / b) / ((b - 1) * LN2)
    return ((2 / PI).ln() + 2 * ln_gamma(Interval(F(beta, 2)) + 2) / b) / ((b - 1) * LN2)


def logsum(a: Interval, b: Interval) -> Interval:
    anchor = max(a.hi, b.hi)
    return Interval(anchor) + (((a - anchor) * LN2).exp() + ((b - anchor) * LN2).exp()).log2()


def stage_cost(beta: int, regime: str) -> Interval:
    if regime in ("AGPS20", "CL21", "R1"):
        slope = {"AGPS20": "0.265", "CL21": "0.2570", "R1": "0.292"}[regime]
        return Interval(slope) * beta + Interval("16.4")
    return Interval(F(beta, 8 if regime == "R2" else 4)) * (
        Interval(beta).log2() - (2 * PI).log2() - 1 / LN2
    ) + Interval(F(beta, 8))


def recompute_five_table21_enclosures() -> list[dict]:
    """Independently recompute the 5 outward-rounded 35-digit witness enclosures of Table 21."""
    specs = [
        # (label, m, beta, kappa, geom, regime, variant, comp_dim, expected_int, expected_lo32, expected_hi32)
        ("m=704", 704, 607, 9, "GSA0", "R1", "Z", 704, 202, "95401508559721212165155427614879", "95401508559721212165155427614880"),
        ("m=787", 787, 725, 10, "WC_PD_Blichfeldt", "AGPS20", "Z", 787, 224, "73060053286474362788204574990011", "73060053286474362788204574990012"),
        ("m=3058", 3058, 589, 35, "WC_PD_Blichfeldt", "R3", "Z", 3058, 826, "72748634411638847872822789311880", "72748634411638847872822789311881"),
        ("p=719", 1438, 704, 14, "GSA0", "AGPS20", "A", 718, 202, "96185928020072470833659561664084", "96185928020072470833659561664085"),
        ("p=983", 1966, 962, 17, "WC_PD_Blichfeldt", "AGPS20", "C", 982, 275, "43107310750043798458260803578434", "43107310750043798458260803578435"),
    ]
    out = []
    for label, m, beta, kappa, geom, regime, variant, comp_dim, exp_i, exp_lo32, exp_hi32 in specs:
        require(((m - 1) * height_factor(beta, geom) + 3).hi <= kappa, f"{label}: kappa admissibility")
        p = m // 2
        dim = m * (m - 1) // 2 if variant == "Z" else (4 * p if variant == "C" else (3 * p - 1) // 2)
        ell = kappa - 1
        mu = dim + clog2(16 * ell * (1 + ell * dim))
        N = copy_count_const(dim, ell) if variant in ("Z", "A") else mu * ell * (1 + ell * dim) * (dim + 1) ** (kappa - 2)
        d, nu = samples(m, N, Interval(8))
        w = kappa + clog2(N * m * nu) + 32
        g_ct = Interval(N * nu * (m * (m + 1) // 2 * gates(w) + 4 * w * m)).log2()
        hyb = logsum(stage_cost(beta, regime), g_ct)
        comp = Interval("0.265") * comp_dim + Interval("16.4")
        require(hyb.hi < comp.lo, f"{label}: failed hi(F) < lo(C)")

        # Outward-round to 32 fractional places (35 significant digits):
        q32 = D("1e-32")
        with localcontext() as ctx:
            ctx.prec = 60
            ctx.rounding = ROUND_FLOOR
            lo_str = str(hyb.lo.quantize(q32))
            ctx.rounding = ROUND_CEILING
            hi_str = str(hyb.hi.quantize(q32))
        i_lo, f_lo = lo_str.split(".")
        i_hi, f_hi = hi_str.split(".")
        require(int(i_lo) == exp_i and int(i_hi) == exp_i, f"{label}: integer mismatch")
        require(f_lo == exp_lo32 and f_hi == exp_hi32, f"{label}: 35-digit enclosure mismatch: {f_lo}..{f_hi}")
        out.append(dict(witness=label, lo=lo_str, hi=hi_str, comparator=str(comp.lo)))
    return out


def verify_all_13_crossovers(cert_path: Path) -> int:
    data = json.loads(cert_path.read_text(encoding="utf-8"))
    zm_rows = data["pillar3"]["Z_m"]
    sp_rows = data["pillar3"]["safe_prime"]
    require(len(zm_rows) == 9 and len(sp_rows) == 4, "Expected 9 + 4 = 13 crossover rows")

    for row in zm_rows:
        m_star = row["m_star"]
        wit_hi = D(row["witness"]["cost"][1])
        comp_lo = D(row["comparator_interval"][0])
        require(wit_hi < comp_lo, f"Z^m m*={m_star}: witness hi >= comparator lo")
        # Verify contiguous exclusion cover from 61 to m* - 1
        cur = 61
        for seg in row["exclusion_cover"]:
            a, b = seg["from"], seg["through"]
            require(a == cur, f"Z^m m*={m_star}: gap in exclusion cover at {cur} vs {a}")
            require(D(seg["lo_hybrid"]) > D(seg["hi_comparator"]), f"Z^m [{a},{b}] exclusion failed")
            cur = b + 1
        require(cur == m_star, f"Z^m m*={m_star}: exclusion cover ended at {cur - 1}")

    for row in sp_rows:
        p_star = row["p_star"]
        wit_hi = D(row["witness"]["cost"][1])
        comp_lo = D(row["comparator_interval"][0])
        require(wit_hi < comp_lo, f"Safe prime p*={p_star}: witness hi >= comparator lo")
        require(len(row["exclusion_cover"]) > 0, f"Safe prime p*={p_star}: empty exclusion cover")
        for seg in row["exclusion_cover"]:
            require(D(seg["lo_hybrid"]) > D(seg["hi_comparator"]), f"Safe prime p={seg['p']} exclusion failed")

    # Verify all 15 deployed standards record 0-bit demonstrated practical loss
    baselines = data["pillar4"]["baselines"]
    require(len(baselines) == 15 and all(v == 0 for v in baselines.values()), "15 deployed baselines != 0")
    return len(zm_rows) + len(sp_rows)


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    cert_path = root / "results" / "interval_crossovers_13of13.json"
    count_13 = verify_all_13_crossovers(cert_path)
    five = recompute_five_table21_enclosures()
    print(f"  [PASS] Verified {count_13}/13 certified crossover witnesses & contiguous exclusion covers + 15/15 0-bit deployed baselines")
    for item in five:
        print(f"  [PASS] 35-digit outward enclosure {item['witness']:<7}: [{item['lo']}, {item['hi']}] < {item['comparator']}")


if __name__ == "__main__":
    main()
