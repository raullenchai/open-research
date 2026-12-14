#pragma once

#include "bn_params.hpp"
#include "cyc_ring.hpp"
#include "int_wide.hpp"
#include "k635_ring.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace bn80 {

// ============================================================================
// Modular Polynomial & Finite Field Helpers (F_l, F_{l^2})
// ============================================================================
inline u64 inv_mod_u64(u64 a, u64 p) {
    return pow_mod_u64(a % p, p - 2, p);
}

// Tonelli-Shanks square root mod odd prime p; returns true if a is a square
inline bool sqrt_mod_u64(u64 a, u64 p, u64& out) {
    a %= p;
    if (a == 0) { out = 0; return true; }
    if (p == 2) { out = a; return true; }
    if (pow_mod_u64(a, (p - 1) >> 1, p) != 1) return false;
    if ((p & 3ULL) == 3) {
        out = pow_mod_u64(a, (p + 1) >> 2, p);
        return true;
    }
    u64 q = p - 1;
    int s = __builtin_ctzll(q);
    q >>= s;
    u64 z = 2;
    while (pow_mod_u64(z, (p - 1) >> 1, p) != p - 1) ++z;
    int m = s;
    u64 c = pow_mod_u64(z, q, p);
    u64 t = pow_mod_u64(a, q, p);
    u64 r = pow_mod_u64(a, (q + 1) >> 1, p);
    while (t != 1) {
        int i = 1;
        u64 t2 = mul_mod_u64(t, t, p);
        while (t2 != 1 && i < m) {
            t2 = mul_mod_u64(t2, t2, p);
            ++i;
        }
        u64 b = c;
        for (int j = 0; j < m - i - 1; ++j) b = mul_mod_u64(b, b, p);
        m = i;
        c = mul_mod_u64(b, b, p);
        t = mul_mod_u64(t, c, p);
        r = mul_mod_u64(r, b, p);
    }
    out = r;
    return true;
}

// Find all roots of t^2 - t - 1 == 0 mod p (p > 7, p % 5 in {1, 4})
inline bool roots_phi_mod_p(u64 p, u64 w[2]) {
    u64 m5 = p % 5;
    if (m5 != 1 && m5 != 4) return false;
    u64 s5 = 0;
    if (!sqrt_mod_u64(5 % p, p, s5)) return false;
    u64 inv2 = (p + 1) >> 1;
    w[0] = mul_mod_u64((1 + s5) % p, inv2, p);
    w[1] = mul_mod_u64((1 + p - s5) % p, inv2, p);
    if (w[0] > w[1]) std::swap(w[0], w[1]);
    return true;
}

// Polynomial helpers mod p (degree <= 3) for Cantor-Zassenhaus of t^3 + t^2 - 2t - 1
struct PolyFp {
    std::vector<u64> c; // c[0] + c[1]*t + ...
    void trim() { while (!c.empty() && c.back() == 0) c.pop_back(); }
    int deg() const { return static_cast<int>(c.size()) - 1; }
};

inline PolyFp poly_mod(PolyFp a, const PolyFp& b, u64 p) {
    a.trim();
    int db = b.deg();
    u64 inv_lc = inv_mod_u64(b.c[db], p);
    while (a.deg() >= db) {
        int shift = a.deg() - db;
        u64 factor = mul_mod_u64(a.c.back(), inv_lc, p);
        for (int i = 0; i <= db; ++i) {
            u64 sub = mul_mod_u64(factor, b.c[i], p);
            u64& cur = a.c[shift + i];
            cur = (cur >= sub) ? (cur - sub) : (cur + p - sub);
        }
        a.trim();
    }
    return a;
}

inline PolyFp poly_mul_mod(const PolyFp& a, const PolyFp& b, const PolyFp& m, u64 p) {
    if (a.c.empty() || b.c.empty()) return {};
    PolyFp r;
    r.c.assign(a.c.size() + b.c.size() - 1, 0);
    for (size_t i = 0; i < a.c.size(); ++i) {
        for (size_t j = 0; j < b.c.size(); ++j) {
            u64 prod = mul_mod_u64(a.c[i], b.c[j], p);
            r.c[i + j] += prod;
            if (r.c[i + j] >= p) r.c[i + j] -= p;
        }
    }
    return poly_mod(r, m, p);
}

inline PolyFp poly_pow_mod(PolyFp base, u64 exp, const PolyFp& m, u64 p) {
    PolyFp res{{1}};
    base = poly_mod(base, m, p);
    while (exp > 0) {
        if (exp & 1) res = poly_mul_mod(res, base, m, p);
        base = poly_mul_mod(base, base, m, p);
        exp >>= 1;
    }
    return res;
}

inline PolyFp poly_gcd(PolyFp a, PolyFp b, u64 p) {
    a.trim(); b.trim();
    while (!b.c.empty()) {
        PolyFp r = poly_mod(a, b, p);
        a = std::move(b);
        b = std::move(r);
    }
    if (!a.c.empty()) {
        u64 inv_lc = inv_mod_u64(a.c.back(), p);
        for (u64& x : a.c) x = mul_mod_u64(x, inv_lc, p);
    }
    return a;
}

// Find all 3 roots of t^3 + t^2 - 2t - 1 == 0 mod p (p > 7, p % 7 in {1, 6})
inline bool roots_eta_mod_p(u64 p, u64 e[3]) {
    u64 m7 = p % 7;
    if (m7 != 1 && m7 != 6) return false;
    PolyFp f{{p - 1, p - 2, 1, 1}}; // -1 - 2t + t^2 + t^3
    // Find one root via deterministic Cantor-Zassenhaus
    u64 r1 = 0;
    bool found = false;
    for (u64 a = 0; a < p && !found; ++a) {
        PolyFp lin{{a, 1}}; // t + a
        PolyFp pw = poly_pow_mod(lin, (p - 1) >> 1, f, p);
        if (pw.c.empty()) pw.c.push_back(0);
        pw.c[0] = (pw.c[0] == 0) ? (p - 1) : (pw.c[0] - 1);
        pw.trim();
        PolyFp g = poly_gcd(f, pw, p);
        if (g.deg() == 1) {
            r1 = (g.c[0] == 0) ? 0 : (p - g.c[0]);
            found = true;
        } else if (g.deg() == 2) {
            // Divide f by g to get the linear factor!
            // f = t^3 + t^2 - 2t - 1, g = t^2 + g1*t + g0 => sum of roots = -1 => r1 = -1 - (-g1) = g1 - 1
            r1 = (g.c[1] + p - 1) % p;
            found = true;
        }
    }
    if (!found) return false;
    // The other two roots are exact Galois conjugates: r2 = r1^2 - 2, r3 = 1 - r1 - r1^2!
    u64 r1_sq = mul_mod_u64(r1, r1, p);
    u64 r2 = (r1_sq + p - 2) % p;
    u64 r3 = (1 + 2 * p - r1 - r1_sq) % p;
    e[0] = r1; e[1] = r2; e[2] = r3;
    std::sort(e, e + 3);
    return true;
}

// ============================================================================
// F_{p^2} = F_p[phi] / (phi^2 - phi - 1) Arithmetic (for f_K = 2 primes on L_f)
// ============================================================================
struct Fp2 {
    u64 a = 0, b = 0; // a + b*phi
    bool is_zero() const { return a == 0 && b == 0; }
    bool operator==(const Fp2& o) const { return a == o.a && b == o.b; }
    bool operator<(const Fp2& o) const { return (a != o.a) ? (a < o.a) : (b < o.b); }
};

inline Fp2 fp2_add(Fp2 x, Fp2 y, u64 p) {
    u64 a = x.a + y.a; if (a >= p) a -= p;
    u64 b = x.b + y.b; if (b >= p) b -= p;
    return {a, b};
}

inline Fp2 fp2_sub(Fp2 x, Fp2 y, u64 p) {
    u64 a = (x.a >= y.a) ? (x.a - y.a) : (x.a + p - y.a);
    u64 b = (x.b >= y.b) ? (x.b - y.b) : (x.b + p - y.b);
    return {a, b};
}

inline Fp2 fp2_neg(Fp2 x, u64 p) {
    return {x.a == 0 ? 0 : p - x.a, x.b == 0 ? 0 : p - x.b};
}

inline Fp2 fp2_mul(Fp2 x, Fp2 y, u64 p) {
    // (a + b*phi)(c + d*phi) = (ac + bd) + (ad + bc + bd)*phi
    u64 ac = mul_mod_u64(x.a, y.a, p);
    u64 bd = mul_mod_u64(x.b, y.b, p);
    u64 ad = mul_mod_u64(x.a, y.b, p);
    u64 bc = mul_mod_u64(x.b, y.a, p);
    return {(ac + bd) % p, (ad + bc + bd) % p};
}

inline Fp2 fp2_conj(Fp2 x, u64 p) {
    // phi -> 1 - phi => (a + b) - b*phi
    return {(x.a + x.b) % p, x.b == 0 ? 0 : p - x.b};
}

inline Fp2 fp2_inv(Fp2 x, u64 p) {
    // N(a + b*phi) = a^2 + a*b - b^2
    u64 n = (mul_mod_u64(x.a, x.a, p) + mul_mod_u64(x.a, x.b, p) + p - mul_mod_u64(x.b, x.b, p)) % p;
    u64 inv_n = inv_mod_u64(n, p);
    Fp2 c = fp2_conj(x, p);
    return {mul_mod_u64(c.a, inv_n, p), mul_mod_u64(c.b, inv_n, p)};
}

inline Fp2 fp2_pow(Fp2 base, u128 exp, u64 p) {
    Fp2 res{1, 0};
    while (exp > 0) {
        if (exp & 1) res = fp2_mul(res, base, p);
        base = fp2_mul(base, base, p);
        exp >>= 1;
    }
    return res;
}

// Square root in F_{p^2} via norm reduction to F_p (exact for all odd primes p)
inline bool fp2_sqrt(Fp2 d, u64 p, Fp2& out) {
    if (d.is_zero()) { out = {0, 0}; return true; }
    u64 norm = (mul_mod_u64(d.a, d.a, p) + mul_mod_u64(d.a, d.b, p) + p - mul_mod_u64(d.b, d.b, p)) % p;
    u64 r0 = 0;
    if (!sqrt_mod_u64(norm, p, r0)) return false;
    // Tr(d) = 2*a + b; try s = (d +- r0) / sqrt(Tr(d) +- 2*r0)
    u64 tr = (2 * d.a + d.b) % p;
    for (int sign = 0; sign < 2; ++sign) {
        u64 eps_r0 = (sign == 0) ? r0 : (r0 == 0 ? 0 : p - r0);
        u64 T = (tr + 2 * eps_r0) % p;
        u64 u0 = 0;
        if (T != 0 && sqrt_mod_u64(T, p, u0)) {
            u64 inv_u0 = inv_mod_u64(u0, p);
            Fp2 num = fp2_add(d, {eps_r0, 0}, p);
            out = {mul_mod_u64(num.a, inv_u0, p), mul_mod_u64(num.b, inv_u0, p)};
            if (fp2_mul(out, out, p) == d) return true;
        }
    }
    // Special case: d + r0 == 0 (so d = -r0 in F_p, non-square in F_p)
    // Wait: if d.b == 0 and d.a is non-square in F_p, d.a / 5 IS a square in F_p (since 5 is non-square when f_2=2!)
    if (d.b == 0) {
        // (2*phi - 1)^2 = 4*phi^2 - 4*phi + 1 = 5!
        u64 s = 0;
        if (sqrt_mod_u64(mul_mod_u64(d.a, inv_mod_u64(5 % p, p), p), p, s)) {
            // s * (2*phi - 1) = (-s) + (2*s)*phi
            out = {s == 0 ? 0 : p - s, (2 * s) % p};
            if (fp2_mul(out, out, p) == d) return true;
        }
    }
    return false;
}

// ============================================================================
// Canonical Folded C_12 Ideal Key (Covers both g-side and f-side, f_K in {1, 2})
// ============================================================================
struct IdealKey {
    u64 ell = 0;
    u64 w = 0;      // phi root (f_K=1) or 0 (f_K=2)
    u64 e = 0;      // eta root
    u64 r0 = 0;     // r_X (f_K=1) or r_X.a (f_K=2)
    u64 r1 = 0;     // 0 (f_K=1) or r_X.b (f_K=2)
    uint8_t side = 0; // 0 = g-side, 1 = f-side
    uint8_t fk = 1;   // 1 or 2

    bool operator==(const IdealKey& o) const {
        return ell == o.ell && side == o.side && fk == o.fk &&
               w == o.w && e == o.e && r0 == o.r0 && r1 == o.r1;
    }
    bool operator<(const IdealKey& o) const {
        return std::tie(side, fk, ell, w, e, r0, r1) <
               std::tie(o.side, o.fk, o.ell, o.w, o.e, o.r0, o.r1);
    }
};

struct IdealKeyHash {
    size_t operator()(const IdealKey& k) const {
        u64 h = 1469598103934665603ULL;
        auto mix = [&](u64 x) { h ^= x; h *= 1099511628211ULL; };
        mix(k.ell); mix((static_cast<u64>(k.side) << 8) | k.fk);
        mix(k.w); mix(k.e); mix(k.r0); mix(k.r1);
        return static_cast<size_t>(h);
    }
};

// Advance f_K=1 ideal P = (ell, phi-w, eta-e, X-rX) by Gamma_12
inline void gamma12_ideal_fk1(
    u64 ell, bool eta_case_a, int s_p1,
    u64 w, u64 e, u64 rX,
    u64& w_out, u64& e_out, u64& rX_out
) {
    w_out = (1 + ell - w) % ell;
    u64 e2 = mul_mod_u64(e, e, ell);
    if (eta_case_a) {
        // Contravariant inverse of eta -> eta^2 - 2 is 1 - e - e^2
        e_out = (1 + 2 * ell - e - e2) % ell;
    } else {
        // Contravariant inverse of eta -> 1 - eta - eta^2 is e^2 - 2
        e_out = (e2 + ell - 2) % ell;
    }
    // rX' = (-s_p1 * w * rX) mod ell
    u64 wr = mul_mod_u64(w, rX, ell);
    if (s_p1 == 1) {
        rX_out = (wr == 0) ? 0 : (ell - wr);
    } else {
        rX_out = wr;
    }
}

// Advance f_K=2 ideal P = (ell, eta-e, X - (r0 + r1*phi)) by Gamma_12
inline void gamma12_ideal_fk2(
    u64 ell, bool eta_case_a, int s_p1,
    u64 e, Fp2 rX,
    u64& e_out, Fp2& rX_out
) {
    u64 e2 = mul_mod_u64(e, e, ell);
    if (eta_case_a) e_out = (1 + 2 * ell - e - e2) % ell;
    else            e_out = (e2 + ell - 2) % ell;
    // rX' = s_p1 * (phi - 1) * conj(rX) in F_{ell^2}
    Fp2 sp_phi_inv = (s_p1 == 1) ? Fp2{ell - 1, 1} : Fp2{1, ell - 1};
    rX_out = fp2_mul(sp_phi_inv, fp2_conj(rX, ell), ell);
}

// Fold ideal into canonical C_12 orbit representative.
// Returns true iff orbit size == 12 (else self-stabilized => vlog == 0 mod r!).
// Sets exp_out = j in [0..11] such that P = Gamma_12^j(rep).
inline bool fold_ideal_c12(
    const IdealKey& P, bool eta_case_a, int s_p1,
    IdealKey& rep_out, int& exp_out
) {
    IdealKey orb[12];
    IdealKey cur = P;
    IdealKey best = P;
    int best_m = 0;

    for (int m = 0; m < 12; ++m) {
        for (int prev = 0; prev < m; ++prev) {
            if (orb[prev] == cur) return false; // orbit size < 12 => vanishes!
        }
        orb[m] = cur;
        if (cur < best) {
            best = cur;
            best_m = m;
        }
        IdealKey nxt = cur;
        if (cur.fk == 1) {
            gamma12_ideal_fk1(cur.ell, eta_case_a, s_p1, cur.w, cur.e, cur.r0, nxt.w, nxt.e, nxt.r0);
        } else {
            Fp2 rx_nxt;
            gamma12_ideal_fk2(cur.ell, eta_case_a, s_p1, cur.e, Fp2{cur.r0, cur.r1}, nxt.e, rx_nxt);
            nxt.r0 = rx_nxt.a;
            nxt.r1 = rx_nxt.b;
        }
        cur = nxt;
    }
    rep_out = best;
    // best = Gamma_12^{best_m}(P) => P = Gamma_12^{(12 - best_m) % 12}(best)
    exp_out = (12 - best_m) % 12;
    return true;
}

// ============================================================================
// Root Finders for g(X) and f(X) mod q_K
// ============================================================================

// Unfolded g-side factor base ideal for MITM sieving (all f_K = 1)
struct GSideIdeal {
    u32 ell = 0;
    u32 w = 0;
    u32 e = 0;
    u32 rX = 0;
    uint8_t logp = 0;
};

// Special-q candidate on f-side (one canonical representative per C_12 orbit, f_K = 1)
struct SpecialQ {
    u64 q = 0;
    u64 w = 0;
    u64 e = 0;
    u64 rX = 0;
};

// Fast Eratosthenes sieve up to limit
inline std::vector<u32> sieve_primes_u32(u64 limit) {
    if (limit < 2) return {};
    std::vector<uint8_t> is_comp(static_cast<size_t>(limit + 1), 0);
    std::vector<u32> primes;
    primes.reserve(static_cast<size_t>(limit / std::max(1.0, std::log(static_cast<double>(limit)) - 1.1)));
    for (u64 i = 2; i <= limit; ++i) {
        if (!is_comp[i]) {
            primes.push_back(static_cast<u32>(i));
            if (i * i <= limit) {
                for (u64 j = i * i; j <= limit; j += i) is_comp[j] = 1;
            }
        }
    }
    return primes;
}

// Find all roots of Y^2 + Y + 1 == 0 in F_p (for Conj24 Eisenstein f-side)
inline int roots_eisenstein_fp(u64 p, u64 y_roots[2]) {
    if (p <= 3 || (p % 3) != 1) return 0;
    u64 neg3 = p - 3;
    u64 s3 = 0;
    if (!sqrt_mod_u64(neg3, p, s3)) return 0;
    u64 inv2 = (p + 1) >> 1;
    u64 y1 = mul_mod_u64((p - 1 + s3) % p, inv2, p);
    u64 y2 = mul_mod_u64((p - 1 + p - s3) % p, inv2, p);
    y_roots[0] = y1;
    if (y2 != y1) {
        y_roots[1] = y2;
        return 2;
    }
    return 1;
}

// Find all roots of P_BN(Y) = 36Y^4 + 36Y^3 + 24Y^2 + 6Y + 1 == 0 in F_p
inline int roots_pbn_fp(u64 p, u64 y_roots[4]) {
    u64 neg3 = (p >= 3) ? (p - 3) : 0;
    u64 s3 = 0;
    if (!sqrt_mod_u64(neg3, p, s3)) return 0;
    u64 inv12 = inv_mod_u64(12 % p, p);
    int cnt = 0;
    for (int sg = 0; sg < 2; ++sg) {
        u64 ss = (sg == 0) ? s3 : (p - s3);
        u64 b = (3 + ss) % p;
        // Disc = 6 * (-3 + ss)
        u64 disc = mul_mod_u64(6 % p, (p - 3 + ss) % p, p);
        u64 sd = 0;
        if (sqrt_mod_u64(disc, p, sd)) {
            u64 nb = (b == 0) ? 0 : (p - b);
            u64 y1 = mul_mod_u64((nb + sd) % p, inv12, p);
            u64 y2 = mul_mod_u64((nb + p - sd) % p, inv12, p);
            y_roots[cnt++] = y1;
            if (y2 != y1) y_roots[cnt++] = y2;
        }
    }
    return cnt;
}

// Find all roots of P_BN(Y) == 0 in F_{p^2} (used for f_K = 2 primes on L_f)
inline int roots_pbn_fp2(u64 p, Fp2 y_roots[4]) {
    Fp2 s3;
    if (!fp2_sqrt(Fp2{p - 3, 0}, p, s3)) return 0;
    u64 inv12 = inv_mod_u64(12 % p, p);
    int cnt = 0;
    for (int sg = 0; sg < 2; ++sg) {
        Fp2 ss = (sg == 0) ? s3 : fp2_neg(s3, p);
        Fp2 b = fp2_add(Fp2{3, 0}, ss, p);
        Fp2 disc = fp2_mul(Fp2{6 % p, 0}, fp2_add(Fp2{p - 3, 0}, ss, p), p);
        Fp2 sd;
        if (fp2_sqrt(disc, p, sd)) {
            Fp2 nb = fp2_neg(b, p);
            Fp2 cand[2] = {
                fp2_mul(fp2_add(nb, sd, p), Fp2{inv12, 0}, p),
                fp2_mul(fp2_sub(nb, sd, p), Fp2{inv12, 0}, p)
            };
            for (int k = 0; k < 2; ++k) {
                bool dup = false;
                for (int j = 0; j < cnt; ++j) if (y_roots[j] == cand[k]) dup = true;
                if (!dup) y_roots[cnt++] = cand[k];
            }
        }
    }
    return cnt;
}

// ============================================================================
// Factor Base Container + Barrett Trial-Division Primes for f-side
// ============================================================================
struct FactorBase {
    u64 B_g = 0;
    u64 B_f = 0;
    u64 L_g = 0;
    u64 L_f = 0;

    std::vector<GSideIdeal> g_unfolded;  // all active f_K=1 g-ideals <= B_g (12 per orbit)
    std::vector<u32> f_split_primes;     // rational primes <= B_f that can divide |N_f| (f_K=1,2,3)
    std::vector<u32> g_split_primes;     // rational primes <= B_g that split completely in L_g
    std::vector<u32> small_primes_256;   // all primes in (7, 256] for quick wheel stripping

    u64 fb_g_orbits = 0;
    u64 fb_f_orbits_fk1 = 0;
    u64 fb_f_orbits_fk2 = 0;
    u64 fb_f_unfolded_fk1 = 0;
    u64 fb_f_unfolded_fk2 = 0;

    void build(const BNParams& bp, u64 bg, u64 bf, u64 lg, u64 lf) {
        B_g = bg; B_f = bf; L_g = lg; L_f = lf;
        g_unfolded.clear();
        f_split_primes.clear();
        g_split_primes.clear();
        small_primes_256.clear();
        fb_g_orbits = 0;
        fb_f_orbits_fk1 = 0;
        fb_f_orbits_fk2 = 0;
        fb_f_unfolded_fk1 = 0;
        fb_f_unfolded_fk2 = 0;

        u64 max_b = std::max(B_g, B_f);
        auto primes = sieve_primes_u32(std::max<u64>(max_b, 256));
        for (u32 ell : primes) {
            if (ell <= 7) continue;
            if (ell <= 256) small_primes_256.push_back(ell);
            if (ell > max_b) continue;

            u64 m5 = ell % 5;
            u64 m7 = ell % 7;
            bool s5 = (m5 == 1 || m5 == 4);
            bool s7 = (m7 == 1 || m7 == 6);

            // g-side: only f_K = 1 (s5 && s7) unramified primes <= B_g
            if (ell <= B_g && s5 && s7 && !bp.is_ramified_g_prime(ell)) {
                u64 w[2], e[3];
                if (roots_phi_mod_p(ell, w) && roots_eta_mod_p(ell, e)) {
                    i64 c0_r = bp.g_c0 % static_cast<i64>(ell);
                    if (c0_r < 0) c0_r += static_cast<i64>(ell);
                    i64 c1_r = bp.g_c1 % static_cast<i64>(ell);
                    if (c1_r < 0) c1_r += static_cast<i64>(ell);
                    if (c0_r != 0 && c1_r != 0) {
                        u64 mu_ell = mul_mod_u64(static_cast<u64>(c0_r), inv_mod_u64(static_cast<u64>(c1_r), ell), ell);
                        u64 tau0_w0 = (w[0] + ell - 3) % ell;
                        u64 rhs0 = mul_mod_u64(mu_ell, tau0_w0, ell);
                        u64 r0 = 0;
                        if (rhs0 != 0 && sqrt_mod_u64(rhs0, ell, r0)) {
                            u64 tau0_w1 = (w[1] + ell - 3) % ell;
                            u64 rhs1 = mul_mod_u64(mu_ell, tau0_w1, ell);
                            u64 r1 = 0;
                            if (rhs1 != 0 && sqrt_mod_u64(rhs1, ell, r1)) {
                                g_split_primes.push_back(ell);
                                ++fb_g_orbits; // 12 ideals = exactly 1 C_12 orbit per split prime!
                                uint8_t lp = static_cast<uint8_t>(std::lround(std::log2(static_cast<double>(ell)) * 3.0));
                                u64 roots_w[2] = {r0, r1};
                                for (int wi = 0; wi < 2; ++wi) {
                                    u64 rpos = roots_w[wi];
                                    u64 rneg = ell - rpos;
                                    for (int ei = 0; ei < 3; ++ei) {
                                        g_unfolded.push_back({ell, static_cast<u32>(w[wi]), static_cast<u32>(e[ei]), static_cast<u32>(rpos), lp});
                                        g_unfolded.push_back({ell, static_cast<u32>(w[wi]), static_cast<u32>(e[ei]), static_cast<u32>(rneg), lp});
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // f-side: f_K = 1 (norm = ell <= B_f), f_K = 2 (Special48 only), and f_K = 3 for trial division
            if (ell <= B_f) {
                if (bp.poly_mode == PolyMode::Conj24) {
                    // f(X) = X^4 + tau0*X^2 + tau0^2 (Eisenstein degree-24)
                    if (s5 && s7) {
                        u64 y_roots[2];
                        int ny = roots_eisenstein_fp(ell, y_roots);
                        if (ny > 0) {
                            u64 w[2];
                            roots_phi_mod_p(ell, w);
                            int active_per_e = 0;
                            for (int wi = 0; wi < 2; ++wi) {
                                u64 tau_w = (w[wi] + ell - 3) % ell;
                                for (int yi = 0; yi < ny; ++yi) {
                                    u64 rhs = mul_mod_u64(y_roots[yi], tau_w, ell);
                                    u64 rx = 0;
                                    if (rhs != 0 && sqrt_mod_u64(rhs, ell, rx)) {
                                        active_per_e += 2;
                                    }
                                }
                            }
                            if (active_per_e > 0) {
                                f_split_primes.push_back(ell);
                                u64 unfolded = static_cast<u64>(active_per_e) * 3ULL;
                                fb_f_unfolded_fk1 += unfolded;
                                fb_f_orbits_fk1 += unfolded / 12ULL;
                            }
                        }
                    } else if (s5 && !s7 && static_cast<u64>(ell) * ell * ell <= B_f) {
                        // f_K = 3: zero-vlog primes that can still divide |N_f|
                        if (ell % 3 == 1) {
                            f_split_primes.push_back(ell);
                        }
                    }
                    // Note: for Conj24, f_K = 2 has ZERO roots in F_{ell^2} (since N(y*tau0) = 5*sq is non-square!)
                } else if (s5 && s7) {
                    // Special48 f_K = 1
                    u64 y_roots[4];
                    int ny = roots_pbn_fp(ell, y_roots);
                    if (ny > 0) {
                        u64 w[2];
                        roots_phi_mod_p(ell, w);
                        int active_per_e = 0;
                        for (int wi = 0; wi < 2; ++wi) {
                            u64 tau_w = (w[wi] + ell - 3) % ell;
                            for (int yi = 0; yi < ny; ++yi) {
                                u64 rhs = mul_mod_u64(y_roots[yi], tau_w, ell);
                                u64 rx = 0;
                                if (rhs != 0 && sqrt_mod_u64(rhs, ell, rx)) {
                                    active_per_e += 2;
                                }
                            }
                        }
                        if (active_per_e > 0) {
                            f_split_primes.push_back(ell);
                            u64 unfolded = static_cast<u64>(active_per_e) * 3ULL;
                            fb_f_unfolded_fk1 += unfolded;
                            fb_f_orbits_fk1 += unfolded / 12ULL;
                        }
                    }
                } else if (!s5 && s7 && static_cast<u64>(ell) * ell <= B_f) {
                    // Special48 f_K = 2: active size-12 orbits!
                    Fp2 y_roots[4];
                    int ny = roots_pbn_fp2(ell, y_roots);
                    if (ny > 0) {
                        Fp2 tau0_fp2{ell - 3, 1};
                        int active_per_e = 0;
                        for (int yi = 0; yi < ny; ++yi) {
                            Fp2 rhs = fp2_mul(y_roots[yi], tau0_fp2, ell);
                            Fp2 rx;
                            if (!rhs.is_zero() && fp2_sqrt(rhs, ell, rx)) {
                                active_per_e += 2;
                            }
                        }
                        if (active_per_e > 0) {
                            f_split_primes.push_back(ell);
                            u64 unfolded = static_cast<u64>(active_per_e) * 3ULL;
                            fb_f_unfolded_fk2 += unfolded;
                            fb_f_orbits_fk2 += unfolded / 12ULL;
                        }
                    }
                } else if (s5 && !s7 && static_cast<u64>(ell) * ell * ell <= B_f) {
                    // Special48 f_K = 3: zero-vlog primes, keep in trial-division list
                    u64 y_roots[4];
                    if (roots_pbn_fp(ell, y_roots) > 0) {
                        f_split_primes.push_back(ell);
                    }
                }
            }
        }
    }

    // Generate deterministic stream of f-side special-q orbit representatives in [q_min, q_max]
    static std::vector<SpecialQ> generate_f_special_qs(
        const BNParams& bp, u64 q_min, u64 q_max, size_t max_count
    ) {
        std::vector<SpecialQ> out;
        out.reserve(max_count);
        u64 q = (q_min < 181) ? 181 : q_min;
        if ((q & 1ULL) == 0) ++q;
        while (q <= q_max && out.size() < max_count) {
            u64 m5 = q % 5, m7 = q % 7;
            if ((m5 == 1 || m5 == 4) && (m7 == 1 || m7 == 6) && (q % 3 == 1) && is_prime_u64(q)) {
                u64 y_roots[4];
                int ny = (bp.poly_mode == PolyMode::Conj24)
                    ? roots_eisenstein_fp(q, y_roots)
                    : roots_pbn_fp(q, y_roots);
                if (ny > 0) {
                    u64 w[2], e[3];
                    roots_phi_mod_p(q, w);
                    roots_eta_mod_p(q, e);
                    std::vector<IdealKey> seen_reps;
                    for (int wi = 0; wi < 2; ++wi) {
                        u64 tau_w = (w[wi] + q - 3) % q;
                        for (int yi = 0; yi < ny; ++yi) {
                            u64 rhs = mul_mod_u64(y_roots[yi], tau_w, q);
                            u64 rx = 0;
                            if (rhs != 0 && sqrt_mod_u64(rhs, q, rx)) {
                                u64 cands[2] = {rx, q - rx};
                                for (u64 rc : cands) {
                                    IdealKey P{q, w[wi], e[0], rc, 0, 1, 1};
                                    IdealKey rep;
                                    int exp = 0;
                                    if (fold_ideal_c12(P, bp.eta_case_a, bp.s_p1, rep, exp)) {
                                        bool dup = false;
                                        for (const auto& s : seen_reps) {
                                            if (s == rep) { dup = true; break; }
                                        }
                                        if (!dup) {
                                            seen_reps.push_back(rep);
                                            out.push_back({rep.ell, rep.w, rep.e, rep.r0});
                                            if (out.size() >= max_count) break;
                                        }
                                    }
                                }
                            }
                            if (out.size() >= max_count) break;
                        }
                        if (out.size() >= max_count) break;
                    }
                }
            }
            q += 2;
        }
        return out;
    }

    // Generate deterministic stream of g-side special-q orbit representatives in [q_min, q_max]
    static std::vector<SpecialQ> generate_g_special_qs(
        const BNParams& bp, u64 q_min, u64 q_max, size_t max_count
    ) {
        std::vector<SpecialQ> out;
        out.reserve(max_count);
        u64 q = (q_min < 181) ? 181 : q_min;
        if ((q & 1ULL) == 0) ++q;
        while (q <= q_max && out.size() < max_count) {
            u64 m5 = q % 5, m7 = q % 7;
            if ((m5 == 1 || m5 == 4) && (m7 == 1 || m7 == 6) && !bp.is_ramified_g_prime(q) && is_prime_u64(q)) {
                i64 c0_r = bp.g_c0 % static_cast<i64>(q);
                if (c0_r < 0) c0_r += static_cast<i64>(q);
                i64 c1_r = bp.g_c1 % static_cast<i64>(q);
                if (c1_r < 0) c1_r += static_cast<i64>(q);
                if (c0_r != 0 && c1_r != 0) {
                    u64 w[2], e[3];
                    if (roots_phi_mod_p(q, w) && roots_eta_mod_p(q, e)) {
                        u64 mu_q = mul_mod_u64(static_cast<u64>(c0_r), inv_mod_u64(static_cast<u64>(c1_r), q), q);
                        u64 tau_w = (w[0] + q - 3) % q;
                        u64 rhs = mul_mod_u64(mu_q, tau_w, q);
                        u64 rx = 0;
                        if (rhs != 0 && sqrt_mod_u64(rhs, q, rx)) {
                            // All 12 ideals above q in L_g form a SINGLE C_12 orbit!
                            IdealKey P{q, w[0], e[0], rx, 0, 0, 1};
                            IdealKey rep;
                            int exp = 0;
                            if (fold_ideal_c12(P, bp.eta_case_a, bp.s_p1, rep, exp)) {
                                out.push_back({rep.ell, rep.w, rep.e, rep.r0});
                            }
                        }
                    }
                }
            }
            q += 2;
        }
        return out;
    }
};

// ============================================================================
// Exact Ideal Valuation & C_12 Folding for Any Smooth Relation (a0, a1)
// Handles f_K in {1, 2, 3, 6} and exact K_6-content stripping via t_K!
// ============================================================================

// Evaluate a in O_{K_6} mod (ell, phi-w, eta-e) -> F_ell
inline u64 eval_k6_fk1(const K6i128& a, u64 ell, u64 w, u64 e) {
    auto red = [ell](i128 x) -> u64 {
        i128 r = x % static_cast<i128>(ell);
        return static_cast<u64>(r < 0 ? r + static_cast<i128>(ell) : r);
    };
    u64 u = (red(a[0]) + mul_mod_u64(e, (red(a[1]) + mul_mod_u64(e, red(a[2]), ell)) % ell, ell)) % ell;
    u64 v = (red(a[3]) + mul_mod_u64(e, (red(a[4]) + mul_mod_u64(e, red(a[5]), ell)) % ell, ell)) % ell;
    return (u + mul_mod_u64(w, v, ell)) % ell;
}

// Evaluate a in O_{K_6} mod (ell, eta-e) -> F_{ell^2} = F_ell[phi]
inline Fp2 eval_k6_fk2(const K6i128& a, u64 ell, u64 e) {
    auto red = [ell](i128 x) -> u64 {
        i128 r = x % static_cast<i128>(ell);
        return static_cast<u64>(r < 0 ? r + static_cast<i128>(ell) : r);
    };
    u64 u = (red(a[0]) + mul_mod_u64(e, (red(a[1]) + mul_mod_u64(e, red(a[2]), ell)) % ell, ell)) % ell;
    u64 v = (red(a[3]) + mul_mod_u64(e, (red(a[4]) + mul_mod_u64(e, red(a[5]), ell)) % ell, ell)) % ell;
    return {u, v};
}

// Build CRT complementary element t_K in O_{K_6} (v_{q_K}(t_K) = 0, v_{q'}(t_K) >= 1 for q' != q_K)
inline K6i128 build_tK_fk1(u64 ell, u64 w, u64 e) {
    // t2 = phi - (1 - w) = (w - 1) + phi
    u64 wm1 = (w + ell - 1) % ell;
    K6i128 t2 = {static_cast<i128>(wm1), 0, 0, 1, 0, 0};
    // t3 = eta^2 + (e + 1)*eta + (e^2 + e - 2)
    u64 c0 = (mul_mod_u64(e, e, ell) + e + ell - 2) % ell;
    u64 c1 = (e + 1) % ell;
    K6i128 t3 = {static_cast<i128>(c0), static_cast<i128>(c1), 1, 0, 0, 0};
    K6i128 prod = k6_mul(t2, t3);
    for (int i = 0; i < 6; ++i) {
        i128 r = prod[i] % static_cast<i128>(ell);
        if (r < 0) r += static_cast<i128>(ell);
        prod[i] = r;
    }
    return prod;
}

inline K6i128 build_tK_fk2(u64 ell, u64 e) {
    // t2 = 1, t3 = eta^2 + (e + 1)*eta + (e^2 + e - 2)
    u64 c0 = (mul_mod_u64(e, e, ell) + e + ell - 2) % ell;
    u64 c1 = (e + 1) % ell;
    return {static_cast<i128>(c0), static_cast<i128>(c1), 1, 0, 0, 0};
}

inline K6i128 div_by_qK_once(const K6i128& x, const K6i128& tK, u64 ell) {
    K6i128 prod = k6_mul(x, tK);
    K6i128 out;
    for (int i = 0; i < 6; ++i) {
        assert(prod[i] % static_cast<i128>(ell) == 0);
        out[i] = prod[i] / static_cast<i128>(ell);
    }
    return out;
}

struct FoldedTerm {
    IdealKey rep;
    CycVal coeff;
};

// Decompose a single prime ell > 7 dividing |N_s(a0, a1)| with total multiplicity mult_ell
// into active size-12 C_12-folded ideal terms (with sign +1 on g-side, -1 on f-side).
// Returns false if a prime ideal fails smoothness bound max_ideal_norm or algebraic verification.
inline bool decompose_prime_at_relation(
    const K6i64& a0_in, const K6i64& a1_in,
    const BNParams& bp, uint8_t side, u64 ell, int mult_ell,
    u64 max_ideal_norm,
    std::vector<FoldedTerm>& out_terms
) {
    if (ell <= 7) return true;
    if (side == 0 && bp.is_ramified_g_prime(ell)) return true; // Ramified in L_g/K => orbit <= 6 => vlog == 0!
    u64 m5 = ell % 5, m7 = ell % 7;
    bool s5 = (m5 == 1 || m5 == 4);
    bool s7 = (m7 == 1 || m7 == 6);

    // f_K = 3 or 6: ALL ideals above ell on both L_g and L_f have orbit size < 12 => vlog == 0!
    if (!s7) return true; // f_3 = 3 => f_K in {3, 6} => orbit size <= 4 => vlog == 0 unconditionally!

    // On L_g, f_K = 2 also has orbit size < 12 => vlog == 0 unconditionally!
    // On L_f in Conj24 (X^4 + tau0*X^2 + tau0^2), f_K = 2 has NO roots in F_{ell^2} => pure K_6-content => vlog == 0!
    if ((side == 0 || bp.poly_mode == PolyMode::Conj24) && !s5) return true;

    K6i128 A0_orig = to_k6i128(a0_in);
    K6i128 A1_orig = to_k6i128(a1_in);
    const int sign = (side == 0) ? 1 : -1;

    if (s5 && s7) {
        // f_K = 1: up to 6 places (w[wi], e[ei])
        if (ell > max_ideal_norm) return false;
        u64 w[2], e[3];
        if (!roots_phi_mod_p(ell, w) || !roots_eta_mod_p(ell, e)) return false;

        int accounted = 0;
        const int deg_s = (side == 0) ? 2 : ((bp.poly_mode == PolyMode::Conj24) ? 4 : 8);
        i64 c0_r = bp.g_c0 % static_cast<i64>(ell);
        if (c0_r < 0) c0_r += static_cast<i64>(ell);
        i64 c1_r = bp.g_c1 % static_cast<i64>(ell);
        if (c1_r < 0) c1_r += static_cast<i64>(ell);
        const u64 c0_mod = static_cast<u64>(c0_r);
        const u64 c1_mod = static_cast<u64>(c1_r);

        for (int wi = 0; wi < 2; ++wi) {
            u64 tau_w = (w[wi] + ell - 3) % ell;
            for (int ei = 0; ei < 3; ++ei) {
                K6i128 a0 = A0_orig, a1 = A1_orig;
                u64 v0 = eval_k6_fk1(a0, ell, w[wi], e[ei]);
                u64 v1 = eval_k6_fk1(a1, ell, w[wi], e[ei]);

                // Strip K_6-content q_K^cnt | gcd(a0, a1)
                K6i128 tK{};
                bool have_tK = false;
                while (v0 == 0 && v1 == 0) {
                    if (!have_tK) { tK = build_tK_fk1(ell, w[wi], e[ei]); have_tK = true; }
                    a0 = div_by_qK_once(a0, tK, ell);
                    a1 = div_by_qK_once(a1, tK, ell);
                    accounted += deg_s;
                    v0 = eval_k6_fk1(a0, ell, w[wi], e[ei]);
                    v1 = eval_k6_fk1(a1, ell, w[wi], e[ei]);
                }
                if (v1 == 0) continue; // a0 != 0, a1 == 0 => unit at all primes above q_K

                // Candidate root r_X = -a0 * a1^{-1} mod q_K
                u64 rX = mul_mod_u64((v0 == 0 ? 0 : ell - v0), inv_mod_u64(v1, ell), ell);

                // Check if s(rX) == 0 mod q_K
                bool is_root = false;
                if (side == 0) {
                    u64 lhs = mul_mod_u64(c1_mod, mul_mod_u64(rX, rX, ell), ell);
                    u64 rhs = mul_mod_u64(c0_mod, tau_w, ell);
                    is_root = (lhs == rhs);
                } else if (bp.poly_mode == PolyMode::Conj24) {
                    // r^4 + tau * r^2 + tau^2 == 0
                    u64 r2 = mul_mod_u64(rX, rX, ell);
                    u64 r4 = mul_mod_u64(r2, r2, ell);
                    u64 tr2 = mul_mod_u64(tau_w, r2, ell);
                    u64 t2 = mul_mod_u64(tau_w, tau_w, ell);
                    u64 acc = (r4 + tr2) % ell;
                    acc = (acc + t2) % ell;
                    is_root = (acc == 0);
                } else {
                    // Special48: 36 r^8 + 36 tau r^6 + 24 tau^2 r^4 + 6 tau^3 r^2 + tau^4 == 0
                    u64 r2 = mul_mod_u64(rX, rX, ell);
                    u64 t2 = mul_mod_u64(tau_w, tau_w, ell);
                    u64 t3 = mul_mod_u64(t2, tau_w, ell);
                    u64 t4 = mul_mod_u64(t2, t2, ell);
                    u64 acc = (mul_mod_u64(36 % ell, r2, ell) + mul_mod_u64(36 % ell, tau_w, ell)) % ell;
                    acc = (mul_mod_u64(acc, r2, ell) + mul_mod_u64(24 % ell, t2, ell)) % ell;
                    acc = (mul_mod_u64(acc, r2, ell) + mul_mod_u64(6 % ell, t3, ell)) % ell;
                    acc = (mul_mod_u64(acc, r2, ell) + t4) % ell;
                    is_root = (acc == 0);
                }
                if (!is_root) continue;

                // Exact valuation v_{q_K}(res_s(a0, a1)):
                int val_P = 1;
                if (accounted + 1 < mult_ell) {
                    int max_v = mult_ell - accounted;
                    int k_lim = 1;
                    u128 mod_k = ell;
                    const u128 max_mod = static_cast<u128>(1) << 123;
                    while (k_lim < max_v && mod_k <= max_mod / ell) {
                        mod_k *= ell;
                        ++k_lim;
                    }
                    Mont128 mk(mod_k);
                    auto mul_mk = [&](u128 x, u128 y) { return mk.mul_std(x, y); };
                    auto add_mk = [&](u128 x, u128 y) { return mk.add_raw(x % mod_k, y % mod_k); };
                    auto sub_mk = [&](u128 x, u128 y) { return mk.sub_raw(x % mod_k, y % mod_k); };
                    auto inv_mk = [&](u128 x) -> u128 {
                        u128 cur = inv_mod_u64(static_cast<u64>(x % ell), ell);
                        for (int step = 0; step < 4; ++step) {
                            u128 xc = mul_mk(x % mod_k, cur);
                            u128 two_m_xc = sub_mk(2, xc);
                            cur = mul_mk(cur, two_m_xc);
                        }
                        return cur;
                    };
                    u128 wl = w[wi];
                    for (int step = 0; step < 4; ++step) {
                        u128 f_w = sub_mk(sub_mk(mul_mk(wl, wl), wl), 1);
                        u128 df_w = sub_mk(add_mk(wl, wl), 1);
                        wl = sub_mk(wl, mul_mk(f_w, inv_mk(df_w)));
                    }
                    u128 el = e[ei];
                    for (int step = 0; step < 4; ++step) {
                        u128 e2 = mul_mk(el, el);
                        u128 e3 = mul_mk(e2, el);
                        u128 f_e = sub_mk(sub_mk(add_mk(e3, e2), add_mk(el, el)), 1);
                        u128 df_e = sub_mk(add_mk(add_mk(add_mk(e2, e2), e2), add_mk(el, el)), 2);
                        el = sub_mk(el, mul_mk(f_e, inv_mk(df_e)));
                    }
                    auto eval_mk = [&](const K6i128& x) -> u128 {
                        auto red_k = [&](i128 val) -> u128 {
                            i128 rem = val % static_cast<i128>(mod_k);
                            return static_cast<u128>(rem < 0 ? rem + static_cast<i128>(mod_k) : rem);
                        };
                        u128 u_v = add_mk(red_k(x[0]), mul_mk(el, add_mk(red_k(x[1]), mul_mk(el, red_k(x[2])))));
                        u128 v_v = add_mk(red_k(x[3]), mul_mk(el, add_mk(red_k(x[4]), mul_mk(el, red_k(x[5])))));
                        return add_mk(u_v, mul_mk(wl, v_v));
                    };
                    u128 a0_l = eval_mk(a0);
                    u128 a1_l = eval_mk(a1);
                    u128 tau_l = sub_mk(wl, 3);
                    u128 res_l = 0;
                    if (side == 0) {
                        i128 c0r = static_cast<i128>(bp.g_c0) % static_cast<i128>(mod_k);
                        u128 c0_l = static_cast<u128>(c0r < 0 ? c0r + static_cast<i128>(mod_k) : c0r);
                        i128 c1r = static_cast<i128>(bp.g_c1) % static_cast<i128>(mod_k);
                        u128 c1_l = static_cast<u128>(c1r < 0 ? c1r + static_cast<i128>(mod_k) : c1r);
                        res_l = sub_mk(mul_mk(c1_l, mul_mk(a0_l, a0_l)),
                                       mul_mk(mul_mk(c0_l, tau_l), mul_mk(a1_l, a1_l)));
                    } else if (bp.poly_mode == PolyMode::Conj24) {
                        u128 x = mul_mk(a0_l, a0_l);
                        u128 y = mul_mk(tau_l, mul_mk(a1_l, a1_l));
                        res_l = add_mk(add_mk(mul_mk(x, x), mul_mk(x, y)), mul_mk(y, y));
                    } else {
                        u128 x = mul_mk(a0_l, a0_l);
                        u128 y = mul_mk(tau_l, mul_mk(a1_l, a1_l));
                        u128 y2 = mul_mk(y, y);
                        u128 y3 = mul_mk(y2, y);
                        u128 y4 = mul_mk(y2, y2);
                        u128 acc = add_mk(mul_mk(36, x), mul_mk(36, y));
                        acc = add_mk(mul_mk(acc, x), mul_mk(24, y2));
                        acc = add_mk(mul_mk(acc, x), mul_mk(6, y3));
                        res_l = add_mk(mul_mk(acc, x), y4);
                    }
                    val_P = 0;
                    while (val_P < k_lim && res_l % ell == 0) {
                        res_l /= ell;
                        ++val_P;
                    }
                    if (val_P == 0) val_P = 1;
                }
                accounted += val_P;

                // Fold into canonical C_12 orbit representative
                IdealKey P{ell, w[wi], e[ei], rX, 0, side, 1};
                IdealKey rep;
                int exp_j = 0;
                if (fold_ideal_c12(P, bp.eta_case_a, bp.s_p1, rep, exp_j)) {
                    CycVal term = CycVal::zeta_pow(exp_j);
                    for (int i = 0; i < 4; ++i) term.c[i] *= (sign * val_P);
                    out_terms.push_back({rep, term});
                }
            }
        }
        return (accounted == mult_ell);
    } else {
        // side == 1 (L_f), f_K == 2 (!s5 && s7)
        if (static_cast<u128>(ell) * ell > max_ideal_norm) return false;
        if (mult_ell % 2 != 0) return false; // every ideal has norm ell^2
        u64 e[3];
        if (!roots_eta_mod_p(ell, e)) return false;

        int accounted_deg = 0;
        const int deg_s = 8;
        Fp2 tau0_fp2{ell - 3, 1};
        for (int ei = 0; ei < 3; ++ei) {
            K6i128 a0 = A0_orig, a1 = A1_orig;
            Fp2 v0 = eval_k6_fk2(a0, ell, e[ei]);
            Fp2 v1 = eval_k6_fk2(a1, ell, e[ei]);
            K6i128 tK{};
            bool have_tK = false;
            while (v0.is_zero() && v1.is_zero()) {
                if (!have_tK) { tK = build_tK_fk2(ell, e[ei]); have_tK = true; }
                a0 = div_by_qK_once(a0, tK, ell);
                a1 = div_by_qK_once(a1, tK, ell);
                accounted_deg += 2 * deg_s;
                v0 = eval_k6_fk2(a0, ell, e[ei]);
                v1 = eval_k6_fk2(a1, ell, e[ei]);
            }
            if (v1.is_zero()) continue;

            Fp2 rX = fp2_mul(fp2_neg(v0, ell), fp2_inv(v1, ell), ell);
            // Check f(rX) == 0 in F_{ell^2}
            Fp2 r2 = fp2_mul(rX, rX, ell);
            Fp2 t2 = fp2_mul(tau0_fp2, tau0_fp2, ell);
            Fp2 t3 = fp2_mul(t2, tau0_fp2, ell);
            Fp2 t4 = fp2_mul(t2, t2, ell);
            Fp2 acc = fp2_add(fp2_mul(Fp2{36 % ell, 0}, r2, ell), fp2_mul(Fp2{36 % ell, 0}, tau0_fp2, ell), ell);
            acc = fp2_add(fp2_mul(acc, r2, ell), fp2_mul(Fp2{24 % ell, 0}, t2, ell), ell);
            acc = fp2_add(fp2_mul(acc, r2, ell), fp2_mul(Fp2{6 % ell, 0}, t3, ell), ell);
            acc = fp2_add(fp2_mul(acc, r2, ell), t4, ell);
            if (!acc.is_zero()) continue;

            // Compute exact valuation v_{q_K}(res_f(a0, a1))
            int val_P = 1;
            if (accounted_deg + 2 < mult_ell) {
                if (!have_tK) { tK = build_tK_fk2(ell, e[ei]); have_tK = true; }
                // Direct exact K_6 resultant mod ell^k: compute res_f(a0, a1) in Int320 and divide by q_K!
                // Since f_K=2 primes have ell <= 11585, we can lift e[ei] mod ell^k (k <= 4) and eval in (Z/ell^k Z)[phi]!
                int max_v = (mult_ell - accounted_deg) / 2;
                int k_lim = std::min(max_v, 4);
                u64 mod_k = 1;
                for (int t = 0; t < k_lim; ++t) mod_k *= ell;
                // Newton lift e mod ell^k
                u64 el = e[ei];
                auto inv_mk64 = [&](u64 x) -> u64 {
                    u64 cur = inv_mod_u64(x % ell, ell);
                    for (int s = 0; s < 4; ++s) {
                        u64 xc = mul_mod_u64(x % mod_k, cur, mod_k);
                        u64 two_m_xc = (2 + mod_k - xc) % mod_k;
                        cur = mul_mod_u64(cur, two_m_xc, mod_k);
                    }
                    return cur;
                };
                for (int s = 0; s < 4; ++s) {
                    u64 e2 = mul_mod_u64(el, el, mod_k);
                    u64 e3 = mul_mod_u64(e2, el, mod_k);
                    u64 fe = (e3 + e2 + 2 * mod_k - (2 * el) % mod_k - 1) % mod_k;
                    u64 dfe = (3 * e2 + 2 * el + mod_k - 2) % mod_k;
                    el = (el + mod_k - mul_mod_u64(fe, inv_mk64(dfe), mod_k)) % mod_k;
                }
                auto eval_mk2 = [&](const K6i128& x) -> Fp2 {
                    auto rk = [&](i128 v) -> u64 {
                        i128 rem = v % static_cast<i128>(mod_k);
                        return static_cast<u64>(rem < 0 ? rem + static_cast<i128>(mod_k) : rem);
                    };
                    u64 u_v = (rk(x[0]) + mul_mod_u64(el, (rk(x[1]) + mul_mod_u64(el, rk(x[2]), mod_k)) % mod_k, mod_k)) % mod_k;
                    u64 v_v = (rk(x[3]) + mul_mod_u64(el, (rk(x[4]) + mul_mod_u64(el, rk(x[5]), mod_k)) % mod_k, mod_k)) % mod_k;
                    return {u_v, v_v};
                };
                Fp2 a0_l = eval_mk2(a0), a1_l = eval_mk2(a1);
                Fp2 tau_l{mod_k - 3, 1};
                Fp2 x = fp2_mul(a0_l, a0_l, mod_k);
                Fp2 y = fp2_mul(tau_l, fp2_mul(a1_l, a1_l, mod_k), mod_k);
                Fp2 y2 = fp2_mul(y, y, mod_k);
                Fp2 y3 = fp2_mul(y2, y, mod_k);
                Fp2 y4 = fp2_mul(y2, y2, mod_k);
                Fp2 ac = fp2_add(fp2_mul(Fp2{36 % mod_k, 0}, x, mod_k), fp2_mul(Fp2{36 % mod_k, 0}, y, mod_k), mod_k);
                ac = fp2_add(fp2_mul(ac, x, mod_k), fp2_mul(Fp2{24 % mod_k, 0}, y2, mod_k), mod_k);
                ac = fp2_add(fp2_mul(ac, x, mod_k), fp2_mul(Fp2{6 % mod_k, 0}, y3, mod_k), mod_k);
                Fp2 res_l = fp2_add(fp2_mul(ac, x, mod_k), y4, mod_k);
                val_P = 0;
                while (val_P < k_lim && res_l.a % ell == 0 && res_l.b % ell == 0) {
                    res_l.a /= ell;
                    res_l.b /= ell;
                    ++val_P;
                }
                if (val_P == 0) val_P = 1;
            }
            accounted_deg += 2 * val_P;

            IdealKey P{ell, 0, e[ei], rX.a, rX.b, side, 2};
            IdealKey rep;
            int exp_j = 0;
            if (fold_ideal_c12(P, bp.eta_case_a, bp.s_p1, rep, exp_j)) {
                CycVal term = CycVal::zeta_pow(exp_j);
                for (int i = 0; i < 4; ++i) term.c[i] *= (sign * val_P);
                out_terms.push_back({rep, term});
            }
        }
        return (accounted_deg == mult_ell);
    }
}

} // namespace bn80
