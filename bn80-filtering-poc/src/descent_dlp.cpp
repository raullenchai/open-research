#include "descent_dlp.hpp"
#include "lll_12d.hpp"
#include "sieve_mitm.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <iostream>
#include <mutex>
#include <random>
#include <stdexcept>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace bn80 {

// ============================================================================
// Arbitrary-Precision BigUInt Helpers & Signed BigInt (for Phase-B 540b Norm)
// ============================================================================
static int big_cmp(const BigUInt& a, const BigUInt& b) {
    if (a.limbs.size() != b.limbs.size()) return (a.limbs.size() > b.limbs.size()) ? 1 : -1;
    for (int i = static_cast<int>(a.limbs.size()) - 1; i >= 0; --i) {
        if (a.limbs[i] != b.limbs[i]) return (a.limbs[i] > b.limbs[i]) ? 1 : -1;
    }
    return 0;
}

static void big_shl1(BigUInt& a) {
    u64 carry = 0;
    for (u64& w : a.limbs) {
        u64 nc = w >> 63;
        w = (w << 1) | carry;
        carry = nc;
    }
    if (carry) a.limbs.push_back(carry);
}

static void big_shr1(BigUInt& a) {
    u64 carry = 0;
    for (int i = static_cast<int>(a.limbs.size()) - 1; i >= 0; --i) {
        u64 nc = a.limbs[i] & 1ULL;
        a.limbs[i] = (a.limbs[i] >> 1) | (carry << 63);
        carry = nc;
    }
    a.trim();
}

static std::pair<BigUInt, BigUInt> big_divmod(const BigUInt& num, const BigUInt& den) {
    if (den.is_zero()) throw std::runtime_error("BigUInt division by zero");
    if (big_cmp(num, den) < 0) return {BigUInt(), num};
    int nb = num.bit_length();
    BigUInt q, r;
    q.limbs.assign((nb + 63) / 64, 0);
    for (int bit = nb - 1; bit >= 0; --bit) {
        big_shl1(r);
        if (num.get_bit(bit)) {
            if (r.limbs.empty()) r.limbs.push_back(1);
            else r.limbs[0] |= 1ULL;
        }
        if (big_cmp(r, den) >= 0) {
            r = BigUInt::sub(r, den);
            q.limbs[bit >> 6] |= (1ULL << (bit & 63));
        }
    }
    q.trim();
    r.trim();
    return {q, r};
}

static BigUInt big_mod(const BigUInt& a, const BigUInt& m) {
    return big_divmod(a, m).second;
}

static BigUInt big_mul_mod(const BigUInt& a, const BigUInt& b, const BigUInt& m) {
    return big_mod(BigUInt::mul(a, b), m);
}

static BigUInt big_pow_mod(BigUInt base, const BigUInt& exp, const BigUInt& m) {
    BigUInt res(1);
    base = big_mod(base, m);
    for (int bit = exp.bit_length() - 1; bit >= 0; --bit) {
        res = big_mul_mod(res, res, m);
        if (exp.get_bit(bit)) res = big_mul_mod(res, base, m);
    }
    return res;
}

static bool big_fits_u128(const BigUInt& a) {
    return a.limbs.size() <= 2;
}

static u128 big_to_u128(const BigUInt& a) {
    u128 v = 0;
    if (!a.limbs.empty()) v = a.limbs[0];
    if (a.limbs.size() >= 2) v |= (static_cast<u128>(a.limbs[1]) << 64);
    return v;
}

static BigUInt big_gcd(BigUInt a, BigUInt b) {
    while (!b.is_zero()) {
        if (big_fits_u128(a) && big_fits_u128(b)) {
            return BigUInt(gcd_u128(big_to_u128(a), big_to_u128(b)));
        }
        BigUInt r = big_mod(a, b);
        a = std::move(b);
        b = std::move(r);
    }
    return a;
}

static u64 big_div_rem_u64(BigUInt& a, u64 d) {
    u128 rem = 0;
    for (int i = static_cast<int>(a.limbs.size()) - 1; i >= 0; --i) {
        u128 cur = (rem << 64) | a.limbs[i];
        a.limbs[i] = static_cast<u64>(cur / d);
        rem = cur % d;
    }
    a.trim();
    return static_cast<u64>(rem);
}

static u64 big_mod_u64(const BigUInt& a, u64 d) {
    u128 rem = 0;
    for (int i = static_cast<int>(a.limbs.size()) - 1; i >= 0; --i) {
        rem = ((rem << 64) | a.limbs[i]) % d;
    }
    return static_cast<u64>(rem);
}

static bool big_try_div_u64(BigUInt& a, u64 d) {
    if (a.is_zero() || big_mod_u64(a, d) != 0) return false;
    big_div_rem_u64(a, d);
    return true;
}

static bool big_is_prime(const BigUInt& n) {
    if (big_fits_u128(n)) return is_prime_u128(big_to_u128(n));
    if ((n.limbs[0] & 1ULL) == 0) return false;
    static constexpr u64 sp[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31};
    for (u64 p : sp) if (big_mod_u64(n, p) == 0) return false;

    BigUInt nm1 = BigUInt::sub(n, BigUInt(1));
    BigUInt d = nm1;
    int s = 0;
    while (!d.is_zero() && (d.limbs[0] & 1ULL) == 0) { big_shr1(d); ++s; }

    BigUInt one(1);
    static constexpr u64 bases[] = {2, 3, 5, 7, 11, 13, 17};
    for (u64 a : bases) {
        BigUInt x = big_pow_mod(BigUInt(a), d, n);
        if (big_cmp(x, one) == 0 || big_cmp(x, nm1) == 0) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = big_mul_mod(x, x, n);
            if (big_cmp(x, nm1) == 0) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

// Fast Brent-Pollard rho on BigUInt (used when bootstrap cofactor > 128 bits)
static BigUInt big_pollard_rho(const BigUInt& n, int max_iters = 600) {
    if (big_fits_u128(n)) return BigUInt(pollard_rho_u128(big_to_u128(n), 8000));
    BigUInt one(1);
    for (u64 c_val = 1; c_val <= 3; ++c_val) {
        BigUInt c(c_val), y(2), x(2), ys(2), q(1), g(1);
        int r = 1, iters = 0;
        auto f = [&](const BigUInt& v) {
            return big_mod(BigUInt::add(BigUInt::mul(v, v), c), n);
        };
        while (big_cmp(g, one) == 0 && iters < max_iters) {
            x = y;
            for (int i = 0; i < r; ++i) y = f(y);
            int k = 0;
            while (k < r && big_cmp(g, one) == 0 && iters < max_iters) {
                ys = y;
                int lim = std::min(24, r - k);
                for (int i = 0; i < lim; ++i) {
                    y = f(y);
                    BigUInt diff = (big_cmp(x, y) >= 0) ? BigUInt::sub(x, y) : BigUInt::sub(y, x);
                    q = big_mul_mod(q, diff, n);
                    ++iters;
                }
                g = big_gcd(q, n);
                k += lim;
            }
            r <<= 1;
        }
        if (big_cmp(g, n) == 0) {
            do {
                ys = f(ys);
                BigUInt diff = (big_cmp(x, ys) >= 0) ? BigUInt::sub(x, ys) : BigUInt::sub(ys, x);
                g = big_gcd(diff, n);
            } while (big_cmp(g, one) == 0);
        }
        if (big_cmp(g, one) > 0 && big_cmp(g, n) < 0) return g;
    }
    return BigUInt();
}

// Pollard p-1 Stage 1 on BigUInt (catches smooth-order factors fast!)
static BigUInt big_pollard_pm1(const BigUInt& n, const std::vector<u32>& primes_pm1) {
    BigUInt a(2);
    BigUInt one(1);
    int cnt = 0;
    for (u32 p : primes_pm1) {
        u64 q = p;
        while (q <= 4096 / p) q *= p;
        a = big_pow_mod(a, BigUInt(q), n);
        if (++cnt % 32 == 0) {
            BigUInt g = big_gcd(BigUInt::sub(a, one), n);
            if (big_cmp(g, one) > 0 && big_cmp(g, n) < 0) return g;
            if (big_cmp(g, n) == 0) return BigUInt();
        }
    }
    BigUInt g = big_gcd(BigUInt::sub(a, one), n);
    if (big_cmp(g, one) > 0 && big_cmp(g, n) < 0) return g;
    return BigUInt();
}

// Factor BigUInt into prime factors <= B_boot (with instant downgrade to u128!)
static bool factor_big_smooth(
    BigUInt n,
    u64 B_boot,
    const std::vector<u32>& pm1_primes,
    std::vector<u64>& out_facs,
    int rho_iters = 600
) {
    if (n.is_zero()) return false;
    std::vector<BigUInt> stk;
    stk.push_back(std::move(n));
    while (!stk.empty()) {
        BigUInt cur = std::move(stk.back());
        stk.pop_back();
        if (cur.bit_length() <= 1) continue;
        if (big_fits_u128(cur)) {
            if (!factor_smooth_u128(big_to_u128(cur), B_boot, out_facs, 30000)) return false;
            continue;
        }
        if (big_is_prime(cur)) return false; // > 128 bits and prime => exceeds B_boot <= 2^62!
        BigUInt d = big_pollard_rho(cur, rho_iters);
        if (d.is_zero() && !pm1_primes.empty() && cur.bit_length() <= 165) {
            d = big_pollard_pm1(cur, pm1_primes);
        }
        if (d.is_zero()) return false;
        BigUInt q = big_divmod(cur, d).first;
        stk.push_back(std::move(d));
        stk.push_back(std::move(q));
    }
    return true;
}

// Signed arbitrary-precision BigInt for exact 2-step tower norm |N_g(a0, a1)| (> 320b)
struct BigInt {
    BigUInt mag;
    bool neg = false;

    BigInt() = default;
    explicit BigInt(i128 v) {
        if (v < 0) { neg = true; mag = BigUInt(static_cast<u128>(-(v + 1)) + 1); }
        else       { neg = false; mag = BigUInt(static_cast<u128>(v)); }
    }
    void norm() { if (mag.is_zero()) neg = false; }
    BigInt operator-() const { BigInt r = *this; if (!r.mag.is_zero()) r.neg = !r.neg; return r; }
    BigInt operator+(const BigInt& o) const {
        BigInt r;
        if (neg == o.neg) { r.mag = BigUInt::add(mag, o.mag); r.neg = neg; }
        else {
            int c = big_cmp(mag, o.mag);
            if (c >= 0) { r.mag = BigUInt::sub(mag, o.mag); r.neg = neg; }
            else        { r.mag = BigUInt::sub(o.mag, mag); r.neg = o.neg; }
        }
        r.norm();
        return r;
    }
    BigInt operator-(const BigInt& o) const { return *this + (-o); }
    BigInt operator*(const BigInt& o) const {
        BigInt r;
        r.mag = BigUInt::mul(mag, o.mag);
        r.neg = (neg != o.neg);
        r.norm();
        return r;
    }
};

static std::array<BigInt, 3> k3_mul_big(const std::array<BigInt, 3>& a, const std::array<BigInt, 3>& b) {
    BigInt c0 = a[0] * b[0];
    BigInt c1 = a[0] * b[1] + a[1] * b[0];
    BigInt c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0];
    BigInt c3 = a[1] * b[2] + a[2] * b[1];
    BigInt c4 = a[2] * b[2];
    BigInt two(2), three(3);
    return {c0 + c3 - c4, c1 + two * c3 - c4, c2 - c3 + three * c4};
}

static BigUInt norm_g_big(const K6i64& a0, const K6i64& a1, i64 g_c1, i64 g_c0) {
    auto to_bi = [](const K6i64& x) -> std::array<BigInt, 6> {
        return {BigInt(x[0]), BigInt(x[1]), BigInt(x[2]), BigInt(x[3]), BigInt(x[4]), BigInt(x[5])};
    };
    auto k6m = [](const std::array<BigInt, 6>& a, const std::array<BigInt, 6>& b) -> std::array<BigInt, 6> {
        std::array<BigInt, 3> ua = {a[0], a[1], a[2]}, va = {a[3], a[4], a[5]};
        std::array<BigInt, 3> ub = {b[0], b[1], b[2]}, vb = {b[3], b[4], b[5]};
        auto uu = k3_mul_big(ua, ub);
        auto vv = k3_mul_big(va, vb);
        auto uv = k3_mul_big(ua, vb);
        auto vu = k3_mul_big(va, ub);
        return {uu[0]+vv[0], uu[1]+vv[1], uu[2]+vv[2], uv[0]+vu[0]+vv[0], uv[1]+vu[1]+vv[1], uv[2]+vu[2]+vv[2]};
    };
    auto A0 = to_bi(a0), A1 = to_bi(a1);
    auto a0_2 = k6m(A0, A0);
    auto a1_2 = k6m(A1, A1);
    BigInt bc1(static_cast<i128>(g_c1));
    std::array<BigInt, 6> c0tau = {BigInt(-3 * static_cast<i128>(g_c0)), BigInt(0), BigInt(0),
                                   BigInt(static_cast<i128>(g_c0)), BigInt(0), BigInt(0)};
    auto prod = k6m(c0tau, a1_2);
    std::array<BigInt, 6> z;
    for (int i = 0; i < 6; ++i) z[i] = (bc1 * a0_2[i]) - prod[i];

    std::array<BigInt, 3> u = {z[0], z[1], z[2]}, v = {z[3], z[4], z[5]};
    auto u2 = k3_mul_big(u, u), uv = k3_mul_big(u, v), v2 = k3_mul_big(v, v);
    BigInt y0 = u2[0] + uv[0] - v2[0];
    BigInt y1 = u2[1] + uv[1] - v2[1];
    BigInt y2 = u2[2] + uv[2] - v2[2];

    BigInt y0_p_2y2 = y0 + y2 + y2;
    BigInt y0_m_y1_p_3y2 = y0 - y1 + y2 + y2 + y2;
    BigInt two_y1_m_y2 = y1 + y1 - y2;
    BigInt y1_m_y2 = y1 - y2;
    BigInt det = y0 * (y0_p_2y2 * y0_m_y1_p_3y2 - two_y1_m_y2 * y1_m_y2)
               - y2 * (y1 * y0_m_y1_p_3y2 - two_y1_m_y2 * y2)
               + y1_m_y2 * (y1 * y1_m_y2 - y0_p_2y2 * y2);
    return det.mag;
}

// ============================================================================
// Fast 192-bit Montgomery Brent Pollard-Rho + uint16 MITM Scorer for Phase-B
// ============================================================================
struct BootMont192 {
    u64 n[3]{};
    u64 inv = 0;

    static inline bool ge192(const u64 a[3], const u64 b[3]) {
        if (a[2] != b[2]) return a[2] > b[2];
        if (a[1] != b[1]) return a[1] > b[1];
        return a[0] >= b[0];
    }
    static inline void sub192(const u64 a[3], const u64 b[3], u64 out[3]) {
        u128 d = static_cast<u128>(a[0]) - b[0];
        out[0] = static_cast<u64>(d);
        u64 br = (d >> 127) ? 1ULL : 0ULL;
        d = static_cast<u128>(a[1]) - b[1] - br;
        out[1] = static_cast<u64>(d);
        br = (d >> 127) ? 1ULL : 0ULL;
        out[2] = a[2] - b[2] - br;
    }
    void init(const Int320& mod) {
        n[0] = mod.w[0]; n[1] = mod.w[1]; n[2] = mod.w[2];
        u64 x = 1;
        for (int i = 0; i < 6; ++i) x *= (2ULL - n[0] * x);
        inv = ~x + 1ULL;
    }
    inline void mul_mont(const u64 a[3], const u64 b[3], u64 out[3]) const {
        u64 t[4] = {0, 0, 0, 0};
        for (int i = 0; i < 3; ++i) {
            u128 c = 0;
            for (int j = 0; j < 3; ++j) {
                u128 p = static_cast<u128>(a[i]) * b[j] + t[j] + c;
                t[j] = static_cast<u64>(p);
                c = p >> 64;
            }
            u128 s = static_cast<u128>(t[3]) + c;
            t[3] = static_cast<u64>(s);
            u64 hi = static_cast<u64>(s >> 64);
            u64 m = t[0] * inv;
            u128 p0 = static_cast<u128>(m) * n[0] + t[0];
            c = p0 >> 64;
            for (int j = 1; j < 3; ++j) {
                u128 p = static_cast<u128>(m) * n[j] + t[j] + c;
                t[j - 1] = static_cast<u64>(p);
                c = p >> 64;
            }
            u128 s2 = static_cast<u128>(t[3]) + c;
            t[2] = static_cast<u64>(s2);
            t[3] = hi + static_cast<u64>(s2 >> 64);
        }
        if (t[3] || ge192(t, n)) sub192(t, n, out);
        else { out[0] = t[0]; out[1] = t[1]; out[2] = t[2]; }
    }
    inline void add_mod(const u64 a[3], const u64 b[3], u64 out[3]) const {
        u128 s = static_cast<u128>(a[0]) + b[0]; out[0] = static_cast<u64>(s);
        s = static_cast<u128>(a[1]) + b[1] + static_cast<u64>(s >> 64); out[1] = static_cast<u64>(s);
        s = static_cast<u128>(a[2]) + b[2] + static_cast<u64>(s >> 64); out[2] = static_cast<u64>(s);
        if ((s >> 64) || ge192(out, n)) sub192(out, n, out);
    }
};

static Int320 gcd_int320_low4(Int320 a, Int320 b) {
    auto is_z = [](const Int320& x) { return (x.w[0] | x.w[1] | x.w[2] | x.w[3]) == 0; };
    if (is_z(a)) return b;
    if (is_z(b)) return a;
    auto ctz = [](const Int320& x) -> int {
        for (int i = 0; i < 4; ++i) if (x.w[i]) return i * 64 + __builtin_ctzll(x.w[i]);
        return 256;
    };
    auto shr = [](Int320& x, int k) {
        int ws = k / 64, bs = k % 64;
        for (int i = 0; i < 4; ++i) {
            u64 lo = (i + ws < 4) ? x.w[i + ws] : 0;
            u64 hi = (bs && i + ws + 1 < 4) ? x.w[i + ws + 1] : 0;
            x.w[i] = bs ? ((lo >> bs) | (hi << (64 - bs))) : lo;
        }
    };
    int sa = ctz(a), sb = ctz(b);
    int sh = std::min(sa, sb);
    shr(a, sa); shr(b, sb);
    while (true) {
        int cmp = 0;
        for (int i = 3; i >= 0; --i) {
            if (a.w[i] != b.w[i]) { cmp = (a.w[i] > b.w[i]) ? 1 : -1; break; }
        }
        if (cmp == 0) break;
        if (cmp < 0) std::swap(a, b);
        u64 br = 0;
        for (int i = 0; i < 4; ++i) {
            u128 d = static_cast<u128>(a.w[i]) - b.w[i] - br;
            a.w[i] = static_cast<u64>(d);
            br = (d >> 127) ? 1ULL : 0ULL;
        }
        shr(a, ctz(a));
    }
    if (sh > 0) {
        int ws = sh / 64, bs = sh % 64;
        for (int i = 3; i >= 0; --i) {
            u64 hi = (i - ws >= 0) ? a.w[i - ws] : 0;
            u64 lo = (bs && i - ws - 1 >= 0) ? a.w[i - ws - 1] : 0;
            a.w[i] = bs ? ((hi << bs) | (lo >> (64 - bs))) : hi;
        }
    }
    return a;
}

static u64 rho_192_small_factor(const Int320& N, int max_iters = 40000) {
    if ((N.w[3] | N.w[4] | N.w[5] | N.w[6] | N.w[7]) != 0 || (N.w[0] & 1ULL) == 0) return 0;
    BootMont192 M;
    M.init(N);
    for (u64 c_val = 1; c_val <= 3; ++c_val) {
        u64 x[3] = {2, 0, 0}, y[3] = {2, 0, 0}, q[3] = {1, 0, 0};
        u64 c[3] = {c_val, 0, 0};
        int r = 1, m = 64, iters = 0;
        while (iters < max_iters) {
            for (int i = 0; i < 3; ++i) x[i] = y[i];
            for (int i = 0; i < r && iters < max_iters; ++i, ++iters) {
                M.mul_mont(y, y, y); M.add_mod(y, c, y);
            }
            int k = 0;
            while (k < r && iters < max_iters) {
                u64 ys[3] = {y[0], y[1], y[2]};
                int lim = std::min(m, r - k);
                for (int i = 0; i < lim; ++i, ++iters) {
                    M.mul_mont(y, y, y); M.add_mod(y, c, y);
                    u64 diff[3];
                    if (BootMont192::ge192(x, y)) BootMont192::sub192(x, y, diff);
                    else BootMont192::sub192(y, x, diff);
                    if ((diff[0] | diff[1] | diff[2]) != 0) M.mul_mont(q, diff, q);
                }
                Int320 qi; qi.w[0] = q[0]; qi.w[1] = q[1]; qi.w[2] = q[2];
                Int320 g = gcd_int320_low4(qi, N);
                if (g.w[0] != 1 || g.w[1] != 0 || g.w[2] != 0) {
                    if (g.w[0] == N.w[0] && g.w[1] == N.w[1] && g.w[2] == N.w[2]) {
                        for (int i = 0; i < lim; ++i) {
                            M.mul_mont(ys, ys, ys); M.add_mod(ys, c, ys);
                            u64 diff[3];
                            if (BootMont192::ge192(x, ys)) BootMont192::sub192(x, ys, diff);
                            else BootMont192::sub192(ys, x, diff);
                            Int320 di; di.w[0] = diff[0]; di.w[1] = diff[1]; di.w[2] = diff[2];
                            g = gcd_int320_low4(di, N);
                            if (g.w[0] != 1 || g.w[1] != 0 || g.w[2] != 0) break;
                        }
                    }
                    if ((g.w[0] != 1 || g.w[1] != 0 || g.w[2] != 0) &&
                        !(g.w[0] == N.w[0] && g.w[1] == N.w[1] && g.w[2] == N.w[2])) {
                        if (g.w[1] == 0 && g.w[2] == 0) return g.w[0];
                        return 0;
                    }
                    break;
                }
                k += m;
            }
            r <<= 1;
        }
    }
    return 0;
}

static std::vector<uint16_t> mitm_score_box_u16(
    const std::array<Vec12i64, 12>& basis,
    const Ball6D& ball_in, const Ball6D& ball_out,
    const std::vector<GSideIdeal>& ideals, u32 max_ell
) {
    const size_t n_in = ball_in.pts.size(), n_out = ball_out.pts.size();
    std::vector<uint16_t> scores(n_out * n_in, 0);
    std::vector<u32> head(static_cast<size_t>(max_ell) + 8, 0xFFFFFFFFU);
    std::vector<u32> nxt(n_out, 0xFFFFFFFFU), saved_tgt(n_out, 0), au(n_in, 0), bo(n_out, 0);
    for (const auto& id : ideals) {
        const u64 ell = id.ell, w = id.w, e = id.e, rX = id.rX;
        u64 v[6] = {1, e, (e * e) % ell, w, (w * e) % ell, (w * ((e * e) % ell)) % ell};
        u64 vr[6];
        for (int i = 0; i < 6; ++i) vr[i] = (v[i] * rX) % ell;
        auto eval_vec = [&](const Vec12i64& b) -> u32 {
            i128 acc = 0;
            for (int i = 0; i < 6; ++i) {
                acc += static_cast<i128>(b[i]) * static_cast<i128>(v[i])
                     + static_cast<i128>(b[6 + i]) * static_cast<i128>(vr[i]);
            }
            i128 rem = acc % static_cast<i128>(ell);
            if (rem < 0) rem += static_cast<i128>(ell);
            return static_cast<u32>(rem);
        };
        u32 step_in[6], step_out[6];
        for (int d = 0; d < 6; ++d) {
            step_in[d] = eval_vec(basis[d]);
            step_out[d] = eval_vec(basis[6 + d]);
        }
        ball_out.eval_mod(step_out, id.ell, bo.data());
        ball_in.eval_mod(step_in, id.ell, au.data());
        for (size_t vi = 1; vi < n_out; ++vi) {
            u32 tgt = (bo[vi] == 0) ? 0 : (id.ell - bo[vi]);
            saved_tgt[vi] = tgt;
            nxt[vi] = head[tgt];
            head[tgt] = static_cast<u32>(vi);
        }
        for (size_t ui = 0; ui < n_in; ++ui) {
            u32 h = head[au[ui]];
            while (h != 0xFFFFFFFFU) {
                scores[static_cast<size_t>(h) * n_in + ui] += static_cast<uint16_t>(id.logp);
                h = nxt[h];
            }
        }
        for (size_t vi = 1; vi < n_out; ++vi) head[saved_tgt[vi]] = 0xFFFFFFFFU;
    }
    return scores;
}

// ============================================================================
// Phase-B Descent Engine (12D Projective Bootstrap + Recursive Special-q Tree)
// ============================================================================
struct PhaseBDescender {
    const BNParams& bp;
    const FactorBase& fb;
    const SchirokauerEngine& sm_eng;
    const PairingEngine& pe;
    const FilterOutput& fo;
    const LinalgResult& lr;

    std::unordered_map<IdealKey, u128, IdealKeyHash> vlog_map;
    std::unordered_set<IdealKey, IdealKeyHash> initial_2core_set;
    std::unordered_set<IdealKey, IdealKeyHash> failed_ideals;
    std::vector<GSideIdeal> desc_g_ideals;
    u32 desc_max_ell = 256;
    std::vector<u32> pm1_primes;
    std::vector<u32> small_trial_primes; // all primes <= 8192 for fast bootstrap stripping
    int max_depth_seen = 0;
    int nodes_descended = 0;
    u64 max_2core_norm = 0;

    PhaseBDescender(
        const BNParams& bp_, const FactorBase& fb_, const SchirokauerEngine& sm_,
        const PairingEngine& pe_, const FilterOutput& fo_, const LinalgResult& lr_
    ) : bp(bp_), fb(fb_), sm_eng(sm_), pe(pe_), fo(fo_), lr(lr_) {
        vlog_map.reserve(fo.cols_2core_ideals.size() * 2 + 128);
        initial_2core_set.reserve(fo.cols_2core_ideals.size() * 2 + 128);
        for (size_t c = 0; c < fo.cols_2core_ideals.size(); ++c) {
            const auto& id = fo.cols_2core_ideals[c];
            vlog_map[id] = lr.vlogs_2core[c];
            initial_2core_set.insert(id);
            u64 nrm = (id.fk == 1) ? id.ell : (id.ell * id.ell);
            if (nrm > max_2core_norm) max_2core_norm = nrm;
        }
        desc_g_ideals.reserve(std::min<size_t>(fb.g_unfolded.size(), 12000));
        for (const auto& id : fb.g_unfolded) {
            if (id.ell <= 131072) desc_g_ideals.push_back(id);
            else break;
        }
        desc_max_ell = desc_g_ideals.empty() ? 256 : desc_g_ideals.back().ell;
        pm1_primes = sieve_primes_u32(1500);
        small_trial_primes = sieve_primes_u32(8192);
    }

    // Build 12D F_{p^6}^*-projective lattice L_proj(z) = {(a0, a1) : a0 == r_tgt * a1 (mod p)}
    std::array<Vec12i64, 12> build_proj_bootstrap_lattice(const Fp12Elem& z_t) const {
        const Mont128& mp = bp.mont_p;
        K6u128 r_tgt_m = k6_mul_mont(z_t.c0, pe.k6_inv_fp6(z_t.c1), mp);

        auto center_p = [&](u128 v_std) -> i128 {
            if (v_std > bp.p / 2) return static_cast<i128>(v_std) - static_cast<i128>(bp.p);
            return static_cast<i128>(v_std);
        };

        Basis12 B{};
        for (int j = 0; j < 6; ++j) {
            B[j][j] = static_cast<i128>(bp.p);
        }
        for (int j = 0; j < 6; ++j) {
            K6u128 ej{};
            ej[j] = mp.r_mod;
            K6u128 col_m = k6_mul_mont(r_tgt_m, ej, mp);
            for (int i = 0; i < 6; ++i) {
                B[6 + j][i] = center_p(mp.from_mont(col_m[i]));
            }
            B[6 + j][6 + j] = 1;
        }

        // Balance |g_c1 * a0^2| ~ |g_c0 * tau0 * a1^2| => w1/w0 = (|g_c0| / |g_c1|)^{1/2}
        double ratio = static_cast<double>(std::abs(bp.g_c0)) / static_cast<double>(std::abs(bp.g_c1));
        double u_q = std::pow(ratio, 0.25);
        Embedding12D emb(1.0 / u_q, u_q);
        lll_reduce_12d(B, emb, 0.99, 12000);

        std::array<Vec12i64, 12> out{};
        for (int i = 0; i < 12; ++i) {
            for (int j = 0; j < 12; ++j) out[i][j] = static_cast<i64>(B[i][j]);
        }
        return out;
    }

    // Recursively descend any active f_K=1 ideal Q not in vlog_map down to vlog_map!
    bool descend_ideal(const IdealKey& Q, int depth, bool quiet = true) {
        if (vlog_map.find(Q) != vlog_map.end()) return true;
        if (failed_ideals.count(Q)) return false;
        if (depth > 10 || Q.fk != 1) return false;
        if (depth > max_depth_seen) max_depth_seen = depth;

        const u64 q = Q.ell;
        const u64 base_lim = std::max(fb.L_g, fb.L_f);
        // Gentle shrinking bound for unknown children (< q), while allowing any known vlog_map prime <= base_lim!
        u64 B_child = (q <= base_lim * 4)
            ? base_lim
            : std::max(base_lim, static_cast<u64>(std::pow(static_cast<double>(q), 0.84)));
        if (q > base_lim && B_child >= q) B_child = q - 1;

        double desc_skew = (bp.poly_mode == PolyMode::Conj24)
            ? ((Q.side == 0) ? 1.5 : 4.0)
            : 0.75;
        auto basis = build_special_q_lattice_12d(q, Q.w, Q.e, Q.r0, 1.0 / std::sqrt(desc_skew), std::sqrt(desc_skew));

        // Try progressively larger 6D x 6D MITM balls inside Lambda_Q until we find a smooth descending relation!
        const int radii[] = {4, 6, 8, 10};

        struct DescCand {
            K6i64 a0, a1;
            std::vector<FoldedTerm> merged;
            std::vector<IdealKey> unknown_children;
            u128 coeff_Q_r = 0;
            u64 max_unk_ell = 0;
        };

        auto finish_step = [&](const DescCand& dc) -> bool {
            // Descend smallest unknown children first so easier nodes populate vlog_map early
            std::vector<IdealKey> sorted_unk = dc.unknown_children;
            std::sort(sorted_unk.begin(), sorted_unk.end(),
                      [](const IdealKey& x, const IdealKey& y) { return x.ell < y.ell; });
            for (const auto& ch : sorted_unk) {
                if (!descend_ideal(ch, depth + 1, quiet)) return false;
            }
            // Compute Schirokauer pivots for (a0, a1) and solve for vlog(Q) mod r!
            auto full_sm = sm_eng.compute_sm_48(dc.a0, dc.a1);
            const Mont128& mr = bp.mont_r;
            u128 rhs_sum = 0;
            for (const auto& t : dc.merged) {
                if (t.coeff.is_zero() || t.rep == Q) continue;
                u128 cv = t.coeff.eval_mod_r(bp.omega12, mr);
                rhs_sum = mr.add_raw(rhs_sum, mr.mul_std(cv, vlog_map.at(t.rep)));
            }
            for (int k = 0; k < bp.sm_ambient_dim(); ++k) {
                if (lr.sm_weights[k] != 0) {
                    u128 smv = full_sm[static_cast<size_t>(fo.tel.sm_pivots[k])];
                    rhs_sum = mr.add_raw(rhs_sum, mr.mul_std(smv, lr.sm_weights[k]));
                }
            }
            u128 vlog_Q = mr.mul_std(mr.neg_raw(rhs_sum), mr.inv_prime_std(dc.coeff_Q_r));
            vlog_map[Q] = vlog_Q;
            ++nodes_descended;
            if (!quiet && depth <= 2) {
                int qbits = 64 - __builtin_clzll(q);
                std::cout << "      [Descend d=" << depth << "] side=" << static_cast<int>(Q.side)
                          << " q=" << q << " (" << qbits << "b) -> " << dc.unknown_children.size()
                          << " child(ren) OK" << std::endl;
            }
            return true;
        };

        for (int r_sq : radii) {
            Ball6D ball_in, ball_out;
            ball_in.build(r_sq, false);
            ball_out.build(r_sq, true);

            // Score via exact MITM over desc_g_ideals
            auto scores = mitm_score_box_exact_test(basis, ball_in, ball_out, desc_g_ideals, desc_max_ell);
            const size_t n_in = ball_in.pts.size();
            const size_t n_out = ball_out.pts.size();

            // Collect top-scoring cells (sorted descending by byte score!)
            std::vector<std::pair<uint8_t, u32>> cands;
            cands.reserve(4096);
            uint8_t min_sc = (r_sq <= 4) ? 0 : 12;
            for (size_t v = 1; v < n_out; ++v) {
                for (size_t u = 0; u < n_in; ++u) {
                    size_t cell = v * n_in + u;
                    if (scores[cell] >= min_sc) {
                        cands.push_back({scores[cell], static_cast<u32>(cell)});
                    }
                }
            }
            std::sort(cands.begin(), cands.end(),
                      [](const auto& a, const auto& b) { return a.first > b.first; });
            size_t max_check = std::min<size_t>(cands.size(), (r_sq <= 6) ? 2500 : 5000);

            std::vector<DescCand> good_steps;
            good_steps.reserve(8);
            bool have_one_child = false;
            size_t one_child_ci = 0;

            for (size_t ci = 0; ci < max_check; ++ci) {
                // If we already found a 1-child step, scan at most 300 more cands looking for a 0-child direct hit
                if (have_one_child && ci > one_child_ci + 300) break;
                if (good_steps.size() >= 6) break;

                u32 cell = cands[ci].second;
                size_t v = cell / n_in;
                size_t u = cell - v * n_in;

                K6i64 a0{}, a1{};
                for (int d = 0; d < 6; ++d) {
                    if (ball_in.pts[u][d] != 0) {
                        i64 z = ball_in.pts[u][d];
                        for (int i = 0; i < 6; ++i) { a0[i] += z * basis[d][i]; a1[i] += z * basis[d][6 + i]; }
                    }
                    if (ball_out.pts[v][d] != 0) {
                        i64 z = ball_out.pts[v][d];
                        for (int i = 0; i < 6; ++i) { a0[i] += z * basis[6 + d][i]; a1[i] += z * basis[6 + d][6 + i]; }
                    }
                }

                ProjKey pk;
                if (!compute_projective_c12_key(a0, a1, bp.eta_case_a, bp.s_p1, pk)) continue;

                // Factor g-side norm (fast: stop trial division once cofactor fits in u128!)
                Int320 ng = norm_g_for_bp(a0, a1, bp);
                if (ng.is_zero()) continue;
                std::vector<u64> g_raw;
                if (Q.side == 0) {
                    if (!ng.try_div_u64(q)) continue;
                    g_raw.push_back(q);
                    while (ng.try_div_u64(q)) g_raw.push_back(q);
                }
                ng.strip_small(2); ng.strip_small(3); ng.strip_small(5); ng.strip_small(7);
                for (u64 rp : bp.ramified_g_primes) {
                    if (ng.fits_u128() && ng.to_u128() == 1) break;
                    while (ng.try_div_u64(rp)) {}
                }
                for (u32 p : small_trial_primes) {
                    if (p <= 7) continue;
                    if (p > 500 && ng.fits_u128()) break;
                    if (ng.fits_u128() && ng.to_u128() == 1) break;
                    while (ng.try_div_u64(p)) g_raw.push_back(p);
                }
                if (!ng.fits_u128()) {
                    for (u32 p : fb.g_split_primes) {
                        if (p <= 8192) continue;
                        if (ng.fits_u128()) break;
                        while (ng.try_div_u64(p)) g_raw.push_back(p);
                    }
                }
                if (!ng.fits_u128()) continue;
                if (ng.to_u128() > 1 && !factor_smooth_u128(ng.to_u128(), B_child, g_raw, 8000)) continue;

                // Factor f-side norm (fast: stop trial division once cofactor fits in u128!)
                Int320 nf = norm_f_for_bp(a0, a1, bp);
                if (nf.is_zero()) continue;
                std::vector<u64> f_raw;
                if (Q.side == 1) {
                    if (!nf.try_div_u64(q)) continue;
                    f_raw.push_back(q);
                    while (nf.try_div_u64(q)) f_raw.push_back(q);
                }
                nf.strip_small(2); nf.strip_small(3); nf.strip_small(5); nf.strip_small(7);
                for (u32 p : small_trial_primes) {
                    if (p <= 7) continue;
                    if (p > 500 && nf.fits_u128()) break;
                    if (nf.fits_u128() && nf.to_u128() == 1) break;
                    while (nf.try_div_u64(p)) f_raw.push_back(p);
                }
                if (!nf.fits_u128()) {
                    for (u32 p : fb.f_split_primes) {
                        if (p <= 8192) continue;
                        if (nf.fits_u128()) break;
                        while (nf.try_div_u64(p)) f_raw.push_back(p);
                    }
                }
                if (!nf.fits_u128()) continue;
                if (nf.to_u128() > 1 && !factor_smooth_u128(nf.to_u128(), B_child, f_raw, 8000)) continue;

                // Fold into canonical C_12 ideal terms
                auto to_pp = [](std::vector<u64>& v) {
                    std::sort(v.begin(), v.end());
                    std::vector<std::pair<u64, int>> pp;
                    for (u64 x : v) {
                        if (!pp.empty() && pp.back().first == x) ++pp.back().second;
                        else pp.push_back({x, 1});
                    }
                    return pp;
                };
                auto pp_g = to_pp(g_raw);
                auto pp_f = to_pp(f_raw);

                std::vector<FoldedTerm> terms;
                bool ok = true;
                u64 max_bound = std::max(q, B_child);
                for (const auto& [ell, mult] : pp_g) {
                    if (!decompose_prime_at_relation(a0, a1, bp, 0, ell, mult, max_bound, terms)) {
                        ok = false; break;
                    }
                }
                if (!ok) continue;
                for (const auto& [ell, mult] : pp_f) {
                    if (!decompose_prime_at_relation(a0, a1, bp, 1, ell, mult, max_bound, terms)) {
                        ok = false; break;
                    }
                }
                if (!ok) continue;

                std::sort(terms.begin(), terms.end(),
                          [](const FoldedTerm& x, const FoldedTerm& y) { return x.rep < y.rep; });
                std::vector<FoldedTerm> merged;
                for (const auto& t : terms) {
                    if (!merged.empty() && merged.back().rep == t.rep) merged.back().coeff += t.coeff;
                    else merged.push_back(t);
                }

                // Check Q appears with non-zero coeff mod r, and all unknown children are strictly smaller f_K=1!
                u128 coeff_Q_r = 0;
                std::vector<IdealKey> unknown_children;
                u64 max_unk_ell = 0;
                bool valid_step = true;
                for (const auto& t : merged) {
                    if (t.coeff.is_zero()) continue;
                    if (t.rep == Q) {
                        coeff_Q_r = t.coeff.eval_mod_r(bp.omega12, bp.mont_r);
                    } else if (vlog_map.find(t.rep) == vlog_map.end()) {
                        if (t.rep.fk != 1 || t.rep.ell >= q || failed_ideals.count(t.rep)) {
                            valid_step = false; break;
                        }
                        unknown_children.push_back(t.rep);
                        if (t.rep.ell > max_unk_ell) max_unk_ell = t.rep.ell;
                    }
                }
                if (!valid_step || coeff_Q_r == 0) continue;
                if (unknown_children.size() > 3) continue;

                DescCand dc{a0, a1, std::move(merged), std::move(unknown_children), coeff_Q_r, max_unk_ell};
                if (dc.unknown_children.empty()) {
                    if (finish_step(dc)) return true;
                    continue;
                }
                if (dc.unknown_children.size() == 1 && !have_one_child) {
                    have_one_child = true;
                    one_child_ci = ci;
                }
                good_steps.push_back(std::move(dc));
            }

            // Try collected smooth steps in order of fewest unknown children, then smallest max unknown prime
            std::sort(good_steps.begin(), good_steps.end(),
                      [](const DescCand& a, const DescCand& b) {
                          if (a.unknown_children.size() != b.unknown_children.size())
                              return a.unknown_children.size() < b.unknown_children.size();
                          return a.max_unk_ell < b.max_unk_ell;
                      });
            size_t try_lim = std::min<size_t>(good_steps.size(), 3);
            for (size_t gi = 0; gi < try_lim; ++gi) {
                if (finish_step(good_steps[gi])) return true;
            }
        }
        failed_ideals.insert(Q);
        return false;
    }

    // Compute exact virtual log (in vlog_map scale) of any element z in G_T!
    // Uses Theorem 3.1: 12D F_{p^6}^*-projective lattice L_proj(z^{(t)}) -> ONE g-norm!
    u128 compute_gt_vlog(const Fp12Elem& z_target, u64 rng_seed, int nthreads = 1, bool quiet = false) {
        std::mt19937_64 rng(rng_seed);
        const Mont128& mr = bp.mont_r;
        const int workers = std::max(1, nthreads);

        // Choose bootstrap prime bound B_boot based on poly_mode & log2(p)
        u64 B_boot = 0;
        if (bp.poly_mode == PolyMode::Conj24) {
            B_boot = (bp.log2_p <= 36.0) ? (1ULL << 44)
                   : (bp.log2_p <= 42.0) ? (1ULL << 50)
                                         : (1ULL << 56);
        } else {
            B_boot = (bp.log2_p <= 35.5) ? (1ULL << 32)
                   : (bp.log2_p <= 40.5) ? (1ULL << 38)
                   : (bp.log2_p <= 52.0) ? (1ULL << 44)
                   : (bp.log2_p <= 66.0) ? (1ULL << 52)
                                         : (1ULL << 60);
        }

        // Subset of g_unfolded for fast MITM sieving on L_proj
        const bool use_u16_fast = (bp.poly_mode == PolyMode::Conj24 && bp.log2_p <= 36.0);
        std::vector<GSideIdeal> boot_g_ideals;
        if (use_u16_fast) {
            boot_g_ideals = fb.g_unfolded;
        } else {
            boot_g_ideals.reserve(std::min<size_t>(fb.g_unfolded.size(), 25000));
            for (const auto& id : fb.g_unfolded) {
                if (id.ell <= 262144) boot_g_ideals.push_back(id);
                else break;
            }
        }
        const u32 boot_max_ell = boot_g_ideals.empty() ? 256 : boot_g_ideals.back().ell;

        Ball6D ball_in, ball_out;
        const int boot_r = use_u16_fast ? 8 : 5;
        ball_in.build(boot_r, false);
        ball_out.build(boot_r, true);
        const size_t n_in = ball_in.pts.size();
        const size_t n_out = ball_out.pts.size();

        const int max_trials = 3000;
        std::vector<u128> alphas(static_cast<size_t>(max_trials));
        for (int t = 0; t < max_trials; ++t) {
            alphas[static_cast<size_t>(t)] = ((static_cast<u128>(rng()) << 64) | rng()) % (bp.r - 1) + 1;
        }

        std::atomic<int> next_trial{0};
        std::atomic<bool> found{false};
        std::mutex desc_mtx;
        u128 result_vlog = 0;

        auto worker_fn = [&]() {
            while (!found.load(std::memory_order_relaxed)) {
                int trial = next_trial.fetch_add(1);
                if (trial >= max_trials) break;
                u128 alpha = alphas[static_cast<size_t>(trial)];
                Fp12Elem z_t = pe.fp12_pow_u128(z_target, alpha);
                bool c1_nz = false;
                for (int i = 0; i < 6; ++i) if (z_t.c1[i] != 0) c1_nz = true;
                if (!c1_nz) continue;
                Fp12Elem z_t_exp = pe.fp12_final_exp(z_t);
                if (z_t_exp == pe.fp12_one()) continue;

                auto basis = build_proj_bootstrap_lattice(z_t);
                std::vector<std::pair<uint16_t, u32>> top;
                top.reserve(4096);
                if (use_u16_fast) {
                    auto scores = mitm_score_box_u16(basis, ball_in, ball_out, boot_g_ideals, boot_max_ell);
                    for (size_t v = 1; v < n_out; ++v) {
                        for (size_t u = 0; u < n_in; ++u) {
                            size_t cell = v * n_in + u;
                            if (scores[cell] >= 330) top.push_back({scores[cell], static_cast<u32>(cell)});
                        }
                    }
                } else {
                    auto scores = mitm_score_box_exact_test(basis, ball_in, ball_out, boot_g_ideals, boot_max_ell);
                    for (size_t v = 1; v < n_out; ++v) {
                        for (size_t u = 0; u < n_in; ++u) {
                            size_t cell = v * n_in + u;
                            if (scores[cell] >= 12) top.push_back({scores[cell], static_cast<u32>(cell)});
                        }
                    }
                }
                std::sort(top.begin(), top.end(),
                          [](const auto& a, const auto& b) { return a.first > b.first; });
                size_t lim = std::min<size_t>(top.size(), 250);

                for (size_t ci = 0; ci < lim && !found.load(std::memory_order_relaxed); ++ci) {
                    u32 cell = top[ci].second;
                    size_t v = cell / n_in;
                    size_t u = cell - v * n_in;

                    K6i64 a0{}, a1{};
                    for (int d = 0; d < 6; ++d) {
                        if (ball_in.pts[u][d] != 0) {
                            i64 z = ball_in.pts[u][d];
                            for (int i = 0; i < 6; ++i) { a0[i] += z * basis[d][i]; a1[i] += z * basis[d][6 + i]; }
                        }
                        if (ball_out.pts[v][d] != 0) {
                            i64 z = ball_out.pts[v][d];
                            for (int i = 0; i < 6; ++i) { a0[i] += z * basis[6 + d][i]; a1[i] += z * basis[6 + d][6 + i]; }
                        }
                    }

                    std::vector<u64> g_raw;
                    if (use_u16_fast) {
                        Int320 ng = norm_g_for_bp(a0, a1, bp);
                        if (ng.is_zero()) continue;
                        ng.strip_small(2); ng.strip_small(3); ng.strip_small(5); ng.strip_small(7);
                        for (u64 rp : bp.ramified_g_primes) while (ng.try_div_u64(rp)) {}
                        for (u32 p : small_trial_primes) {
                            if (p <= 7) continue;
                            if (ng.fits_u128() && ng.to_u128() == 1) break;
                            while (ng.try_div_u64(p)) g_raw.push_back(p);
                        }
                        for (u32 p : fb.g_split_primes) {
                            if (p <= 8192) continue;
                            if (ng.fits_u128() && ng.to_u128() == 1) break;
                            while (ng.try_div_u64(p)) g_raw.push_back(p);
                        }
                        if (ng.bit_length() > 190) continue;
                        bool peel_ok = true;
                        while (!ng.fits_u128()) {
                            u64 d = rho_192_small_factor(ng, 40000);
                            if (d <= 1) { peel_ok = false; break; }
                            std::vector<u64> df;
                            if (!factor_smooth_u128(d, B_boot, df, 120000)) { peel_ok = false; break; }
                            for (u64 fp : df) while (ng.try_div_u64(fp)) g_raw.push_back(fp);
                        }
                        if (!peel_ok) continue;
                        if (ng.to_u128() > 1 && !factor_smooth_u128(ng.to_u128(), B_boot, g_raw, 150000)) continue;
                    } else {
                        // Exact arbitrary-precision |N_g(a0, a1)|
                        BigUInt ng = norm_g_big(a0, a1, bp.g_c1, bp.g_c0);
                        if (ng.is_zero()) continue;

                        while (big_try_div_u64(ng, 2)) {}
                        while (big_try_div_u64(ng, 3)) {}
                        while (big_try_div_u64(ng, 5)) {}
                        while (big_try_div_u64(ng, 7)) {}
                        for (u64 rp : bp.ramified_g_primes) {
                            while (big_try_div_u64(ng, rp)) {}
                        }
                        for (u32 p : small_trial_primes) {
                            if (p <= 7) continue;
                            if (ng.bit_length() <= 1) break;
                            while (big_try_div_u64(ng, p)) g_raw.push_back(p);
                        }
                        for (u32 p : fb.g_split_primes) {
                            if (p <= 8192) continue;
                            if (ng.bit_length() <= 1) break;
                            while (big_try_div_u64(ng, p)) g_raw.push_back(p);
                        }
                        if (ng.bit_length() > 235) continue;
                        if (ng.bit_length() > 1) {
                            if (!factor_big_smooth(ng, B_boot, pm1_primes, g_raw, 400)) continue;
                        }
                    }

                    // Verify exact G_T lift identity: ((a0 + a1*X) mod p)^{(p^{12}-1)/r} == z_t^{(p^{12}-1)/r}!
                    if (pe.fp12_final_exp(pe.fp12_from_relation(a0, a1)) != z_t_exp) continue;

                    // Decompose all prime factors > 7 of |N_g| into canonical C_12 g-side ideals
                    std::sort(g_raw.begin(), g_raw.end());
                    std::vector<std::pair<u64, int>> pp_g;
                    for (u64 x : g_raw) {
                        if (!pp_g.empty() && pp_g.back().first == x) ++pp_g.back().second;
                        else pp_g.push_back({x, 1});
                    }

                    std::vector<FoldedTerm> terms;
                    bool ok = true;
                    for (const auto& [ell, mult] : pp_g) {
                        if (!decompose_prime_at_relation(a0, a1, bp, 0, ell, mult, B_boot, terms)) {
                            ok = false; break;
                        }
                    }
                    if (!ok) continue;

                    // Lock-free prefilter: require all non-2-core ideals to be f_K=1, <= 4 large (>2^26) unknown ideals
                    size_t est_unk = 0;
                    size_t est_big_unk = 0;
                    bool fk_ok = true;
                    for (const auto& t : terms) {
                        if (!initial_2core_set.count(t.rep)) {
                            if (t.rep.fk != 1) { fk_ok = false; break; }
                            ++est_unk;
                            if (t.rep.ell > (1ULL << 26)) ++est_big_unk;
                        }
                    }
                    if (!fk_ok || (use_u16_fast && (est_big_unk > 4 || est_unk > 8))) continue;

                    std::lock_guard<std::mutex> lk(desc_mtx);
                    if (found.load(std::memory_order_relaxed)) break;

                    if (!quiet && use_u16_fast) {
                        std::cout << "    [Phase-B] Candidate lift on trial=" << trial
                                  << " (" << terms.size() << " terms, ~" << est_unk
                                  << " unknown ideals) -> descending..." << std::endl;
                    }

                    // Sort terms by ell ascending so smallest unknown ideals descend first
                    std::vector<IdealKey> to_desc;
                    for (const auto& t : terms) {
                        if (vlog_map.find(t.rep) == vlog_map.end()) to_desc.push_back(t.rep);
                    }
                    std::sort(to_desc.begin(), to_desc.end(),
                              [](const IdealKey& x, const IdealKey& y) { return x.ell < y.ell; });

                    // Descend every g-side ideal not yet in vlog_map!
                    bool all_desc = true;
                    for (const auto& id : to_desc) {
                        if (!descend_ideal(id, 1, quiet)) { all_desc = false; break; }
                    }
                    if (!all_desc) continue;

                    // Sum virtual logs: vlog(z_t) = sum_P coeff_P(omega12) * vlog(P) mod r
                    u128 v_zt = 0;
                    for (const auto& t : terms) {
                        u128 cv = t.coeff.eval_mod_r(bp.omega12, mr);
                        v_zt = mr.add_raw(v_zt, mr.mul_std(cv, vlog_map.at(t.rep)));
                    }
                    ++nodes_descended;
                    result_vlog = mr.mul_std(v_zt, mr.inv_prime_std(alpha));
                    found.store(true, std::memory_order_relaxed);
                    if (!quiet) {
                        std::cout << "    [Phase-B] Found smooth G_T lift on trial=" << trial
                                  << " (" << terms.size() << " active ideals, max_depth="
                                  << max_depth_seen << ", nodes=" << nodes_descended << ")"
                                  << std::endl;
                    }
                    break;
                }
            }
        };

        if (workers == 1) {
            worker_fn();
        } else {
            std::vector<std::thread> pool;
            for (int t = 0; t < workers; ++t) pool.emplace_back(worker_fn);
            for (auto& th : pool) th.join();
        }
        if (!found.load()) {
            throw std::runtime_error("Phase-B bootstrap failed to find smooth G_T lift!");
        }
        return result_vlog;
    }
};

// ============================================================================
// Main Stage 4 Driver
// ============================================================================
DescentResult run_stage4_descent_dlp(
    const BNParams& bp,
    const FactorBase& fb,
    const SchirokauerEngine& sm_eng,
    const FilterOutput& fo,
    const LinalgResult& lr,
    const std::string& challenge_mode,
    u64 planted_seed,
    int threads,
    bool quiet
) {
    auto t0 = std::chrono::steady_clock::now();
    DescentResult res;
    res.challenge_mode = challenge_mode;
    const Mont128& mr = bp.mont_r;

    // Initialize zero-oracle F_{p^{12}} = O_{L_g}/(p) reduced Tate pairing engine
    PairingEngine pe;
    pe.init(bp);
    res.pairing_ok = true;

    // ------------------------------------------------------------------------
    // Step 4.0: 100/100 Independent Hold-Out Zero-Oracle G_T Consistency Audit
    // ------------------------------------------------------------------------
    // Pick a reference 2-core relation with non-zero g-side virtual log
    u128 vg_ref = 0;
    Fp12Elem z_ref;
    bool found_ref = false;
    for (size_t r = 0; r < fo.rows_2core.size(); ++r) {
        u128 vg = 0;
        for (const auto& e : fo.rows_2core[r].entries) {
            if (fo.cols_2core_ideals[e.col].side != 0) continue;
            u128 ev = e.val.eval_mod_r(bp.omega12, mr);
            vg = mr.add_raw(vg, mr.mul_std(ev, lr.vlogs_2core[e.col]));
        }
        if (vg != 0) {
            const auto& rel = fo.unique_rels[fo.rows_2core[r].rel_id];
            Fp12Elem z = pe.fp12_final_exp(pe.fp12_from_relation(rel.a0, rel.a1));
            if (z != pe.fp12_one()) {
                vg_ref = vg;
                z_ref = z;
                found_ref = true;
                break;
            }
        }
    }
    if (!found_ref) throw std::runtime_error("No non-trivial reference relation found in 2-core!");

    // Check every hold-out relation (excluded from UP-SGE & Block Wiedemann!) in F_{p^{12}}^*
    const auto& holdouts = fo.holdout_rows_2core;
    for (size_t hi = 0; hi < holdouts.size(); ++hi) {
        const auto& row = holdouts[hi];
        const auto& rel = fo.unique_rels[row.rel_id];
        u128 vg = 0, vf = 0;
        for (const auto& e : row.entries) {
            u128 ev = e.val.eval_mod_r(bp.omega12, mr);
            u128 term = mr.mul_std(ev, lr.vlogs_2core[e.col]);
            if (fo.cols_2core_ideals[e.col].side == 0) vg = mr.add_raw(vg, term);
            else vf = mr.add_raw(vf, term);
        }
        auto full_sm = sm_eng.compute_sm_48(rel.a0, rel.a1);
        u128 sm_sum = 0;
        for (int k = 0; k < bp.sm_ambient_dim(); ++k) {
            if (lr.sm_weights[k] != 0) {
                u128 smv = full_sm[static_cast<size_t>(fo.tel.sm_pivots[k])];
                sm_sum = mr.add_raw(sm_sum, mr.mul_std(smv, lr.sm_weights[k]));
            }
        }
        // Check vg + vf + sm_sum == 0 (mod r) AND z_h^{vg_ref} == z_ref^{vg} in G_T!
        bool lin_ok = (mr.add_raw(mr.add_raw(vg, vf), sm_sum) == 0);
        Fp12Elem z_h = pe.fp12_final_exp(pe.fp12_from_relation(rel.a0, rel.a1));
        bool gt_ok = (pe.fp12_pow_u128(z_h, vg_ref) == pe.fp12_pow_u128(z_ref, vg));
        ++res.holdout_tested;
        if (lin_ok && gt_ok) ++res.holdout_passed;
    }

    // ------------------------------------------------------------------------
    // Step 4.1: Generate Target Challenge Point Q_1 on E(F_p)
    // ------------------------------------------------------------------------
    if (challenge_mode == "planted") {
        std::mt19937_64 rng(planted_seed);
        res.planted_k = ((static_cast<u128>(rng()) << 64) | rng()) % (bp.r - 2) + 2;
        res.has_planted_k = true;
        res.Q1 = ec_mul_fp(res.planted_k, bp.G1, bp.mont_p);
    } else {
        // Cryptographically honest zero-oracle SHA-256 hash-to-curve (unknown k!)
        res.Q1 = bp.hash_to_curve_challenge();
    }

    // Transfer curve DLP to G_T via reduced Tate pairing: z_G = e(G1, Q2), z_Q = e(Q1, Q2)
    Fp12Elem z_G = pe.z_G;
    Fp12Elem z_Q = pe.tate_pairing(res.Q1);
    if (z_Q == pe.fp12_one() || pe.fp12_pow_u128(z_Q, bp.r) != pe.fp12_one()) {
        throw std::runtime_error("Pairing z_Q is not a valid order-r element in G_T!");
    }

    if (!quiet) {
        std::cout << "    [Stage 4.0] Zero-oracle hold-out G_T audit: "
                  << res.holdout_passed << "/" << res.holdout_tested << " PASS" << std::endl;
    }

    // ------------------------------------------------------------------------
    // Step 4.2: Phase-B Individual-Log Descent for z_G and z_Q
    // ------------------------------------------------------------------------
    auto td0 = std::chrono::steady_clock::now();
    PhaseBDescender desc(bp, fb, sm_eng, pe, fo, lr);
    const int nthreads = (threads > 0)
        ? threads
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    u128 vlog_G = desc.compute_gt_vlog(z_G, 0xD35C1001ULL + static_cast<u64>(bp.u), nthreads, quiet);
    if (vlog_G == 0) throw std::runtime_error("Phase-B computed vlog(z_G) == 0!");
    u128 vlog_Q = desc.compute_gt_vlog(z_Q, 0xD35C2002ULL + static_cast<u64>(bp.u), nthreads, quiet);
    auto td1 = std::chrono::steady_clock::now();

    res.max_tree_depth = desc.max_depth_seen;
    res.smooth_nodes_used = desc.nodes_descended;
    res.descent_elapsed_sec = std::chrono::duration<double>(td1 - td0).count();

    // Recover exact secret scalar k = vlog(z_Q) / vlog(z_G) mod r!
    res.recovered_k = mr.mul_std(vlog_Q, mr.inv_prime_std(vlog_G));

    // Bit-exact affine elliptic curve verification: [k]G_1 == Q_1 on E(F_p)!
    EcPointFp check_Q = ec_mul_fp(res.recovered_k, bp.G1, bp.mont_p);
    res.curve_check_pass = (check_Q == res.Q1);
    if (res.has_planted_k && res.recovered_k != res.planted_k) {
        res.curve_check_pass = false;
    }

    auto t1 = std::chrono::steady_clock::now();
    res.total_elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
    return res;
}

} // namespace bn80
