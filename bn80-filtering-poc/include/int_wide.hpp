#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace bn80 {

using u64 = uint64_t;
using i64 = int64_t;
using u32 = uint32_t;
using i32 = int32_t;
using u128 = __uint128_t;
using i128 = __int128_t;

// ============================================================================
// String conversions for u128 / i128
// ============================================================================
inline std::string to_string_u128(u128 v) {
    if (v == 0) return "0";
    std::string s;
    while (v > 0) {
        s.push_back(static_cast<char>('0' + static_cast<int>(v % 10)));
        v /= 10;
    }
    std::reverse(s.begin(), s.end());
    return s;
}

inline std::string to_string_i128(i128 v) {
    if (v < 0) return "-" + to_string_u128(static_cast<u128>(-v));
    return to_string_u128(static_cast<u128>(v));
}

inline u128 from_string_u128(const std::string& s) {
    u128 v = 0;
    for (char c : s) {
        if (c >= '0' && c <= '9') {
            v = v * 10 + static_cast<u128>(c - '0');
        }
    }
    return v;
}

inline int bit_length_u128(u128 v) {
    if (v == 0) return 0;
    u64 hi = static_cast<u64>(v >> 64);
    if (hi != 0) return 128 - __builtin_clzll(hi);
    return 64 - __builtin_clzll(static_cast<u64>(v));
}

// ============================================================================
// 2-limb CIOS Montgomery arithmetic for odd modulus m < 2^126 (e.g., p, r <= 80b)
// ============================================================================
struct Mont128 {
    u64 mod[2] = {0, 0};
    u128 m = 0;
    u64 n0_inv = 0;     // -m^{-1} mod 2^64
    u128 r_mod = 0;     // 2^128 mod m
    u128 r2_mod = 0;    // 2^256 mod m

    Mont128() = default;
    explicit Mont128(u128 modulus) { init(modulus); }

    void init(u128 modulus) {
        assert(modulus > 1 && (modulus & 1) == 1);
        m = modulus;
        mod[0] = static_cast<u64>(m);
        mod[1] = static_cast<u64>(m >> 64);

        // Newton's method for -m^{-1} mod 2^64
        u64 inv = 1;
        for (int i = 0; i < 6; ++i) {
            inv *= (2ULL - mod[0] * inv);
        }
        n0_inv = static_cast<u64>(0ULL - inv);

        // Compute R = 2^128 mod m and R^2 = 2^256 mod m via doubling
        u128 cur = 1;
        for (int i = 0; i < 128; ++i) {
            cur = add_raw(cur, cur);
        }
        r_mod = cur;
        for (int i = 0; i < 128; ++i) {
            cur = add_raw(cur, cur);
        }
        r2_mod = cur;
    }

    inline u128 add_raw(u128 a, u128 b) const {
        u128 s = a + b;
        return (s >= m || s < a) ? (s - m) : s;
    }

    inline u128 sub_raw(u128 a, u128 b) const {
        return (a >= b) ? (a - b) : (a + m - b);
    }

    inline u128 neg_raw(u128 a) const {
        return (a == 0) ? 0 : (m - a);
    }

    // CIOS Montgomery multiplication: returns a * b * 2^{-128} mod m
    // Inputs a, b < m (with m < 2^126 so no limb overflow occurs in carry)
    inline u128 mul_mont(u128 a, u128 b) const {
        const u64 a0 = static_cast<u64>(a);
        const u64 a1 = static_cast<u64>(a >> 64);
        const u64 b0 = static_cast<u64>(b);
        const u64 b1 = static_cast<u64>(b >> 64);

        u64 t0 = 0, t1 = 0, t2 = 0;

        // Iteration 0: b0
        {
            u128 p = static_cast<u128>(a0) * b0;
            t0 = static_cast<u64>(p);
            u128 c = p >> 64;
            p = static_cast<u128>(a1) * b0 + c;
            t1 = static_cast<u64>(p);
            t2 = static_cast<u64>(p >> 64);

            u64 q = t0 * n0_inv;
            p = static_cast<u128>(q) * mod[0] + t0;
            c = p >> 64;
            p = static_cast<u128>(q) * mod[1] + t1 + c;
            t0 = static_cast<u64>(p);
            c = p >> 64;
            u128 s = static_cast<u128>(t2) + c;
            t1 = static_cast<u64>(s);
            t2 = static_cast<u64>(s >> 64);
        }
        // Iteration 1: b1
        {
            u128 p = static_cast<u128>(a0) * b1 + t0;
            t0 = static_cast<u64>(p);
            u128 c = p >> 64;
            p = static_cast<u128>(a1) * b1 + t1 + c;
            t1 = static_cast<u64>(p);
            c = p >> 64;
            u128 s = static_cast<u128>(t2) + c;
            t2 = static_cast<u64>(s);

            u64 q = t0 * n0_inv;
            p = static_cast<u128>(q) * mod[0] + t0;
            c = p >> 64;
            p = static_cast<u128>(q) * mod[1] + t1 + c;
            t0 = static_cast<u64>(p);
            c = p >> 64;
            s = static_cast<u128>(t2) + c;
            t1 = static_cast<u64>(s);
            t2 = static_cast<u64>(s >> 64);
        }

        u128 res = (static_cast<u128>(t1) << 64) | t0;
        if (t2 != 0 || res >= m) {
            res -= m;
        }
        return res;
    }

    inline u128 to_mont(u128 x) const {
        return mul_mont(x % m, r2_mod);
    }

    inline u128 from_mont(u128 x) const {
        return mul_mont(x, 1);
    }

    inline u128 mul_std(u128 a, u128 b) const {
        return from_mont(mul_mont(to_mont(a), to_mont(b)));
    }

    inline u128 pow_mont(u128 base_m, u128 exp) const {
        u128 res = r_mod;
        while (exp > 0) {
            if (exp & 1) res = mul_mont(res, base_m);
            base_m = mul_mont(base_m, base_m);
            exp >>= 1;
        }
        return res;
    }

    inline u128 pow_std(u128 base, u128 exp) const {
        return from_mont(pow_mont(to_mont(base), exp));
    }

    // Standard modular inverse via Fermat (for prime m) or binary extended GCD
    u128 inv_prime_std(u128 a) const {
        a %= m;
        if (a == 0) return 0;
        return pow_std(a, m - 2);
    }

    u128 inv_prime_mont(u128 a_m) const {
        if (a_m == 0) return 0;
        return pow_mont(a_m, m - 2);
    }
};

// ============================================================================
// UInt192 + 3-limb CIOS Montgomery arithmetic for odd modulus M < 2^190 (r^2 <= 160b)
// ============================================================================
struct UInt192 {
    u64 w[3] = {0, 0, 0};

    UInt192() = default;
    constexpr UInt192(u64 a0, u64 a1 = 0, u64 a2 = 0) : w{a0, a1, a2} {}
    explicit constexpr UInt192(u128 v)
        : w{static_cast<u64>(v), static_cast<u64>(v >> 64), 0} {}

    bool is_zero() const { return (w[0] | w[1] | w[2]) == 0; }

    bool operator==(const UInt192& o) const {
        return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2];
    }
    bool operator!=(const UInt192& o) const { return !(*this == o); }

    bool operator>=(const UInt192& o) const {
        if (w[2] != o.w[2]) return w[2] > o.w[2];
        if (w[1] != o.w[1]) return w[1] > o.w[1];
        return w[0] >= o.w[0];
    }
    bool operator<(const UInt192& o) const { return !(*this >= o); }

    static UInt192 add(const UInt192& a, const UInt192& b, u64* carry_out = nullptr) {
        UInt192 r;
        u128 s = static_cast<u128>(a.w[0]) + b.w[0];
        r.w[0] = static_cast<u64>(s);
        s = static_cast<u128>(a.w[1]) + b.w[1] + (s >> 64);
        r.w[1] = static_cast<u64>(s);
        s = static_cast<u128>(a.w[2]) + b.w[2] + (s >> 64);
        r.w[2] = static_cast<u64>(s);
        if (carry_out) *carry_out = static_cast<u64>(s >> 64);
        return r;
    }

    static UInt192 sub(const UInt192& a, const UInt192& b, u64* borrow_out = nullptr) {
        UInt192 r;
        u64 borrow = 0;
        for (int i = 0; i < 3; ++i) {
            u64 d = a.w[i] - b.w[i];
            u64 b1 = (a.w[i] < b.w[i]) ? 1ULL : 0ULL;
            u64 d2 = d - borrow;
            u64 b2 = (d < borrow) ? 1ULL : 0ULL;
            r.w[i] = d2;
            borrow = b1 | b2;
        }
        if (borrow_out) *borrow_out = borrow;
        return r;
    }

    // Exact product of two u128 values (< 2^96 each, so product < 2^192)
    static UInt192 mul_u128(u128 a, u128 b) {
        u64 a0 = static_cast<u64>(a), a1 = static_cast<u64>(a >> 64);
        u64 b0 = static_cast<u64>(b), b1 = static_cast<u64>(b >> 64);
        u128 p00 = static_cast<u128>(a0) * b0;
        u128 p01 = static_cast<u128>(a0) * b1;
        u128 p10 = static_cast<u128>(a1) * b0;
        u128 p11 = static_cast<u128>(a1) * b1;

        UInt192 r;
        r.w[0] = static_cast<u64>(p00);
        u128 mid = (p00 >> 64) + static_cast<u64>(p01) + static_cast<u64>(p10);
        r.w[1] = static_cast<u64>(mid);
        u128 hi = (mid >> 64) + (p01 >> 64) + (p10 >> 64) + static_cast<u64>(p11);
        r.w[2] = static_cast<u64>(hi);
        return r;
    }

    // Divide UInt192 by u128 divisor (schoolbook binary division; used only once per SM coord)
    static void divmod_u128(const UInt192& num, u128 den, u128& quot, u128& rem) {
        u128 q = 0;
        u128 r = 0;
        for (int bit = 191; bit >= 0; --bit) {
            r <<= 1;
            u64 limb = num.w[bit >> 6];
            if ((limb >> (bit & 63)) & 1ULL) r |= 1;
            if (r >= den) {
                r -= den;
                if (bit < 128) q |= (static_cast<u128>(1) << bit);
            }
        }
        quot = q;
        rem = r;
    }
};

struct Mont192 {
    UInt192 m;
    u64 n0_inv = 0;
    UInt192 r_mod;   // 2^192 mod m
    UInt192 r2_mod;  // 2^384 mod m

    Mont192() = default;
    explicit Mont192(const UInt192& modulus) { init(modulus); }

    void init(const UInt192& modulus) {
        assert((modulus.w[0] & 1) == 1);
        m = modulus;
        u64 inv = 1;
        for (int i = 0; i < 6; ++i) inv *= (2ULL - m.w[0] * inv);
        n0_inv = static_cast<u64>(0ULL - inv);

        UInt192 cur(1, 0, 0);
        for (int i = 0; i < 192; ++i) cur = add(cur, cur);
        r_mod = cur;
        for (int i = 0; i < 192; ++i) cur = add(cur, cur);
        r2_mod = cur;
    }

    inline UInt192 add(const UInt192& a, const UInt192& b) const {
        u64 c = 0;
        UInt192 s = UInt192::add(a, b, &c);
        if (c || s >= m) s = UInt192::sub(s, m);
        return s;
    }

    inline UInt192 sub(const UInt192& a, const UInt192& b) const {
        if (a >= b) return UInt192::sub(a, b);
        u64 c = 0;
        UInt192 t = UInt192::add(a, m, &c);
        return UInt192::sub(t, b);
    }

    inline UInt192 neg(const UInt192& a) const {
        return a.is_zero() ? a : UInt192::sub(m, a);
    }

    inline UInt192 mul(const UInt192& a, const UInt192& b) const {
        u64 t0 = 0, t1 = 0, t2 = 0, t3 = 0;
        for (int i = 0; i < 3; ++i) {
            const u64 bi = b.w[i];
            u128 p = static_cast<u128>(a.w[0]) * bi + t0;
            t0 = static_cast<u64>(p);
            u128 c = p >> 64;

            p = static_cast<u128>(a.w[1]) * bi + t1 + c;
            t1 = static_cast<u64>(p);
            c = p >> 64;

            p = static_cast<u128>(a.w[2]) * bi + t2 + c;
            t2 = static_cast<u64>(p);
            c = p >> 64;

            u128 s = static_cast<u128>(t3) + c;
            t3 = static_cast<u64>(s);

            const u64 q = t0 * n0_inv;
            p = static_cast<u128>(q) * m.w[0] + t0;
            c = p >> 64;

            p = static_cast<u128>(q) * m.w[1] + t1 + c;
            t0 = static_cast<u64>(p);
            c = p >> 64;

            p = static_cast<u128>(q) * m.w[2] + t2 + c;
            t1 = static_cast<u64>(p);
            c = p >> 64;

            s = static_cast<u128>(t3) + c;
            t2 = static_cast<u64>(s);
            t3 = static_cast<u64>(s >> 64);
        }
        UInt192 res(t0, t1, t2);
        if (t3 != 0 || res >= m) res = UInt192::sub(res, m);
        return res;
    }

    inline UInt192 to_mont(const UInt192& x) const {
        UInt192 v = x;
        while (v >= m) v = UInt192::sub(v, m);
        return mul(v, r2_mod);
    }

    inline UInt192 from_mont(const UInt192& x) const {
        return mul(x, UInt192(1, 0, 0));
    }

    inline UInt192 from_i64(i64 v) const {
        if (v >= 0) return to_mont(UInt192(static_cast<u64>(v), 0, 0));
        return neg(to_mont(UInt192(static_cast<u64>(-v), 0, 0)));
    }
};

// ============================================================================
// Int320: Fixed-width signed wide integer (8 limbs = 512 bits for overflow-free
// intermediate cubic cancellations in K_{6,35}^+ 2-step tower norm, zero heap alloc)
// ============================================================================
struct Int320 {
    static constexpr int NLIMBS = 8;
    u64 w[NLIMBS] = {0, 0, 0, 0, 0, 0, 0, 0};
    bool neg = false;

    Int320() = default;
    explicit Int320(i128 v) {
        if (v < 0) {
            neg = true;
            u128 av = static_cast<u128>(-(v + 1)) + 1;
            w[0] = static_cast<u64>(av);
            w[1] = static_cast<u64>(av >> 64);
        } else {
            neg = false;
            u128 av = static_cast<u128>(v);
            w[0] = static_cast<u64>(av);
            w[1] = static_cast<u64>(av >> 64);
        }
    }
    static Int320 from_u128(u128 v) {
        Int320 r;
        r.w[0] = static_cast<u64>(v);
        r.w[1] = static_cast<u64>(v >> 64);
        return r;
    }

    bool is_zero() const {
        u64 acc = 0;
        for (int i = 0; i < NLIMBS; ++i) acc |= w[i];
        return acc == 0;
    }

    void normalize() {
        if (is_zero()) neg = false;
    }

    Int320 abs() const {
        Int320 r = *this;
        r.neg = false;
        return r;
    }

    Int320 operator-() const {
        Int320 r = *this;
        if (!r.is_zero()) r.neg = !r.neg;
        return r;
    }

    bool fits_u128() const {
        if (neg) return false;
        u64 hi = 0;
        for (int i = 2; i < NLIMBS; ++i) hi |= w[i];
        return hi == 0;
    }

    u128 to_u128() const {
        return (static_cast<u128>(w[1]) << 64) | w[0];
    }

    int bit_length() const {
        for (int i = NLIMBS - 1; i >= 0; --i) {
            if (w[i] != 0) return i * 64 + (64 - __builtin_clzll(w[i]));
        }
        return 0;
    }

    static int cmp_mag(const Int320& a, const Int320& b) {
        for (int i = NLIMBS - 1; i >= 0; --i) {
            if (a.w[i] != b.w[i]) return (a.w[i] > b.w[i]) ? 1 : -1;
        }
        return 0;
    }

    static void add_mag(const Int320& a, const Int320& b, Int320& r) {
        u128 c = 0;
        for (int i = 0; i < NLIMBS; ++i) {
            u128 s = static_cast<u128>(a.w[i]) + b.w[i] + c;
            r.w[i] = static_cast<u64>(s);
            c = s >> 64;
        }
    }

    // Assumes |a| >= |b|
    static void sub_mag(const Int320& a, const Int320& b, Int320& r) {
        u64 borrow = 0;
        for (int i = 0; i < NLIMBS; ++i) {
            u64 d = a.w[i] - b.w[i];
            u64 b1 = (a.w[i] < b.w[i]) ? 1ULL : 0ULL;
            u64 d2 = d - borrow;
            u64 b2 = (d < borrow) ? 1ULL : 0ULL;
            r.w[i] = d2;
            borrow = b1 | b2;
        }
    }

    Int320 operator+(const Int320& o) const {
        Int320 r;
        if (neg == o.neg) {
            add_mag(*this, o, r);
            r.neg = neg;
        } else {
            int c = cmp_mag(*this, o);
            if (c >= 0) {
                sub_mag(*this, o, r);
                r.neg = neg;
            } else {
                sub_mag(o, *this, r);
                r.neg = o.neg;
            }
        }
        r.normalize();
        return r;
    }

    Int320 operator-(const Int320& o) const {
        return *this + (-o);
    }

    Int320 operator*(const Int320& o) const {
        Int320 r;
        if (is_zero() || o.is_zero()) return r;
        for (int i = 0; i < NLIMBS; ++i) {
            if (w[i] == 0) continue;
            u128 carry = 0;
            for (int j = 0; i + j < NLIMBS; ++j) {
                u128 p = static_cast<u128>(w[i]) * o.w[j] + r.w[i + j] + carry;
                r.w[i + j] = static_cast<u64>(p);
                carry = p >> 64;
            }
        }
        r.neg = (neg != o.neg);
        r.normalize();
        return r;
    }

    static Int320 mul_i128(i128 a, i128 b) {
        return Int320(a) * Int320(b);
    }

    // Divide positive Int320 by u64 d, returning remainder and quotient in-place
    u64 div_rem_u64(u64 d) {
        int top = NLIMBS - 1;
        while (top > 0 && w[top] == 0) --top;
        u128 rem = 0;
        for (int i = top; i >= 0; --i) {
            u128 cur = (rem << 64) | w[i];
            w[i] = static_cast<u64>(cur / d);
            rem = cur % d;
        }
        normalize();
        return static_cast<u64>(rem);
    }

    u64 mod_u64(u64 d) const {
        int top = NLIMBS - 1;
        while (top > 0 && w[top] == 0) --top;
        u128 rem = 0;
        for (int i = top; i >= 0; --i) {
            rem = ((rem << 64) | w[i]) % d;
        }
        return static_cast<u64>(rem);
    }

    // Exact division by u32/u64 when known divisible
    bool try_div_u64(u64 d) {
        if (mod_u64(d) != 0) return false;
        div_rem_u64(d);
        return true;
    }

    // Strip all powers of a small prime p (e.g. 2, 3, 5, 7)
    int strip_small(u64 p) {
        int cnt = 0;
        if (p == 2) {
            while (!is_zero() && (w[0] & 1ULL) == 0) {
                for (int i = 0; i < NLIMBS - 1; ++i) {
                    w[i] = (w[i] >> 1) | (w[i + 1] << 63);
                }
                w[NLIMBS - 1] >>= 1;
                ++cnt;
            }
            return cnt;
        }
        while (!is_zero() && mod_u64(p) == 0) {
            div_rem_u64(p);
            ++cnt;
        }
        return cnt;
    }

    std::string to_dec() const {
        if (is_zero()) return "0";
        Int320 tmp = abs();
        std::string s;
        while (!tmp.is_zero()) {
            u64 rem = tmp.div_rem_u64(1000000000ULL);
            std::string chunk = std::to_string(rem);
            if (!tmp.is_zero()) {
                chunk = std::string(9 - chunk.size(), '0') + chunk;
            }
            std::reverse(chunk.begin(), chunk.end());
            s += chunk;
        }
        if (neg) s.push_back('-');
        std::reverse(s.begin(), s.end());
        return s;
    }
};

// ============================================================================
// Arbitrary-precision BigUInt (used only at startup for E_SM & pairing exponents)
// ============================================================================
struct BigUInt {
    std::vector<u64> limbs; // little-endian

    BigUInt() = default;
    explicit BigUInt(u128 v) {
        if (v > 0) {
            limbs.push_back(static_cast<u64>(v));
            u64 hi = static_cast<u64>(v >> 64);
            if (hi) limbs.push_back(hi);
        }
    }

    void trim() {
        while (!limbs.empty() && limbs.back() == 0) limbs.pop_back();
    }

    bool is_zero() const { return limbs.empty(); }

    int bit_length() const {
        if (limbs.empty()) return 0;
        return static_cast<int>((limbs.size() - 1) * 64 + (64 - __builtin_clzll(limbs.back())));
    }

    bool get_bit(int idx) const {
        size_t limb = static_cast<size_t>(idx >> 6);
        if (limb >= limbs.size()) return false;
        return ((limbs[limb] >> (idx & 63)) & 1ULL) != 0;
    }

    static BigUInt add(const BigUInt& a, const BigUInt& b) {
        BigUInt r;
        size_t n = std::max(a.limbs.size(), b.limbs.size());
        r.limbs.resize(n, 0);
        u128 c = 0;
        for (size_t i = 0; i < n; ++i) {
            u128 av = i < a.limbs.size() ? a.limbs[i] : 0;
            u128 bv = i < b.limbs.size() ? b.limbs[i] : 0;
            u128 s = av + bv + c;
            r.limbs[i] = static_cast<u64>(s);
            c = s >> 64;
        }
        if (c) r.limbs.push_back(static_cast<u64>(c));
        r.trim();
        return r;
    }

    // Assumes a >= b
    static BigUInt sub(const BigUInt& a, const BigUInt& b) {
        BigUInt r;
        r.limbs.resize(a.limbs.size(), 0);
        u64 borrow = 0;
        for (size_t i = 0; i < a.limbs.size(); ++i) {
            u64 av = a.limbs[i];
            u64 bv = i < b.limbs.size() ? b.limbs[i] : 0;
            u64 d = av - bv;
            u64 b1 = (av < bv) ? 1ULL : 0ULL;
            u64 d2 = d - borrow;
            u64 b2 = (d < borrow) ? 1ULL : 0ULL;
            r.limbs[i] = d2;
            borrow = b1 | b2;
        }
        r.trim();
        return r;
    }

    static BigUInt mul(const BigUInt& a, const BigUInt& b) {
        if (a.is_zero() || b.is_zero()) return BigUInt();
        BigUInt r;
        r.limbs.assign(a.limbs.size() + b.limbs.size(), 0);
        for (size_t i = 0; i < a.limbs.size(); ++i) {
            u128 c = 0;
            for (size_t j = 0; j < b.limbs.size(); ++j) {
                u128 p = static_cast<u128>(a.limbs[i]) * b.limbs[j] + r.limbs[i + j] + c;
                r.limbs[i + j] = static_cast<u64>(p);
                c = p >> 64;
            }
            r.limbs[i + b.limbs.size()] += static_cast<u64>(c);
        }
        r.trim();
        return r;
    }

    static BigUInt pow_u32(const BigUInt& base, u32 e) {
        BigUInt res(1);
        BigUInt cur = base;
        while (e > 0) {
            if (e & 1) res = mul(res, cur);
            cur = mul(cur, cur);
            e >>= 1;
        }
        return res;
    }

    // Exact division by u128 divisor (binary long division)
    static BigUInt div_u128(const BigUInt& num, u128 den, u128* rem_out = nullptr) {
        int nb = num.bit_length();
        BigUInt q;
        q.limbs.assign((nb + 63) / 64, 0);
        u128 r = 0;
        for (int bit = nb - 1; bit >= 0; --bit) {
            r = (r << 1) | (num.get_bit(bit) ? 1ULL : 0ULL);
            if (r >= den) {
                r -= den;
                q.limbs[bit >> 6] |= (1ULL << (bit & 63));
            }
        }
        q.trim();
        if (rem_out) *rem_out = r;
        return q;
    }
};

// ============================================================================
// 64-bit & 128-bit Primality & Fast Factorization (for 2LP Cofactoring)
// ============================================================================
inline u64 mul_mod_u64(u64 a, u64 b, u64 m) {
    return static_cast<u64>((static_cast<u128>(a) * b) % m);
}

inline u64 pow_mod_u64(u64 a, u64 e, u64 m) {
    u64 res = 1 % m;
    a %= m;
    while (e > 0) {
        if (e & 1) res = mul_mod_u64(res, a, m);
        a = mul_mod_u64(a, a, m);
        e >>= 1;
    }
    return res;
}

inline u64 gcd_u64(u64 a, u64 b) {
    while (b != 0) {
        u64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

inline u128 gcd_u128(u128 a, u128 b) {
    while (b != 0) {
        u128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

inline bool is_prime_u64(u64 n) {
    if (n < 2) return false;
    static constexpr u64 small_p[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : small_p) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    u64 d = n - 1;
    int s = __builtin_ctzll(d);
    d >>= s;
    // Deterministic bases for all 64-bit integers
    static constexpr u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : bases) {
        if (a % n == 0) continue;
        u64 x = pow_mod_u64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (int r = 1; r < s; ++r) {
            x = mul_mod_u64(x, x, n);
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

inline bool is_prime_u128(u128 n) {
    if (n <= UINT64_MAX) return is_prime_u64(static_cast<u64>(n));
    if ((n & 1) == 0) return false;
    static constexpr u64 small_p[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47};
    for (u64 p : small_p) {
        if (n % p == 0) return false;
    }
    Mont128 mont(n);
    u128 d = n - 1;
    int s = 0;
    while ((d & 1) == 0) {
        d >>= 1;
        ++s;
    }
    const u128 one_m = mont.r_mod;
    const u128 neg1_m = mont.sub_raw(n, one_m);
    static constexpr u64 bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 a : bases) {
        u128 x = mont.pow_mont(mont.to_mont(a), d);
        if (x == one_m || x == neg1_m) continue;
        bool composite = true;
        for (int r = 1; r < s; ++r) {
            x = mont.mul_mont(x, x);
            if (x == neg1_m) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

// Brent-Pollard rho for 64-bit composite n
inline u64 pollard_rho_u64(u64 n, u64 max_iters = 4000) {
    if ((n & 1ULL) == 0) return 2;
    if (n % 3 == 0) return 3;
    for (u64 c = 1; c <= 16; ++c) {
        u64 y = 2, r = 1, q = 1, g = 1, ys = 2, x = 2;
        u64 iters = 0;
        auto f = [&](u64 v) {
            u64 t = mul_mod_u64(v, v, n) + c;
            return (t >= n) ? (t - n) : t;
        };
        while (g == 1 && iters < max_iters) {
            x = y;
            for (u64 i = 0; i < r; ++i) y = f(y);
            u64 k = 0;
            while (k < r && g == 1 && iters < max_iters) {
                ys = y;
                u64 lim = std::min<u64>(64, r - k);
                for (u64 i = 0; i < lim; ++i) {
                    y = f(y);
                    u64 diff = (x > y) ? (x - y) : (y - x);
                    q = mul_mod_u64(q, diff, n);
                    ++iters;
                }
                g = gcd_u64(q, n);
                k += lim;
            }
            r <<= 1;
        }
        if (g == n) {
            do {
                ys = f(ys);
                u64 diff = (x > ys) ? (x - ys) : (ys - x);
                g = gcd_u64(diff, n);
            } while (g == 1);
        }
        if (g > 1 && g < n) return g;
    }
    return 0;
}

// Brent-Pollard rho for 128-bit composite n (< 2^120)
inline u128 pollard_rho_u128(u128 n, u64 max_iters = 6000) {
    if (n <= UINT64_MAX) return pollard_rho_u64(static_cast<u64>(n), max_iters);
    if ((n & 1) == 0) return 2;
    if (n % 3 == 0) return 3;
    Mont128 mont(n);
    for (u64 c_val = 1; c_val <= 12; ++c_val) {
        u128 c_m = mont.to_mont(c_val);
        u128 y = mont.to_mont(2), x = y, ys = y;
        u128 q = mont.r_mod;
        u128 g = 1;
        u64 r = 1, iters = 0;
        auto f = [&](u128 v) { return mont.add_raw(mont.mul_mont(v, v), c_m); };
        while (g == 1 && iters < max_iters) {
            x = y;
            for (u64 i = 0; i < r; ++i) y = f(y);
            u64 k = 0;
            while (k < r && g == 1 && iters < max_iters) {
                ys = y;
                u64 lim = std::min<u64>(64, r - k);
                for (u64 i = 0; i < lim; ++i) {
                    y = f(y);
                    u128 diff = (x > y) ? (x - y) : (y - x);
                    q = mont.mul_mont(q, diff);
                    ++iters;
                }
                g = gcd_u128(q, n);
                k += lim;
            }
            r <<= 1;
        }
        if (g == n) {
            do {
                ys = f(ys);
                u128 diff = (x > ys) ? (x - ys) : (ys - x);
                g = gcd_u128(diff, n);
            } while (g == 1);
        }
        if (g > 1 && g < n) return g;
    }
    return 0;
}

// Fully factor u128 into prime factors <= max_lp; returns false if any factor > max_lp
inline bool factor_smooth_u128(u128 n, u64 max_lp, std::vector<u64>& out, u64 rho_iters = 6000) {
    if (n <= 1) return true;
    std::vector<u128> stk;
    stk.push_back(n);
    while (!stk.empty()) {
        u128 cur = stk.back();
        stk.pop_back();
        if (cur <= 1) continue;
        if (is_prime_u128(cur)) {
            if (cur > max_lp) return false;
            out.push_back(static_cast<u64>(cur));
            continue;
        }
        // Check if it's a perfect square first (common for f_g=2 inert/ramified primes on L_g!)
        // Fast integer sqrt check for <= 128-bit
        if (cur <= static_cast<u128>(UINT64_MAX) * UINT64_MAX) {
            // Newton sqrt
            int bl = bit_length_u128(cur);
            u128 x = static_cast<u128>(1) << ((bl + 1) / 2);
            while (true) {
                u128 nx = (x + cur / x) >> 1;
                if (nx >= x) break;
                x = nx;
            }
            if (x * x == cur) {
                stk.push_back(x);
                stk.push_back(x);
                continue;
            }
        }
        u128 d = pollard_rho_u128(cur, rho_iters);
        if (d == 0 || d == cur) return false;
        stk.push_back(d);
        stk.push_back(cur / d);
    }
    return true;
}

} // namespace bn80
