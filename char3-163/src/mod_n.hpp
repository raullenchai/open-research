#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <array>

// ============================================================================
// 259-bit Prime Field F_n (n = 3^163 + 3^82 + 1) in 5-limb Montgomery form
// R = 2^320. Plenty of headroom (61 bits in top limb) for unreduced row sums!
// ============================================================================
namespace ModN {

struct U320 {
    uint64_t w[5];
};

static constexpr U320 MOD_N = {{ 0x8d81266f6adaebe5ULL, 0xff0fdd30a54ed1dfULL, 0x84f88487f6c97632ULL, 0x1824e66e76a1e71dULL, 0x0000000000000005ULL }};
static constexpr uint64_t N_INV64 = 0x063cc95be102a613ULL;
static constexpr U320 MONT_ONE = {{ 0xf644934d0650aff6ULL, 0x6e60f2a2614abc38ULL, 0xd956362fcce81f4aULL, 0x979b3ddc3cda739dULL, 0x0000000000000002ULL }};
static constexpr U320 MONT_R2 = {{ 0xe3ea95ff6b92ccfdULL, 0x65065950a019fcccULL, 0xf2c2d393bc0f372fULL, 0x8f907e3e7b7d2292ULL, 0x0000000000000003ULL }};
static constexpr U320 W6_STD = {{ 0x69440131ea92759bULL, 0x16455bc4c1711941ULL, 0x84f88487f6c9762fULL, 0x1824e66e76a1e71dULL, 0x0000000000000005ULL }};
static constexpr U320 W6_SQ_STD = {{ 0x69440131ea92759aULL, 0x16455bc4c1711941ULL, 0x84f88487f6c9762fULL, 0x1824e66e76a1e71dULL, 0x0000000000000005ULL }};
static constexpr U320 W6_MONT = {{ 0x6262e10866e681f2ULL, 0xe9ba0de086cc8907ULL, 0x540990142795a886ULL, 0x7b5010b1e4d3d5a4ULL, 0x0000000000000004ULL }};
static constexpr U320 W6_SQ_MONT = {{ 0x6c1e4dbb6095d1fcULL, 0x7b591b3e2581ccceULL, 0x7ab359e45aad893cULL, 0xe3b4d2d5a7f96206ULL, 0x0000000000000001ULL }};
static constexpr U320 M81_MONT = {{ 0x42037386e277e529ULL, 0x132258964f05f138ULL, 0x7879eb594f2df862ULL, 0x1a35aafe41309137ULL, 0x0000000000000001ULL }};
static constexpr U320 ZERO = {{ 0, 0, 0, 0, 0 }};

static inline bool is_zero(const U320 &a) {
    return (a.w[0] | a.w[1] | a.w[2] | a.w[3] | a.w[4]) == 0;
}
static inline bool eq(const U320 &a, const U320 &b) {
    return a.w[0]==b.w[0] && a.w[1]==b.w[1] && a.w[2]==b.w[2] && a.w[3]==b.w[3] && a.w[4]==b.w[4];
}
static inline bool ge_n(const U320 &a) {
    for (int i = 4; i >= 0; --i) {
        if (a.w[i] != MOD_N.w[i]) return a.w[i] > MOD_N.w[i];
    }
    return true;
}

// Raw 320-bit addition (no reduction — safe for sums of up to 2^60 elements < n!)
static inline void add_raw(U320 &acc, const U320 &x) {
    unsigned __int128 c = (unsigned __int128)acc.w[0] + x.w[0];
    acc.w[0] = (uint64_t)c; c >>= 64;
    c += (unsigned __int128)acc.w[1] + x.w[1];
    acc.w[1] = (uint64_t)c; c >>= 64;
    c += (unsigned __int128)acc.w[2] + x.w[2];
    acc.w[2] = (uint64_t)c; c >>= 64;
    c += (unsigned __int128)acc.w[3] + x.w[3];
    acc.w[3] = (uint64_t)c; c >>= 64;
    acc.w[4] += x.w[4] + (uint64_t)c;
}

static inline void sub_n_inplace(U320 &a) {
    unsigned __int128 b = 0;
    for (int i = 0; i < 5; ++i) {
        unsigned __int128 sub = (unsigned __int128)MOD_N.w[i] + b;
        b = (a.w[i] < sub) ? 1 : 0;
        a.w[i] = (uint64_t)((unsigned __int128)a.w[i] - sub);
    }
}

static inline U320 add(const U320 &a, const U320 &b) {
    U320 r = a;
    add_raw(r, b);
    if (ge_n(r)) sub_n_inplace(r);
    return r;
}

static inline U320 sub(const U320 &a, const U320 &b) {
    U320 r;
    unsigned __int128 borrow = 0;
    for (int i = 0; i < 5; ++i) {
        unsigned __int128 s = (unsigned __int128)b.w[i] + borrow;
        borrow = (a.w[i] < s) ? 1 : 0;
        r.w[i] = (uint64_t)((unsigned __int128)a.w[i] - s);
    }
    if (borrow) add_raw(r, MOD_N);
    return r;
}

static inline U320 neg(const U320 &a) {
    return is_zero(a) ? ZERO : sub(MOD_N, a);
}

// CIOS 5-limb Montgomery multiplication: returns a * b * R^{-1} mod n.
// Valid for ANY a < 2^319 and b < n!
static inline U320 mont_mul(const U320 &a, const U320 &b) {
    uint64_t t[6] = {0, 0, 0, 0, 0, 0};
    for (int i = 0; i < 5; ++i) {
        unsigned __int128 c = 0;
        uint64_t bi = b.w[i];
        for (int j = 0; j < 5; ++j) {
            c += (unsigned __int128)a.w[j] * bi + t[j];
            t[j] = (uint64_t)c;
            c >>= 64;
        }
        uint64_t t5_new = t[5] + (uint64_t)c;
        uint64_t m = t[0] * N_INV64;
        c = (unsigned __int128)t[0] + (unsigned __int128)m * MOD_N.w[0];
        c >>= 64;
        for (int j = 1; j < 5; ++j) {
            c += (unsigned __int128)t[j] + (unsigned __int128)m * MOD_N.w[j];
            t[j - 1] = (uint64_t)c;
            c >>= 64;
        }
        c += t5_new;
        t[4] = (uint64_t)c;
        t[5] = (uint64_t)(c >> 64);
    }
    U320 r = {{ t[0], t[1], t[2], t[3], t[4] }};
    if (t[5] || ge_n(r)) sub_n_inplace(r);
    return r;
}

// Fast modular reduction of an unreduced sum s < 2^318 (e.g. sum of <= 10^4 elements < n):
// Uses single Montgomery multiply by MONT_ONE (keeps Montgomery form if s was sum of Mont elems!).
static inline U320 reduce_mont_sum(const U320 &s) {
    return mont_mul(s, MONT_ONE);
}

// Multiply unreduced sum by small uint64_t k (e.g., k = 81): still < 2^318!
static inline U320 mul_small_raw(const U320 &a, uint64_t k) {
    U320 r;
    unsigned __int128 c = 0;
    for (int i = 0; i < 5; ++i) {
        c += (unsigned __int128)a.w[i] * k;
        r.w[i] = (uint64_t)c;
        c >>= 64;
    }
    return r;
}

static inline U320 to_mont(const U320 &a) { return mont_mul(a, MONT_R2); }
static inline U320 from_mont(const U320 &a) {
    static constexpr U320 ONE = {{ 1, 0, 0, 0, 0 }};
    return mont_mul(a, ONE);
}
static inline U320 from_u64_mont(uint64_t v) {
    U320 a = {{ v, 0, 0, 0, 0 }};
    return to_mont(a);
}

static inline U320 mont_pow(U320 base, const U320 &exp) {
    U320 res = MONT_ONE;
    for (int i = 0; i < 5; ++i) {
        uint64_t e = exp.w[i];
        int bits = (i == 4) ? 64 : 64;
        for (int b = 0; b < bits; ++b) {
            if (e & 1ULL) res = mont_mul(res, base);
            base = mont_mul(base, base);
            e >>= 1;
        }
    }
    return res;
}

static inline U320 mont_inv(const U320 &a) {
    // a^{n - 2} mod n
    U320 nm2 = MOD_N;
    nm2.w[0] -= 2; // safe since MOD_N.w[0] ends in 0xe5 >= 2
    return mont_pow(a, nm2);
}

static void print_hex(const char *label, const U320 &a_std) {
    printf("%s = 0x%llx%016llx%016llx%016llx%016llx\n", label,
           (unsigned long long)a_std.w[4], (unsigned long long)a_std.w[3],
           (unsigned long long)a_std.w[2], (unsigned long long)a_std.w[1],
           (unsigned long long)a_std.w[0]);
}

} // namespace ModN
