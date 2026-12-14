#pragma once

#include "int_wide.hpp"
#include <array>
#include <cmath>
#include <cstdint>

namespace bn80 {

using K6i64  = std::array<i64, 6>;
using K6i128 = std::array<i128, 6>;
using K6u64  = std::array<u64, 6>;
using K6u128 = std::array<u128, 6>;
using K6i320 = std::array<Int320, 6>;

// Index-1 tensor Z-basis B_6 = [1, eta, eta^2, phi, phi*eta, phi*eta^2]
// phi^2 = phi + 1, eta^3 = -eta^2 + 2*eta + 1
inline constexpr K6i64 TAU0_K6 = {-3, 0, 0, 1, 0, 0};
inline constexpr K6i64 PHI_K6  = {0, 0, 0, 1, 0, 0};

// Unimodular canonical-embedding LLL basis of O_{K_{6,35}^+}
inline constexpr std::array<K6i64, 6> OK6_LLL = {{
    { 1,  0,  0,  0,  0,  0},
    { 0,  0,  0,  1,  0,  0},
    {-1,  1,  1,  0,  0,  0},
    { 0,  1,  0,  0,  0,  0},
    { 0,  0,  0, -1,  1,  1},
    { 0, -1,  0,  0,  1,  0},
}};

// 61-bit K_{6,35}^+-inert prime for O(1) projective unit + C_12 deduplication
// Q_HASH % 5 == 3, Q_HASH % 7 == 5 => O_{K_6}/(Q_HASH) = F_{Q_HASH^6}
inline constexpr u64 Q_HASH = 2305843009213693723ULL;

// ============================================================================
// Exact K3 & K6 arithmetic in i128
// ============================================================================
inline std::array<i128, 3> k3_mul_i128(const std::array<i128, 3>& a, const std::array<i128, 3>& b) {
    i128 c0 = a[0] * b[0];
    i128 c1 = a[0] * b[1] + a[1] * b[0];
    i128 c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0];
    i128 c3 = a[1] * b[2] + a[2] * b[1];
    i128 c4 = a[2] * b[2];
    return {c0 + c3 - c4, c1 + 2 * c3 - c4, c2 - c3 + 3 * c4};
}

inline K6i128 k6_add(const K6i128& a, const K6i128& b) {
    return {a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3], a[4]+b[4], a[5]+b[5]};
}

inline K6i128 k6_sub(const K6i128& a, const K6i128& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2], a[3]-b[3], a[4]-b[4], a[5]-b[5]};
}

inline K6i128 k6_scale(const K6i128& a, i128 s) {
    return {a[0]*s, a[1]*s, a[2]*s, a[3]*s, a[4]*s, a[5]*s};
}

inline K6i128 k6_mul(const K6i128& a, const K6i128& b) {
    std::array<i128, 3> ua = {a[0], a[1], a[2]}, va = {a[3], a[4], a[5]};
    std::array<i128, 3> ub = {b[0], b[1], b[2]}, vb = {b[3], b[4], b[5]};
    auto uu = k3_mul_i128(ua, ub);
    auto vv = k3_mul_i128(va, vb);
    auto uv = k3_mul_i128(ua, vb);
    auto vu = k3_mul_i128(va, ub);
    return {
        uu[0] + vv[0], uu[1] + vv[1], uu[2] + vv[2],
        uv[0] + vu[0] + vv[0], uv[1] + vu[1] + vv[1], uv[2] + vu[2] + vv[2]
    };
}

inline K6i128 to_k6i128(const K6i64& a) {
    return {a[0], a[1], a[2], a[3], a[4], a[5]};
}

// ============================================================================
// Exact K3 & K6 arithmetic in Int320 (overflow-free fallback for large coords)
// ============================================================================
inline std::array<Int320, 3> k3_mul_320(const std::array<Int320, 3>& a, const std::array<Int320, 3>& b) {
    Int320 c0 = a[0] * b[0];
    Int320 c1 = a[0] * b[1] + a[1] * b[0];
    Int320 c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0];
    Int320 c3 = a[1] * b[2] + a[2] * b[1];
    Int320 c4 = a[2] * b[2];
    Int320 two(2), three(3);
    return {c0 + c3 - c4, c1 + two * c3 - c4, c2 - c3 + three * c4};
}

inline K6i320 k6_add_320(const K6i320& a, const K6i320& b) {
    return {a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3], a[4]+b[4], a[5]+b[5]};
}

inline K6i320 k6_mul_320(const K6i320& a, const K6i320& b) {
    std::array<Int320, 3> ua = {a[0], a[1], a[2]}, va = {a[3], a[4], a[5]};
    std::array<Int320, 3> ub = {b[0], b[1], b[2]}, vb = {b[3], b[4], b[5]};
    auto uu = k3_mul_320(ua, ub);
    auto vv = k3_mul_320(va, vb);
    auto uv = k3_mul_320(ua, vb);
    auto vu = k3_mul_320(va, ub);
    return {
        uu[0] + vv[0], uu[1] + vv[1], uu[2] + vv[2],
        uv[0] + vu[0] + vv[0], uv[1] + vu[1] + vv[1], uv[2] + vu[2] + vv[2]
    };
}

inline K6i320 k6_scale_320(const K6i320& a, i64 s) {
    Int320 sv(s);
    return {a[0]*sv, a[1]*sv, a[2]*sv, a[3]*sv, a[4]*sv, a[5]*sv};
}

// ============================================================================
// Exact 2-step Tower Norm N_{K_6/Q}(z) in Int320
// Step 1: y = N_{K_6/K_3}(u + phi*v) = u^2 + u*v - v^2
// Step 2: N_{K_3/Q}(y) via closed-form 3x3 determinant
// ============================================================================
inline Int320 norm_k3_int320(const Int320& y0, const Int320& y1, const Int320& y2) {
    Int320 y0_p_2y2 = y0 + y2 + y2;
    Int320 y0_m_y1_p_3y2 = y0 - y1 + y2 + y2 + y2;
    Int320 two_y1_m_y2 = y1 + y1 - y2;
    Int320 y1_m_y2 = y1 - y2;

    Int320 t1 = y0 * (y0_p_2y2 * y0_m_y1_p_3y2 - two_y1_m_y2 * y1_m_y2);
    Int320 t2 = y2 * (y1 * y0_m_y1_p_3y2 - two_y1_m_y2 * y2);
    Int320 t3 = y1_m_y2 * (y1 * y1_m_y2 - y0_p_2y2 * y2);
    return t1 - t2 + t3;
}

inline Int320 norm_k6_int320(const K6i128& z) {
    // Check if z fits safely in 60-bit signed for fast i128 step 1
    i128 lim = static_cast<i128>(1) << 58;
    bool fast = true;
    for (int i = 0; i < 6; ++i) {
        if (z[i] > lim || z[i] < -lim) { fast = false; break; }
    }
    if (fast) {
        std::array<i128, 3> u = {z[0], z[1], z[2]};
        std::array<i128, 3> v = {z[3], z[4], z[5]};
        auto u2 = k3_mul_i128(u, u);
        auto uv = k3_mul_i128(u, v);
        auto v2 = k3_mul_i128(v, v);
        Int320 y0(u2[0] + uv[0] - v2[0]);
        Int320 y1(u2[1] + uv[1] - v2[1]);
        Int320 y2(u2[2] + uv[2] - v2[2]);
        return norm_k3_int320(y0, y1, y2);
    }
    std::array<Int320, 3> u = {Int320(z[0]), Int320(z[1]), Int320(z[2])};
    std::array<Int320, 3> v = {Int320(z[3]), Int320(z[4]), Int320(z[5])};
    auto u2 = k3_mul_320(u, u);
    auto uv = k3_mul_320(u, v);
    auto v2 = k3_mul_320(v, v);
    return norm_k3_int320(u2[0] + uv[0] - v2[0], u2[1] + uv[1] - v2[1], u2[2] + uv[2] - v2[2]);
}

inline Int320 norm_k6_int320(const K6i320& z) {
    std::array<Int320, 3> u = {z[0], z[1], z[2]};
    std::array<Int320, 3> v = {z[3], z[4], z[5]};
    auto u2 = k3_mul_320(u, u);
    auto uv = k3_mul_320(u, v);
    auto v2 = k3_mul_320(v, v);
    return norm_k3_int320(u2[0] + uv[0] - v2[0], u2[1] + uv[1] - v2[1], u2[2] + uv[2] - v2[2]);
}

// ============================================================================
// Coupled STNFS Norms |N_g(a0, a1)| and |N_f(a0, a1)|
// Supports both Special48 (g = X^2 - u*tau0, f = P_BN(X^2/tau0)*tau0^4)
// and Eisenstein Conj24 (g = c1*X^2 - c0*tau0, f = X^4 + tau0*X^2 + tau0^2)
// ============================================================================
inline K6i128 res_g_k6(const K6i64& a0, const K6i64& a1, i64 u_seed) {
    K6i128 A0 = to_k6i128(a0), A1 = to_k6i128(a1);
    K6i128 a0_2 = k6_mul(A0, A0);
    K6i128 a1_2 = k6_mul(A1, A1);
    K6i128 utau = k6_scale(to_k6i128(TAU0_K6), static_cast<i128>(u_seed));
    return k6_sub(a0_2, k6_mul(utau, a1_2));
}

inline Int320 norm_g_int320(const K6i64& a0, const K6i64& a1, i64 g_c1, i64 g_c0) {
    i64 mx = 0;
    for (int i = 0; i < 6; ++i) {
        mx = std::max(mx, std::abs(a0[i]));
        mx = std::max(mx, std::abs(a1[i]));
    }
    i64 max_c = std::max(std::abs(g_c1), std::abs(g_c0));
    // Fast i128 path if max_c * mx^2 < 2^100
    if (mx <= (1LL << 30) && max_c <= (1LL << 35)) {
        K6i128 A0 = to_k6i128(a0), A1 = to_k6i128(a1);
        K6i128 a0_2 = k6_mul(A0, A0);
        K6i128 a1_2 = k6_mul(A1, A1);
        K6i128 t0 = (g_c1 == 1) ? a0_2 : k6_scale(a0_2, static_cast<i128>(g_c1));
        K6i128 c0tau = k6_scale(to_k6i128(TAU0_K6), static_cast<i128>(g_c0));
        return norm_k6_int320(k6_sub(t0, k6_mul(c0tau, a1_2))).abs();
    }
    K6i320 A0, A1, T1;
    for (int i = 0; i < 6; ++i) {
        A0[i] = Int320(a0[i]);
        A1[i] = Int320(a1[i]);
        T1[i] = Int320(TAU0_K6[i]);
    }
    K6i320 a0_2 = k6_mul_320(A0, A0);
    K6i320 a1_2 = k6_mul_320(A1, A1);
    K6i320 t0 = k6_scale_320(a0_2, g_c1);
    K6i320 t1 = k6_mul_320(k6_scale_320(T1, g_c0), a1_2);
    K6i320 diff;
    for (int i = 0; i < 6; ++i) diff[i] = t0[i] - t1[i];
    return norm_k6_int320(diff).abs();
}

// Backward-compatible overload for Special48 (g_c1 = 1, g_c0 = u_seed)
inline Int320 norm_g_int320(const K6i64& a0, const K6i64& a1, i64 u_seed) {
    return norm_g_int320(a0, a1, 1, u_seed);
}

inline Int320 norm_f_conj24_int320(const K6i64& a0, const K6i64& a1) {
    // Res_X(a0 + a1*X, X^4 + tau0*X^2 + tau0^2) = a0^4 + tau0*a0^2*a1^2 + tau0^2*a1^4
    // = x^2 + x*y + y^2 where x = a0^2, y = tau0 * a1^2
    i64 mx = 0;
    for (int i = 0; i < 6; ++i) {
        mx = std::max(mx, std::abs(a0[i]));
        mx = std::max(mx, std::abs(a1[i]));
    }
    if (mx <= (1LL << 22)) {
        K6i128 A0 = to_k6i128(a0), A1 = to_k6i128(a1);
        K6i128 t1 = to_k6i128(TAU0_K6);
        K6i128 x = k6_mul(A0, A0);
        K6i128 y = k6_mul(t1, k6_mul(A1, A1));
        K6i128 x2 = k6_mul(x, x);
        K6i128 xy = k6_mul(x, y);
        K6i128 y2 = k6_mul(y, y);
        return norm_k6_int320(k6_add(k6_add(x2, xy), y2)).abs();
    }
    K6i320 A0, A1, T1;
    for (int i = 0; i < 6; ++i) {
        A0[i] = Int320(a0[i]);
        A1[i] = Int320(a1[i]);
        T1[i] = Int320(TAU0_K6[i]);
    }
    K6i320 x = k6_mul_320(A0, A0);
    K6i320 y = k6_mul_320(T1, k6_mul_320(A1, A1));
    K6i320 x2 = k6_mul_320(x, x);
    K6i320 xy = k6_mul_320(x, y);
    K6i320 y2 = k6_mul_320(y, y);
    return norm_k6_int320(k6_add_320(k6_add_320(x2, xy), y2)).abs();
}

inline Int320 norm_f_int320(const K6i64& a0, const K6i64& a1) {
    i64 mx = 0;
    for (int i = 0; i < 6; ++i) {
        mx = std::max(mx, std::abs(a0[i]));
        mx = std::max(mx, std::abs(a1[i]));
    }
    if (mx <= 2048) {
        K6i128 A0 = to_k6i128(a0), A1 = to_k6i128(a1);
        K6i128 t1 = to_k6i128(TAU0_K6);
        K6i128 x = k6_mul(A0, A0);            // a0^2
        K6i128 y = k6_mul(t1, k6_mul(A1, A1)); // tau0 * a1^2
        // f_hom(x, y) = 36 x^4 + 36 x^3 y + 24 x^2 y^2 + 6 x y^3 + y^4
        //             = (((36 x + 36 y) x + 24 y^2) x + 6 y^3) x + y^4
        K6i128 y2 = k6_mul(y, y);
        K6i128 y3 = k6_mul(y2, y);
        K6i128 y4 = k6_mul(y2, y2);
        K6i128 acc = k6_add(k6_scale(x, 36), k6_scale(y, 36));
        acc = k6_add(k6_mul(acc, x), k6_scale(y2, 24));
        acc = k6_add(k6_mul(acc, x), k6_scale(y3, 6));
        acc = k6_add(k6_mul(acc, x), y4);
        return norm_k6_int320(acc).abs();
    }
    // Overflow-free Int320 path for large coordinates
    K6i320 A0, A1, T1;
    for (int i = 0; i < 6; ++i) {
        A0[i] = Int320(a0[i]);
        A1[i] = Int320(a1[i]);
        T1[i] = Int320(TAU0_K6[i]);
    }
    K6i320 x = k6_mul_320(A0, A0);
    K6i320 y = k6_mul_320(T1, k6_mul_320(A1, A1));
    K6i320 y2 = k6_mul_320(y, y);
    K6i320 y3 = k6_mul_320(y2, y);
    K6i320 y4 = k6_mul_320(y2, y2);
    K6i320 acc = k6_add_320(k6_scale_320(x, 36), k6_scale_320(y, 36));
    acc = k6_add_320(k6_mul_320(acc, x), k6_scale_320(y2, 24));
    acc = k6_add_320(k6_mul_320(acc, x), k6_scale_320(y3, 6));
    acc = k6_add_320(k6_mul_320(acc, x), y4);
    return norm_k6_int320(acc).abs();
}

// ============================================================================
// Dynamic Gamma_12 action on K_6 (modular & integer)
// ============================================================================
inline K6u64 gamma12_k6_mod_u64(const K6u64& a, bool eta_case_a, u64 mod) {
    auto red = [mod](i128 v) -> u64 {
        i128 r = v % static_cast<i128>(mod);
        if (r < 0) r += static_cast<i128>(mod);
        return static_cast<u64>(r);
    };
    auto s3 = [&](u64 w0, u64 w1, u64 w2) -> std::array<i128, 3> {
        i128 a0 = w0, a1 = w1, a2 = w2;
        if (eta_case_a) {
            return {a0 - 2 * a1 + 3 * a2, -a2, a1 - a2};
        } else {
            return {a0 + a1 + 2 * a2, -a1 + a2, -a1};
        }
    };
    auto su = s3(a[0], a[1], a[2]);
    auto sv = s3(a[3], a[4], a[5]);
    return {
        red(su[0] + sv[0]), red(su[1] + sv[1]), red(su[2] + sv[2]),
        red(-sv[0]), red(-sv[1]), red(-sv[2])
    };
}

inline K6u64 k6_mul_mod_u64(const K6u64& a, const K6u64& b, u64 mod) {
    auto k3m = [mod](const u64* x, const u64* y) -> std::array<u64, 3> {
        u128 c0 = static_cast<u128>(x[0]) * y[0] % mod;
        u128 c1 = (static_cast<u128>(x[0]) * y[1] + static_cast<u128>(x[1]) * y[0]) % mod;
        u128 c2 = (static_cast<u128>(x[0]) * y[2] + static_cast<u128>(x[1]) * y[1] + static_cast<u128>(x[2]) * y[0]) % mod;
        u128 c3 = (static_cast<u128>(x[1]) * y[2] + static_cast<u128>(x[2]) * y[1]) % mod;
        u128 c4 = static_cast<u128>(x[2]) * y[2] % mod;
        u64 r0 = static_cast<u64>((c0 + c3 + mod - c4) % mod);
        u64 r1 = static_cast<u64>((c1 + 2 * c3 + mod - c4) % mod);
        u64 r2 = static_cast<u64>((c2 + 3 * c4 + mod - c3) % mod);
        return {r0, r1, r2};
    };
    auto uu = k3m(&a[0], &b[0]);
    auto vv = k3m(&a[3], &b[3]);
    auto uv = k3m(&a[0], &b[3]);
    auto vu = k3m(&a[3], &b[0]);
    return {
        (uu[0] + vv[0]) % mod, (uu[1] + vv[1]) % mod, (uu[2] + vv[2]) % mod,
        (uv[0] + vu[0] + vv[0]) % mod, (uv[1] + vu[1] + vv[1]) % mod, (uv[2] + vu[2] + vv[2]) % mod
    };
}

// Invert element in O_{K_6}/(q) = F_{q^6} (for inert prime q = Q_HASH) via 6x6 Gauss mod q
inline bool k6_inv_mod_u64(const K6u64& a, u64 mod, K6u64& inv_out) {
    u64 M[6][7] = {};
    for (int j = 0; j < 6; ++j) {
        K6u64 ej = {0, 0, 0, 0, 0, 0};
        ej[j] = 1;
        K6u64 col = k6_mul_mod_u64(a, ej, mod);
        for (int i = 0; i < 6; ++i) M[i][j] = col[i];
    }
    M[0][6] = 1;
    for (int col = 0; col < 6; ++col) {
        int piv = -1;
        for (int row = col; row < 6; ++row) {
            if (M[row][col] != 0) { piv = row; break; }
        }
        if (piv == -1) return false;
        if (piv != col) {
            for (int k = col; k < 7; ++k) std::swap(M[col][k], M[piv][k]);
        }
        u64 inv_p = pow_mod_u64(M[col][col], mod - 2, mod);
        for (int k = col; k < 7; ++k) M[col][k] = mul_mod_u64(M[col][k], inv_p, mod);
        for (int row = 0; row < 6; ++row) {
            if (row != col && M[row][col] != 0) {
                u64 f = M[row][col];
                for (int k = col; k < 7; ++k) {
                    u64 sub = mul_mod_u64(f, M[col][k], mod);
                    M[row][k] = (M[row][k] >= sub) ? (M[row][k] - sub) : (M[row][k] + mod - sub);
                }
            }
        }
    }
    for (int i = 0; i < 6; ++i) inv_out[i] = M[i][6];
    return true;
}

// ============================================================================
// O(1) Projective Unit + Subfield-Content + C_12 Deduplication Key (Q_HASH)
// Uses exact Gamma_12^{elem}(a0, a1) = (Gamma_12(a0), s_{P,1}*phi*Gamma_12(a1))
// Returns false if a1 == 0 mod Q_HASH or orbit size < 12 (subfield degenerate)
// ============================================================================
struct ProjKey {
    K6u64 v = {0, 0, 0, 0, 0, 0};
    bool operator==(const ProjKey& o) const { return v == o.v; }
    bool operator<(const ProjKey& o) const { return v < o.v; }
};

struct ProjKeyHash {
    size_t operator()(const ProjKey& k) const {
        u64 h = 1469598103934665603ULL;
        for (int i = 0; i < 6; ++i) {
            h ^= k.v[i];
            h *= 1099511628211ULL;
        }
        return static_cast<size_t>(h);
    }
};

inline bool compute_projective_c12_key(
    const K6i64& a0_in, const K6i64& a1_in,
    bool eta_case_a, int s_p1,
    ProjKey& key_out, int* orbit_size_out = nullptr
) {
    auto red = [](i64 x) -> u64 {
        i64 r = x % static_cast<i64>(Q_HASH);
        return static_cast<u64>(r < 0 ? r + static_cast<i64>(Q_HASH) : r);
    };
    K6u64 a0, a1;
    for (int i = 0; i < 6; ++i) {
        a0[i] = red(a0_in[i]);
        a1[i] = red(a1_in[i]);
    }
    K6u64 inv_a1;
    if (!k6_inv_mod_u64(a1, Q_HASH, inv_a1)) {
        if (orbit_size_out) *orbit_size_out = 0;
        return false;
    }
    K6u64 r0 = k6_mul_mod_u64(a0, inv_a1, Q_HASH);
    // Note: if a0/a1 = r, then Gamma_12(a0) / (s_p1*phi*Gamma_12(a1))
    //      = s_p1 * phi^{-1} * Gamma_12(r) = s_p1 * (phi - 1) * Gamma_12(r) !
    K6u64 sp_phi_inv = {
        static_cast<u64>(s_p1 == 1 ? Q_HASH - 1 : 1), 0, 0,
        static_cast<u64>(s_p1 == 1 ? 1 : Q_HASH - 1), 0, 0
    };

    K6u64 orb[12];
    K6u64 cur = r0;
    K6u64 best = r0;
    int unique_cnt = 0;
    for (int j = 0; j < 12; ++j) {
        bool dup = false;
        for (int k = 0; k < j; ++k) {
            if (orb[k] == cur) { dup = true; break; }
        }
        if (!dup) ++unique_cnt;
        orb[j] = cur;
        if (cur < best) best = cur;
        cur = k6_mul_mod_u64(sp_phi_inv, gamma12_k6_mod_u64(cur, eta_case_a, Q_HASH), Q_HASH);
    }
    if (orbit_size_out) *orbit_size_out = unique_cnt;
    if (unique_cnt < 12) return false;
    key_out.v = best;
    return true;
}

// ============================================================================
// Canonical real embeddings of K_{6,35}^+ (6 embeddings: 2 for phi x 3 for eta)
// ============================================================================
struct K6Embeddings {
    double phi_emb[6];
    double eta_emb[6];
    double basis_val[6][6]; // basis_val[emb][coord]
    double tau_abs[6];      // 3 - phi_emb[emb] > 0

    K6Embeddings() {
        const double phis[2] = {0.5 * (1.0 + std::sqrt(5.0)), 0.5 * (1.0 - std::sqrt(5.0))};
        const double pi = 3.14159265358979323846264338327950288;
        const double etas[3] = {
            2.0 * std::cos(2.0 * pi / 7.0),
            2.0 * std::cos(4.0 * pi / 7.0),
            2.0 * std::cos(6.0 * pi / 7.0)
        };
        int idx = 0;
        for (int p = 0; p < 2; ++p) {
            for (int e = 0; e < 3; ++e) {
                phi_emb[idx] = phis[p];
                eta_emb[idx] = etas[e];
                tau_abs[idx] = 3.0 - phis[p];
                double ep = etas[e];
                double ph = phis[p];
                basis_val[idx][0] = 1.0;
                basis_val[idx][1] = ep;
                basis_val[idx][2] = ep * ep;
                basis_val[idx][3] = ph;
                basis_val[idx][4] = ph * ep;
                basis_val[idx][5] = ph * ep * ep;
                ++idx;
            }
        }
    }
};

} // namespace bn80
