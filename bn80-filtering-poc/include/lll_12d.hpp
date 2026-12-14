#pragma once

#include "int_wide.hpp"
#include "k635_ring.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace bn80 {

using Vec12i128 = std::array<i128, 12>;
using Vec12i64  = std::array<i64, 12>;
using Basis12   = std::array<Vec12i128, 12>;

// ============================================================================
// Tau-Weighted Canonical Embedding Matrix (12x12 double) for K_{6,35}^+^2
// ============================================================================
struct Embedding12D {
    double M[12][12]{}; // M[emb_dim][coord]

    // w0_scale scales a0 coordinates, w1_scale scales a1 * sqrt(3 - phi_k)
    // Default for sq-f sieving: skew s = 0.75 => w0_scale = sqrt(0.75), w1_scale = 1/sqrt(0.75)
    explicit Embedding12D(double w0_scale = std::sqrt(0.75), double w1_scale = 1.0 / std::sqrt(0.75)) {
        K6Embeddings ke;
        for (int k = 0; k < 6; ++k) {
            double w0 = w0_scale;
            double w1 = w1_scale * std::sqrt(ke.tau_abs[k]);
            for (int i = 0; i < 6; ++i) {
                M[k][i] = w0 * ke.basis_val[k][i];
                M[k + 6][i + 6] = w1 * ke.basis_val[k][i];
            }
        }
    }

    inline std::array<double, 12> embed(const Vec12i128& v) const {
        std::array<double, 12> out{};
        double vd[12];
        for (int i = 0; i < 12; ++i) vd[i] = static_cast<double>(v[i]);
        for (int k = 0; k < 6; ++k) {
            double s0 = 0.0, s1 = 0.0;
            for (int i = 0; i < 6; ++i) {
                s0 += M[k][i] * vd[i];
                s1 += M[k + 6][i + 6] * vd[i + 6];
            }
            out[k] = s0;
            out[k + 6] = s1;
        }
        return out;
    }

    inline double norm2(const Vec12i128& v) const {
        auto e = embed(v);
        double s = 0.0;
        for (int i = 0; i < 12; ++i) s += e[i] * e[i];
        return s;
    }
};

// ============================================================================
// Exact-Update 12D LLL Reduction (delta = 0.99) under Embedding12D
// Supports both small (sq-f) and large (80-bit p Phase-B) i128 lattices
// ============================================================================
inline void lll_reduce_12d(Basis12& B, const Embedding12D& emb, double delta = 0.99, int max_loops = 4000) {
    constexpr int D = 12;
    std::array<std::array<double, D>, D> E{};
    std::array<std::array<double, D>, D> Bstar{};
    double mu[D][D]{};
    double Bnorm[D]{};

    auto dot = [](const std::array<double, D>& a, const std::array<double, D>& b) -> double {
        double s = 0.0;
        for (int i = 0; i < D; ++i) s += a[i] * b[i];
        return s;
    };

    auto recompute_gs = [&](int from) {
        for (int i = from; i < D; ++i) {
            E[i] = emb.embed(B[i]);
            Bstar[i] = E[i];
            for (int j = 0; j < i; ++j) {
                if (Bnorm[j] > 1e-300) {
                    mu[i][j] = dot(E[i], Bstar[j]) / Bnorm[j];
                    for (int c = 0; c < D; ++c) Bstar[i][c] -= mu[i][j] * Bstar[j][c];
                } else {
                    mu[i][j] = 0.0;
                }
            }
            Bnorm[i] = dot(Bstar[i], Bstar[i]);
        }
    };

    recompute_gs(0);

    int k = 1;
    int loops = 0;
    while (k < D && loops < max_loops) {
        ++loops;
        // Iterative size reduction for numerical stability even on 80-bit lattices
        for (int pass = 0; pass < 6; ++pass) {
            bool changed = false;
            for (int j = k - 1; j >= 0; --j) {
                if (std::fabs(mu[k][j]) > 0.500001) {
                    double qd = std::llround(mu[k][j]);
                    // Guard against huge double overflow into i64
                    i128 q = 0;
                    if (std::fabs(qd) < 4e18) {
                        q = static_cast<i128>(static_cast<i64>(qd));
                    } else {
                        q = static_cast<i128>(std::round(mu[k][j]));
                    }
                    if (q != 0) {
                        for (int c = 0; c < D; ++c) B[k][c] -= q * B[j][c];
                        changed = true;
                        for (int l = 0; l < j; ++l) mu[k][l] -= static_cast<double>(q) * mu[j][l];
                        mu[k][j] -= static_cast<double>(q);
                    }
                }
            }
            if (!changed) break;
            recompute_gs(k);
        }

        // Lovasz condition
        if (Bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * Bnorm[k - 1]) {
            ++k;
        } else {
            std::swap(B[k], B[k - 1]);
            recompute_gs(k - 1);
            k = std::max(k - 1, 1);
        }
    }

    // Final sort by embedded Euclidean norm (so b_0..b_11 are shortest first)
    std::sort(B.begin(), B.end(), [&](const Vec12i128& a, const Vec12i128& b) {
        return emb.norm2(a) < emb.norm2(b);
    });
}

// ============================================================================
// Build & LLL-reduce 12D special-q lattice Lambda_Q for f_K=1 ideal Q=(q, phi-w, eta-e, X-rX)
// ============================================================================
inline std::array<Vec12i64, 12> build_special_q_lattice_12d(
    u64 q, u64 w_q, u64 e_q, u64 r_X,
    double w0_scale = std::sqrt(0.75), double w1_scale = 1.0 / std::sqrt(0.75)
) {
    u64 v[6];
    v[0] = 1 % q;
    v[1] = e_q % q;
    v[2] = mul_mod_u64(e_q, e_q, q);
    v[3] = w_q % q;
    v[4] = mul_mod_u64(w_q, e_q, q);
    v[5] = mul_mod_u64(w_q, v[2], q);

    auto neg_mod = [q](u64 x) -> i128 {
        u64 r = (x == 0) ? 0 : (q - x);
        // Center in (-q/2, q/2] for cleaner initial basis
        if (r > q / 2) return static_cast<i128>(r) - static_cast<i128>(q);
        return static_cast<i128>(r);
    };

    Basis12 B{};
    // Row 0: (q, 0, ..., 0)
    B[0][0] = static_cast<i128>(q);
    // Rows 1..5: (-v[i], 0, ..., 1 at i, ...)
    for (int i = 1; i < 6; ++i) {
        B[i][0] = neg_mod(v[i]);
        B[i][i] = 1;
    }
    // Rows 6..11: (-(v[i]*r_X mod q), ..., 1 at 6+i, ...)
    for (int i = 0; i < 6; ++i) {
        B[6 + i][0] = neg_mod(mul_mod_u64(v[i], r_X, q));
        B[6 + i][6 + i] = 1;
    }

    Embedding12D emb(w0_scale, w1_scale);
    lll_reduce_12d(B, emb, 0.99);

    std::array<Vec12i64, 12> out{};
    for (int i = 0; i < 12; ++i) {
        for (int j = 0; j < 12; ++j) {
            out[i][j] = static_cast<i64>(B[i][j]);
        }
    }
    return out;
}

// Build q=1 unimodular LLL basis of O_{K_6}^2 under tau-weighted embedding
inline std::array<Vec12i64, 12> build_q1_lattice_12d(
    double w0_scale = std::sqrt(0.75), double w1_scale = 1.0 / std::sqrt(0.75)
) {
    Basis12 B{};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            B[i][j] = OK6_LLL[i][j];
            B[6 + i][6 + j] = OK6_LLL[i][j];
        }
    }
    Embedding12D emb(w0_scale, w1_scale);
    lll_reduce_12d(B, emb, 0.99);

    std::array<Vec12i64, 12> out{};
    for (int i = 0; i < 12; ++i) {
        for (int j = 0; j < 12; ++j) {
            out[i][j] = static_cast<i64>(B[i][j]);
        }
    }
    return out;
}

} // namespace bn80
