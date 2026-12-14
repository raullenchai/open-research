#pragma once

#include "bn_params.hpp"
#include "int_wide.hpp"
#include "k635_ring.hpp"
#include <array>
#include <stdexcept>
#include <vector>

namespace bn80 {

using K6m192 = std::array<UInt192, 6>;
using Lf192  = std::array<K6m192, 8>;

struct SchirokauerEngine {
    BNParams bp;
    UInt192 r_u192;
    UInt192 r2_u192;
    Mont192 mr2;

    // Monic reduction coefficients:
    //   Special48: X^8 = red_c0 + red_c2*X^2 + red_c4*X^4 + red_c6*X^6 (mod r^2, Mont192)
    //   Conj24:    X^4 = red_c0 + red_c2*X^2 (mod r^2, Mont192) where red_c0 = -tau0^2, red_c2 = -tau0
    K6m192 red_c0{}, red_c2{}, red_c4{}, red_c6{};

    int deg_x = 8;      // 8 for Special48 (48D), 4 for Conj24 (24D)
    int sm_dim = 4;     // 4 for Special48, 2 for Conj24
    int d_max = 4;
    BigUInt e_sm;
    int e_sm_bits = 0;
    std::array<int, 4> pivots = {6, 18, 30, 42};

    void init(const BNParams& params) {
        bp = params;
        deg_x = (bp.poly_mode == PolyMode::Conj24) ? 4 : 8;
        sm_dim = bp.sm_ambient_dim();
        r_u192 = UInt192(bp.r);
        r2_u192 = UInt192::mul_u128(bp.r, bp.r);
        mr2.init(r2_u192);

        // Precompute tau0, tau0^2, tau0^3, tau0^4 in Mont192
        K6m192 t1{};
        for (int i = 0; i < 6; ++i) t1[i] = mr2.from_i64(TAU0_K6[i]);
        K6m192 t2 = k6_mul_m192(t1, t1);

        if (bp.poly_mode == PolyMode::Conj24) {
            // f(X) = X^4 + tau0*X^2 + tau0^2 (monic!) => X^4 = -tau0*X^2 - tau0^2
            for (int i = 0; i < 6; ++i) {
                red_c2[i] = mr2.neg(t1[i]);
                red_c0[i] = mr2.neg(t2[i]);
                red_c4[i] = UInt192(0, 0, 0);
                red_c6[i] = UInt192(0, 0, 0);
            }
            pivots = {6, 18, 0, 0};
        } else {
            // Compute inv36 mod r^2 via Hensel lift from inv36 mod r
            u128 inv36_r = bp.mont_r.inv_prime_std(36);
            UInt192 inv_m = mr2.to_mont(UInt192(inv36_r));
            UInt192 c36_m = mr2.from_i64(36);
            UInt192 two_m = mr2.from_i64(2);
            inv_m = mr2.mul(inv_m, mr2.sub(two_m, mr2.mul(c36_m, inv_m)));
            if (mr2.from_mont(mr2.mul(c36_m, inv_m)) != UInt192(1, 0, 0)) {
                throw std::runtime_error("Schirokauer inv36 mod r^2 verification failed!");
            }

            K6m192 t3 = k6_mul_m192(t2, t1);
            K6m192 t4 = k6_mul_m192(t2, t2);

            UInt192 s_c6 = mr2.from_i64(-1);
            UInt192 s_c4 = mr2.mul(mr2.from_i64(-24), inv_m);
            UInt192 s_c2 = mr2.mul(mr2.from_i64(-6), inv_m);
            UInt192 s_c0 = mr2.neg(inv_m);

            for (int i = 0; i < 6; ++i) {
                red_c6[i] = mr2.mul(t1[i], s_c6);
                red_c4[i] = mr2.mul(t2[i], s_c4);
                red_c2[i] = mr2.mul(t3[i], s_c2);
                red_c0[i] = mr2.mul(t4[i], s_c0);
            }
            pivots = {6, 18, 30, 42};
        }

        // Auto-detect minimal d_max in {1, 2, 4, 8} so (a0 + a1*X)^{r^(d*f_K)-1} == 1 (mod r)
        const K6i64 test_a0[3] = {{3, 1, -2, 4, 0, 1}, {-5, 2, 1, -3, 1, 2}, {7, -1, 3, 2, -4, 1}};
        const K6i64 test_a1[3] = {{1, -1, 2, 0, 3, -1}, {2, 1, -1, 4, -2, 1}, {-1, 3, 0, 1, 2, -3}};

        bool found_d = false;
        for (int d : {1, 2, 4, 8}) {
            if (deg_x == 4 && d > 4) break;
            BigUInt r_big(bp.r);
            BigUInt cand = BigUInt::sub(BigUInt::pow_u32(r_big, static_cast<u32>(d * bp.f_K_r)), BigUInt(1));
            bool all_ok = true;
            for (int t = 0; t < 3; ++t) {
                Lf192 U = eval_pow_linear(test_a0[t], test_a1[t], cand);
                if (!check_is_one_mod_r(U)) {
                    all_ok = false;
                    break;
                }
            }
            if (all_ok) {
                d_max = d;
                e_sm = std::move(cand);
                e_sm_bits = e_sm.bit_length();
                found_d = true;
                break;
            }
        }
        if (!found_d) {
            throw std::runtime_error("Failed to determine valid L_f Schirokauer exponent E_SM!");
        }
    }

    inline K6m192 k6_add_m192(const K6m192& a, const K6m192& b) const {
        return {
            mr2.add(a[0], b[0]), mr2.add(a[1], b[1]), mr2.add(a[2], b[2]),
            mr2.add(a[3], b[3]), mr2.add(a[4], b[4]), mr2.add(a[5], b[5])
        };
    }

    inline K6m192 k6_mul_m192(const K6m192& a, const K6m192& b) const {
        auto k3m = [&](const UInt192* x, const UInt192* y) -> std::array<UInt192, 3> {
            UInt192 c0 = mr2.mul(x[0], y[0]);
            UInt192 c1 = mr2.add(mr2.mul(x[0], y[1]), mr2.mul(x[1], y[0]));
            UInt192 c2 = mr2.add(mr2.add(mr2.mul(x[0], y[2]), mr2.mul(x[1], y[1])),
                                 mr2.mul(x[2], y[0]));
            UInt192 c3 = mr2.add(mr2.mul(x[1], y[2]), mr2.mul(x[2], y[1]));
            UInt192 c4 = mr2.mul(x[2], y[2]);
            UInt192 c3_2 = mr2.add(c3, c3);
            UInt192 c4_3 = mr2.add(mr2.add(c4, c4), c4);
            return {
                mr2.sub(mr2.add(c0, c3), c4),
                mr2.sub(mr2.add(c1, c3_2), c4),
                mr2.sub(mr2.add(c2, c4_3), c3)
            };
        };
        auto uu = k3m(&a[0], &b[0]);
        auto vv = k3m(&a[3], &b[3]);
        auto uv = k3m(&a[0], &b[3]);
        auto vu = k3m(&a[3], &b[0]);
        return {
            mr2.add(uu[0], vv[0]), mr2.add(uu[1], vv[1]), mr2.add(uu[2], vv[2]),
            mr2.add(mr2.add(uv[0], vu[0]), vv[0]),
            mr2.add(mr2.add(uv[1], vu[1]), vv[1]),
            mr2.add(mr2.add(uv[2], vu[2]), vv[2])
        };
    }

    inline Lf192 lf_sqr(const Lf192& A) const {
        if (deg_x == 4) {
            K6m192 tmp[7]{};
            for (int i = 0; i < 4; ++i) {
                K6m192 sq = k6_mul_m192(A[i], A[i]);
                tmp[2 * i] = k6_add_m192(tmp[2 * i], sq);
                for (int j = i + 1; j < 4; ++j) {
                    K6m192 pr = k6_mul_m192(A[i], A[j]);
                    pr = k6_add_m192(pr, pr);
                    tmp[i + j] = k6_add_m192(tmp[i + j], pr);
                }
            }
            for (int deg = 6; deg >= 4; --deg) {
                const K6m192& coeff = tmp[deg];
                int sh = deg - 4;
                tmp[sh + 0] = k6_add_m192(tmp[sh + 0], k6_mul_m192(coeff, red_c0));
                tmp[sh + 2] = k6_add_m192(tmp[sh + 2], k6_mul_m192(coeff, red_c2));
            }
            Lf192 out{};
            for (int i = 0; i < 4; ++i) out[i] = tmp[i];
            return out;
        }
        K6m192 tmp[15]{};
        for (int i = 0; i < 8; ++i) {
            K6m192 sq = k6_mul_m192(A[i], A[i]);
            tmp[2 * i] = k6_add_m192(tmp[2 * i], sq);
            for (int j = i + 1; j < 8; ++j) {
                K6m192 pr = k6_mul_m192(A[i], A[j]);
                pr = k6_add_m192(pr, pr);
                tmp[i + j] = k6_add_m192(tmp[i + j], pr);
            }
        }
        for (int deg = 14; deg >= 8; --deg) {
            const K6m192& coeff = tmp[deg];
            int sh = deg - 8;
            tmp[sh + 0] = k6_add_m192(tmp[sh + 0], k6_mul_m192(coeff, red_c0));
            tmp[sh + 2] = k6_add_m192(tmp[sh + 2], k6_mul_m192(coeff, red_c2));
            tmp[sh + 4] = k6_add_m192(tmp[sh + 4], k6_mul_m192(coeff, red_c4));
            tmp[sh + 6] = k6_add_m192(tmp[sh + 6], k6_mul_m192(coeff, red_c6));
        }
        Lf192 out;
        for (int i = 0; i < 8; ++i) out[i] = tmp[i];
        return out;
    }

    inline Lf192 lf_mul_linear(const Lf192& A, const K6m192& b0, const K6m192& b1) const {
        if (deg_x == 4) {
            K6m192 tmp[5]{};
            for (int i = 0; i < 4; ++i) {
                tmp[i] = k6_add_m192(tmp[i], k6_mul_m192(A[i], b0));
                tmp[i + 1] = k6_add_m192(tmp[i + 1], k6_mul_m192(A[i], b1));
            }
            const K6m192& c4 = tmp[4];
            tmp[0] = k6_add_m192(tmp[0], k6_mul_m192(c4, red_c0));
            tmp[2] = k6_add_m192(tmp[2], k6_mul_m192(c4, red_c2));
            Lf192 out{};
            for (int i = 0; i < 4; ++i) out[i] = tmp[i];
            return out;
        }
        K6m192 tmp[9]{};
        for (int i = 0; i < 8; ++i) {
            tmp[i] = k6_add_m192(tmp[i], k6_mul_m192(A[i], b0));
            tmp[i + 1] = k6_add_m192(tmp[i + 1], k6_mul_m192(A[i], b1));
        }
        const K6m192& c8 = tmp[8];
        tmp[0] = k6_add_m192(tmp[0], k6_mul_m192(c8, red_c0));
        tmp[2] = k6_add_m192(tmp[2], k6_mul_m192(c8, red_c2));
        tmp[4] = k6_add_m192(tmp[4], k6_mul_m192(c8, red_c4));
        tmp[6] = k6_add_m192(tmp[6], k6_mul_m192(c8, red_c6));
        Lf192 out;
        for (int i = 0; i < 8; ++i) out[i] = tmp[i];
        return out;
    }

    Lf192 eval_pow_linear(const K6i64& a0, const K6i64& a1, const BigUInt& exp) const {
        K6m192 b0{}, b1{};
        for (int i = 0; i < 6; ++i) {
            b0[i] = mr2.from_i64(a0[i]);
            b1[i] = mr2.from_i64(a1[i]);
        }
        Lf192 res{};
        res[0][0] = mr2.r_mod;
        int nb = exp.bit_length();
        for (int bit = nb - 1; bit >= 0; --bit) {
            res = lf_sqr(res);
            if (exp.get_bit(bit)) {
                res = lf_mul_linear(res, b0, b1);
            }
        }
        return res;
    }

    bool check_is_one_mod_r(const Lf192& U_mont) const {
        for (int k = 0; k < deg_x; ++k) {
            for (int i = 0; i < 6; ++i) {
                UInt192 v = mr2.from_mont(U_mont[k][i]);
                u128 q = 0, rem = 0;
                UInt192::divmod_u128(v, bp.r, q, rem);
                u128 expected = (k == 0 && i == 0) ? 1 : 0;
                if (rem != expected) return false;
            }
        }
        return true;
    }

    // Apply Gamma_12 to a (6*deg_x)-element vector mod r (stored in 48-element array, tail zeroed)
    std::array<u128, 48> gamma12_lf_vec_mod_r(const std::array<u128, 48>& v) const {
        const Mont128& mr = bp.mont_r;
        auto s3 = [&](u128 w0, u128 w1, u128 w2) -> std::array<u128, 3> {
            if (bp.eta_case_a) {
                u128 w1_2 = mr.add_raw(w1, w1);
                u128 w2_3 = mr.add_raw(mr.add_raw(w2, w2), w2);
                return {
                    mr.sub_raw(mr.add_raw(w0, w2_3), w1_2),
                    mr.neg_raw(w2),
                    mr.sub_raw(w1, w2)
                };
            } else {
                u128 w2_2 = mr.add_raw(w2, w2);
                return {
                    mr.add_raw(mr.add_raw(w0, w1), w2_2),
                    mr.sub_raw(w2, w1),
                    mr.neg_raw(w1)
                };
            }
        };

        std::array<u128, 48> out{};
        K6u128 phi_pow_m = {mr.r_mod, 0, 0, 0, 0, 0};
        K6u128 s_phi_m = {0, 0, 0, (bp.s_p1 == 1 ? mr.r_mod : mr.neg_raw(mr.r_mod)), 0, 0};

        for (int k = 0; k < deg_x; ++k) {
            auto su = s3(v[6*k + 0], v[6*k + 1], v[6*k + 2]);
            auto sv = s3(v[6*k + 3], v[6*k + 4], v[6*k + 5]);
            K6u128 gblk_m = {
                mr.to_mont(mr.add_raw(su[0], sv[0])),
                mr.to_mont(mr.add_raw(su[1], sv[1])),
                mr.to_mont(mr.add_raw(su[2], sv[2])),
                mr.to_mont(mr.neg_raw(sv[0])),
                mr.to_mont(mr.neg_raw(sv[1])),
                mr.to_mont(mr.neg_raw(sv[2]))
            };
            K6u128 prod_m = k6_mul_mont(gblk_m, phi_pow_m, mr);
            for (int i = 0; i < 6; ++i) out[6*k + i] = mr.from_mont(prod_m[i]);
            phi_pow_m = k6_mul_mont(phi_pow_m, s_phi_m, mr);
        }
        return out;
    }

    // Compute full (48D or 24D) chi_{omega12}-projected Schirokauer vector mod r
    std::array<u128, 48> compute_sm_48(const K6i64& a0, const K6i64& a1) const {
        const int dim = 6 * deg_x;
        Lf192 U = eval_pow_linear(a0, a1, e_sm);
        std::array<u128, 48> lam{};
        for (int k = 0; k < deg_x; ++k) {
            for (int i = 0; i < 6; ++i) {
                UInt192 val = mr2.from_mont(U[k][i]);
                if (k == 0 && i == 0) {
                    val = mr2.sub(val, UInt192(1, 0, 0));
                }
                u128 q = 0, rem = 0;
                UInt192::divmod_u128(val, bp.r, q, rem);
                if (rem != 0) {
                    throw std::runtime_error("Schirokauer U != 1 (mod r) for relation!");
                }
                lam[6 * k + i] = q % bp.r;
            }
        }
        // Project onto chi_{omega12}: sum_{j=0}^{11} omega12^{-j} * Gamma_12^j(lam) mod r
        const Mont128& mr = bp.mont_r;
        u128 inv_w_m = mr.inv_prime_mont(mr.to_mont(bp.omega12));
        u128 w_pow_m = mr.r_mod;
        std::array<u128, 48> cur = lam;
        std::array<u128, 48> proj{};
        for (int j = 0; j < 12; ++j) {
            for (int idx = 0; idx < dim; ++idx) {
                u128 term = mr.from_mont(mr.mul_mont(mr.to_mont(cur[idx]), w_pow_m));
                proj[idx] = mr.add_raw(proj[idx], term);
            }
            if (j < 11) {
                cur = gamma12_lf_vec_mod_r(cur);
                w_pow_m = mr.mul_mont(w_pow_m, inv_w_m);
            }
        }
        return proj;
    }

    // Extract the pivot SM coordinates mod r (4 for Special48, 2 + 2 zeros for Conj24)
    std::array<u128, 4> compute_sm_pivots(const K6i64& a0, const K6i64& a1) const {
        auto full = compute_sm_48(a0, a1);
        std::array<u128, 4> out = {0, 0, 0, 0};
        for (int k = 0; k < sm_dim; ++k) out[k] = full[pivots[k]];
        return out;
    }

    // Auto-detect & verify ambient rank == sm_dim pivots via RREF mod r on sample rows
    std::vector<int> detect_pivots(const std::vector<std::array<u128, 48>>& rows) const {
        const Mont128& mr = bp.mont_r;
        const int dim = 6 * deg_x;
        auto M = rows;
        int nrows = static_cast<int>(M.size());
        std::vector<int> pivs;
        int r_idx = 0;
        for (int c = 0; c < dim && r_idx < nrows; ++c) {
            int piv = -1;
            for (int i = r_idx; i < nrows; ++i) {
                if (M[i][c] != 0) { piv = i; break; }
            }
            if (piv == -1) continue;
            std::swap(M[r_idx], M[piv]);
            u128 inv_v_m = mr.inv_prime_mont(mr.to_mont(M[r_idx][c]));
            for (int j = c; j < dim; ++j) {
                M[r_idx][j] = mr.from_mont(mr.mul_mont(mr.to_mont(M[r_idx][j]), inv_v_m));
            }
            for (int i = 0; i < nrows; ++i) {
                if (i != r_idx && M[i][c] != 0) {
                    u128 f_m = mr.to_mont(M[i][c]);
                    for (int j = c; j < dim; ++j) {
                        u128 sub = mr.from_mont(mr.mul_mont(f_m, mr.to_mont(M[r_idx][j])));
                        M[i][j] = mr.sub_raw(M[i][j], sub);
                    }
                }
            }
            pivs.push_back(c);
            ++r_idx;
        }
        return pivs;
    }
};

} // namespace bn80
