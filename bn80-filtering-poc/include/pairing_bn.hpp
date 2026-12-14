#pragma once

#include "bn_params.hpp"
#include "int_wide.hpp"
#include "k635_ring.hpp"
#include <array>
#include <stdexcept>

namespace bn80 {

struct Fp12Elem {
    K6u128 c0{}; // Montgomery form mod p
    K6u128 c1{}; // Montgomery form mod p

    bool operator==(const Fp12Elem& o) const { return c0 == o.c0 && c1 == o.c1; }
    bool operator!=(const Fp12Elem& o) const { return !(*this == o); }
};

struct PairingEngine {
    BNParams bp;
    K6u128 utau_m{};     // u * tau0 in Mont mod p
    K6u128 utau_inv_m{}; // (u * tau0)^{-1} in F_{p^6} (Mont mod p)
    BigUInt e_hard;      // (p^4 - p^2 + 1) / r
    BigUInt e_p3_sqrt;   // (p^3 + 1) / 4

    // Deterministic Q_2 = (x2, y2) in E(F_{p^{12}}) for reduced Tate pairing
    Fp12Elem Q2_x;
    Fp12Elem Q2_y;
    Fp12Elem z_G;        // e_Tate(G1, Q2) in G_T

    void init(const BNParams& params) {
        bp = params;
        const Mont128& mp = bp.mont_p;

        // X^2 == mu_p * tau0 (mod p), where tau0 = -3 + phi
        u128 mu_m = mp.to_mont(bp.mu_p);
        u128 neg3_m = mp.to_mont(bp.p - 3);
        utau_m = {mp.mul_mont(mu_m, neg3_m), 0, 0, mu_m, 0, 0};
        utau_inv_m = k6_inv_fp6(utau_m);

        // Precompute e_hard = (p^4 - p^2 + 1) / r
        BigUInt pb(bp.p);
        BigUInt p2 = BigUInt::mul(pb, pb);
        BigUInt p4 = BigUInt::mul(p2, p2);
        BigUInt phi12_p = BigUInt::add(BigUInt::sub(p4, p2), BigUInt(1));
        u128 rem = 0;
        e_hard = BigUInt::div_u128(phi12_p, bp.r, &rem);
        if (rem != 0) throw std::runtime_error("r does not divide p^4 - p^2 + 1!");

        // Precompute (p^3 + 1) / 4 for F_{p^3} square roots
        BigUInt p3 = BigUInt::mul(p2, pb);
        BigUInt p3p1 = BigUInt::add(p3, BigUInt(1));
        u128 rem4 = 0;
        e_p3_sqrt = BigUInt::div_u128(p3p1, 4, &rem4);
        if (rem4 != 0) throw std::runtime_error("p^3 + 1 not divisible by 4!");

        // Find deterministic Q_2 = (x2, s * X) in E(F_{p^{12}}) with non-degenerate Tate pairing
        bool found_q2 = false;
        u128 b_m = mp.to_mont(bp.b_curve);
        for (u64 seed = 1; seed <= 500; ++seed) {
            K6u128 x2 = {mp.to_mont(seed), mp.r_mod, 0, mp.r_mod, 0, 0};
            K6u128 x2_sq = k6_mul_mont(x2, x2, mp);
            K6u128 w = k6_mul_mont(x2_sq, x2, mp);
            w[0] = mp.add_raw(w[0], b_m);
            K6u128 d = k6_mul_mont(w, utau_inv_m, mp);
            K6u128 s{};
            if (fp6_sqrt(d, s)) {
                // Verify s^2 * utau == w
                K6u128 chk = k6_mul_mont(k6_mul_mont(s, s, mp), utau_m, mp);
                if (chk != w) continue;
                Q2_x = {x2, {}};
                Q2_y = {{}, s};
                Fp12Elem zg = tate_pairing(bp.G1);
                Fp12Elem one = fp12_one();
                if (zg != one && fp12_pow_u128(zg, bp.r) == one) {
                    // Bilinearity self-check: e(2*G1, Q2) == z_G^2
                    EcPointFp G2_pt = ec_add_fp(bp.G1, bp.G1, mp);
                    Fp12Elem z2 = tate_pairing(G2_pt);
                    if (z2 == fp12_mul(zg, zg)) {
                        z_G = zg;
                        found_q2 = true;
                        break;
                    }
                }
            }
        }
        if (!found_q2) {
            throw std::runtime_error("Failed to initialize non-degenerate Tate pairing Q2!");
        }
    }

    // ---- F_{p^3} & F_{p^6} helpers (all in Mont mod p) ----
    inline std::array<u128, 3> fp3_mul(const std::array<u128, 3>& x, const std::array<u128, 3>& y) const {
        const Mont128& mp = bp.mont_p;
        u128 c0 = mp.mul_mont(x[0], y[0]);
        u128 c1 = mp.add_raw(mp.mul_mont(x[0], y[1]), mp.mul_mont(x[1], y[0]));
        u128 c2 = mp.add_raw(mp.add_raw(mp.mul_mont(x[0], y[2]), mp.mul_mont(x[1], y[1])),
                             mp.mul_mont(x[2], y[0]));
        u128 c3 = mp.add_raw(mp.mul_mont(x[1], y[2]), mp.mul_mont(x[2], y[1]));
        u128 c4 = mp.mul_mont(x[2], y[2]);
        u128 c3_2 = mp.add_raw(c3, c3);
        u128 c4_3 = mp.add_raw(mp.add_raw(c4, c4), c4);
        return {
            mp.sub_raw(mp.add_raw(c0, c3), c4),
            mp.sub_raw(mp.add_raw(c1, c3_2), c4),
            mp.sub_raw(mp.add_raw(c2, c4_3), c3)
        };
    }

    std::array<u128, 3> fp3_inv(const std::array<u128, 3>& y) const {
        const Mont128& mp = bp.mont_p;
        u128 y0 = y[0], y1 = y[1], y2 = y[2];
        u128 y0_p_2y2 = mp.add_raw(y0, mp.add_raw(y2, y2));
        u128 y0_m_y1_p_3y2 = mp.add_raw(mp.sub_raw(y0, y1), mp.add_raw(mp.add_raw(y2, y2), y2));
        u128 two_y1_m_y2 = mp.sub_raw(mp.add_raw(y1, y1), y2);
        u128 y1_m_y2 = mp.sub_raw(y1, y2);

        u128 A00 = mp.sub_raw(mp.mul_mont(y0_p_2y2, y0_m_y1_p_3y2), mp.mul_mont(two_y1_m_y2, y1_m_y2));
        u128 A10 = mp.neg_raw(mp.sub_raw(mp.mul_mont(y1, y0_m_y1_p_3y2), mp.mul_mont(two_y1_m_y2, y2)));
        u128 A20 = mp.sub_raw(mp.mul_mont(y1, y1_m_y2), mp.mul_mont(y0_p_2y2, y2));

        u128 det = mp.add_raw(mp.add_raw(mp.mul_mont(y0, A00), mp.mul_mont(y2, A10)),
                              mp.mul_mont(y1_m_y2, A20));
        u128 inv_det = mp.inv_prime_mont(det);
        return {mp.mul_mont(A00, inv_det), mp.mul_mont(A10, inv_det), mp.mul_mont(A20, inv_det)};
    }

    std::array<u128, 3> fp3_pow_big(std::array<u128, 3> base, const BigUInt& exp) const {
        const Mont128& mp = bp.mont_p;
        std::array<u128, 3> res = {mp.r_mod, 0, 0};
        for (int bit = exp.bit_length() - 1; bit >= 0; --bit) {
            res = fp3_mul(res, res);
            if (exp.get_bit(bit)) res = fp3_mul(res, base);
        }
        return res;
    }

    K6u128 k6_add_fp6(const K6u128& a, const K6u128& b) const {
        const Mont128& mp = bp.mont_p;
        return {mp.add_raw(a[0],b[0]), mp.add_raw(a[1],b[1]), mp.add_raw(a[2],b[2]),
                mp.add_raw(a[3],b[3]), mp.add_raw(a[4],b[4]), mp.add_raw(a[5],b[5])};
    }

    K6u128 k6_sub_fp6(const K6u128& a, const K6u128& b) const {
        const Mont128& mp = bp.mont_p;
        return {mp.sub_raw(a[0],b[0]), mp.sub_raw(a[1],b[1]), mp.sub_raw(a[2],b[2]),
                mp.sub_raw(a[3],b[3]), mp.sub_raw(a[4],b[4]), mp.sub_raw(a[5],b[5])};
    }

    K6u128 k6_neg_fp6(const K6u128& a) const {
        const Mont128& mp = bp.mont_p;
        return {mp.neg_raw(a[0]), mp.neg_raw(a[1]), mp.neg_raw(a[2]),
                mp.neg_raw(a[3]), mp.neg_raw(a[4]), mp.neg_raw(a[5])};
    }

    // Conjugate over F_{p^3}: phi -> 1 - phi => (u + v) - phi*v
    K6u128 k6_conj_fp3(const K6u128& a) const {
        const Mont128& mp = bp.mont_p;
        return {
            mp.add_raw(a[0], a[3]), mp.add_raw(a[1], a[4]), mp.add_raw(a[2], a[5]),
            mp.neg_raw(a[3]), mp.neg_raw(a[4]), mp.neg_raw(a[5])
        };
    }

    K6u128 k6_inv_fp6(const K6u128& a) const {
        const Mont128& mp = bp.mont_p;
        std::array<u128, 3> u = {a[0], a[1], a[2]};
        std::array<u128, 3> v = {a[3], a[4], a[5]};
        auto u2 = fp3_mul(u, u);
        auto uv = fp3_mul(u, v);
        auto v2 = fp3_mul(v, v);
        std::array<u128, 3> n = {
            mp.sub_raw(mp.add_raw(u2[0], uv[0]), v2[0]),
            mp.sub_raw(mp.add_raw(u2[1], uv[1]), v2[1]),
            mp.sub_raw(mp.add_raw(u2[2], uv[2]), v2[2])
        };
        auto inv_n = fp3_inv(n);
        K6u128 conj = k6_conj_fp3(a);
        std::array<u128, 3> cu = {conj[0], conj[1], conj[2]};
        std::array<u128, 3> cv = {conj[3], conj[4], conj[5]};
        auto ru = fp3_mul(cu, inv_n);
        auto rv = fp3_mul(cv, inv_n);
        return {ru[0], ru[1], ru[2], rv[0], rv[1], rv[2]};
    }

    // Exact square root in F_{p^6} using p^3 == 3 (mod 4) norm reduction to F_{p^3}
    bool fp6_sqrt(const K6u128& d, K6u128& out) const {
        const Mont128& mp = bp.mont_p;
        K6u128 dbar = k6_conj_fp3(d);
        K6u128 norm6 = k6_mul_mont(d, dbar, mp);
        std::array<u128, 3> n3 = {norm6[0], norm6[1], norm6[2]};
        auto r0 = fp3_pow_big(n3, e_p3_sqrt);
        if (fp3_mul(r0, r0) != n3) return false;

        // Tr(d) = d + dbar in F_{p^3}
        K6u128 tr6 = k6_add_fp6(d, dbar);
        for (int sg = 0; sg < 2; ++sg) {
            std::array<u128, 3> er0 = r0;
            if (sg == 1) {
                for (int i = 0; i < 3; ++i) er0[i] = mp.neg_raw(er0[i]);
            }
            std::array<u128, 3> T = {
                mp.add_raw(tr6[0], mp.add_raw(er0[0], er0[0])),
                mp.add_raw(tr6[1], mp.add_raw(er0[1], er0[1])),
                mp.add_raw(tr6[2], mp.add_raw(er0[2], er0[2]))
            };
            if (T[0] == 0 && T[1] == 0 && T[2] == 0) continue;
            auto u0 = fp3_pow_big(T, e_p3_sqrt);
            if (fp3_mul(u0, u0) == T) {
                auto inv_u0 = fp3_inv(u0);
                K6u128 num = d;
                for (int i = 0; i < 3; ++i) num[i] = mp.add_raw(num[i], er0[i]);
                K6u128 inv_u6 = {inv_u0[0], inv_u0[1], inv_u0[2], 0, 0, 0};
                out = k6_mul_mont(num, inv_u6, mp);
                if (k6_mul_mont(out, out, mp) == d) return true;
            }
        }
        return false;
    }

    // ---- F_{p^{12}} = O_{L_g}/(p) arithmetic ----
    Fp12Elem fp12_one() const {
        return {{bp.mont_p.r_mod, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0}};
    }

    Fp12Elem fp12_from_fp(u128 x_std) const {
        return {{bp.mont_p.to_mont(x_std), 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0}};
    }

    Fp12Elem fp12_from_relation(const K6i64& a0, const K6i64& a1) const {
        const Mont128& mp = bp.mont_p;
        auto red = [&](i64 v) -> u128 {
            i128 r = static_cast<i128>(v) % static_cast<i128>(bp.p);
            if (r < 0) r += static_cast<i128>(bp.p);
            return mp.to_mont(static_cast<u128>(r));
        };
        Fp12Elem out;
        for (int i = 0; i < 6; ++i) {
            out.c0[i] = red(a0[i]);
            out.c1[i] = red(a1[i]);
        }
        return out;
    }

    Fp12Elem fp12_add(const Fp12Elem& a, const Fp12Elem& b) const {
        return {k6_add_fp6(a.c0, b.c0), k6_add_fp6(a.c1, b.c1)};
    }

    Fp12Elem fp12_sub(const Fp12Elem& a, const Fp12Elem& b) const {
        return {k6_sub_fp6(a.c0, b.c0), k6_sub_fp6(a.c1, b.c1)};
    }

    Fp12Elem fp12_mul(const Fp12Elem& a, const Fp12Elem& b) const {
        const Mont128& mp = bp.mont_p;
        K6u128 a0b0 = k6_mul_mont(a.c0, b.c0, mp);
        K6u128 a1b1 = k6_mul_mont(a.c1, b.c1, mp);
        K6u128 a0b1 = k6_mul_mont(a.c0, b.c1, mp);
        K6u128 a1b0 = k6_mul_mont(a.c1, b.c0, mp);
        return {
            k6_add_fp6(a0b0, k6_mul_mont(utau_m, a1b1, mp)),
            k6_add_fp6(a0b1, a1b0)
        };
    }

    Fp12Elem fp12_inv(const Fp12Elem& a) const {
        const Mont128& mp = bp.mont_p;
        K6u128 a0_2 = k6_mul_mont(a.c0, a.c0, mp);
        K6u128 a1_2 = k6_mul_mont(a.c1, a.c1, mp);
        K6u128 denom = k6_sub_fp6(a0_2, k6_mul_mont(utau_m, a1_2, mp));
        K6u128 inv_d = k6_inv_fp6(denom);
        return {
            k6_mul_mont(a.c0, inv_d, mp),
            k6_mul_mont(k6_neg_fp6(a.c1), inv_d, mp)
        };
    }

    Fp12Elem fp12_frob1(const Fp12Elem& a) const {
        const Mont128& mp = bp.mont_p;
        auto g6 = [&](const K6u128& x) -> K6u128 {
            auto s3 = [&](u128 w0, u128 w1, u128 w2) -> std::array<u128, 3> {
                if (bp.eta_case_a) {
                    u128 w1_2 = mp.add_raw(w1, w1);
                    u128 w2_3 = mp.add_raw(mp.add_raw(w2, w2), w2);
                    return {mp.sub_raw(mp.add_raw(w0, w2_3), w1_2), mp.neg_raw(w2), mp.sub_raw(w1, w2)};
                } else {
                    u128 w2_2 = mp.add_raw(w2, w2);
                    return {mp.add_raw(mp.add_raw(w0, w1), w2_2), mp.sub_raw(w2, w1), mp.neg_raw(w1)};
                }
            };
            auto su = s3(x[0], x[1], x[2]);
            auto sv = s3(x[3], x[4], x[5]);
            return {
                mp.add_raw(su[0], sv[0]), mp.add_raw(su[1], sv[1]), mp.add_raw(su[2], sv[2]),
                mp.neg_raw(sv[0]), mp.neg_raw(sv[1]), mp.neg_raw(sv[2])
            };
        };
        K6u128 sp_phi = {0, 0, 0, (bp.s_p1 == 1 ? mp.r_mod : mp.neg_raw(mp.r_mod)), 0, 0};
        return {g6(a.c0), k6_mul_mont(sp_phi, g6(a.c1), mp)};
    }

    Fp12Elem fp12_pow_u128(Fp12Elem base, u128 exp) const {
        Fp12Elem res = fp12_one();
        while (exp > 0) {
            if (exp & 1) res = fp12_mul(res, base);
            base = fp12_mul(base, base);
            exp >>= 1;
        }
        return res;
    }

    Fp12Elem fp12_pow_big(Fp12Elem base, const BigUInt& exp) const {
        Fp12Elem res = fp12_one();
        for (int bit = exp.bit_length() - 1; bit >= 0; --bit) {
            res = fp12_mul(res, res);
            if (exp.get_bit(bit)) res = fp12_mul(res, base);
        }
        return res;
    }

    // Exact final exponentiation f^{(p^{12} - 1) / r} -> G_T
    Fp12Elem fp12_final_exp(const Fp12Elem& f) const {
        // f1 = f^{p^6 - 1} = conj(f) * f^{-1} where conj(a0 + a1*X) = a0 - a1*X
        Fp12Elem f_conj = {f.c0, k6_neg_fp6(f.c1)};
        Fp12Elem f1 = fp12_mul(f_conj, fp12_inv(f));
        // f2 = f1^{p^2 + 1} = frob^2(f1) * f1
        Fp12Elem f1_p2 = fp12_frob1(fp12_frob1(f1));
        Fp12Elem f2 = fp12_mul(f1_p2, f1);
        // f3 = f2^{(p^4 - p^2 + 1) / r}
        return fp12_pow_big(f2, e_hard);
    }

    // Reduced Tate pairing e_r(P, Q2) = f_{r, P}(Q2)^{(p^{12}-1)/r} in G_T
    Fp12Elem tate_pairing(const EcPointFp& P) const {
        if (P.inf) return fp12_one();
        const Mont128& mp = bp.mont_p;

        auto eval_line = [&](u128 xT, u128 yT, u128 lam_std) -> Fp12Elem {
            // (y2 - yT) - lam * (x2 - xT)
            Fp12Elem dy = fp12_sub(Q2_y, fp12_from_fp(yT));
            Fp12Elem dx = fp12_sub(Q2_x, fp12_from_fp(xT));
            u128 lam_m = mp.to_mont(lam_std);
            Fp12Elem ldx;
            for (int i = 0; i < 6; ++i) {
                ldx.c0[i] = mp.mul_mont(dx.c0[i], lam_m);
                ldx.c1[i] = mp.mul_mont(dx.c1[i], lam_m);
            }
            return fp12_sub(dy, ldx);
        };
        auto eval_vert = [&](u128 xT) -> Fp12Elem {
            return fp12_sub(Q2_x, fp12_from_fp(xT));
        };

        EcPointFp T = P;
        Fp12Elem f_num = fp12_one();
        Fp12Elem f_den = fp12_one();
        int nb = bit_length_u128(bp.r);

        for (int bit = nb - 2; bit >= 0; --bit) {
            f_num = fp12_mul(f_num, f_num);
            f_den = fp12_mul(f_den, f_den);

            // Doubling step: tangent at T
            u128 xT_m = mp.to_mont(T.x), yT_m = mp.to_mont(T.y);
            u128 xT_2 = mp.mul_mont(xT_m, xT_m);
            u128 lam_m = mp.mul_mont(mp.add_raw(mp.add_raw(xT_2, xT_2), xT_2),
                                     mp.inv_prime_mont(mp.add_raw(yT_m, yT_m)));
            u128 lam_std = mp.from_mont(lam_m);
            EcPointFp T2 = ec_add_fp(T, T, mp);
            f_num = fp12_mul(f_num, eval_line(T.x, T.y, lam_std));
            if (!T2.inf) f_den = fp12_mul(f_den, eval_vert(T2.x));
            T = T2;

            if ((bp.r >> bit) & 1) {
                if (T.x == P.x && mp.add_raw(T.y, P.y) == 0) {
                    // T + P == O (vertical line only)
                    f_num = fp12_mul(f_num, eval_vert(T.x));
                    T = EcPointFp{};
                } else {
                    u128 x1_m = mp.to_mont(T.x), y1_m = mp.to_mont(T.y);
                    u128 x2_m = mp.to_mont(P.x), y2_m = mp.to_mont(P.y);
                    u128 lam_a = mp.from_mont(mp.mul_mont(mp.sub_raw(y2_m, y1_m),
                                                          mp.inv_prime_mont(mp.sub_raw(x2_m, x1_m))));
                    EcPointFp T3 = ec_add_fp(T, P, mp);
                    f_num = fp12_mul(f_num, eval_line(T.x, T.y, lam_a));
                    if (!T3.inf) f_den = fp12_mul(f_den, eval_vert(T3.x));
                    T = T3;
                }
            }
        }
        Fp12Elem f = fp12_mul(f_num, fp12_inv(f_den));
        return fp12_final_exp(f);
    }
};

} // namespace bn80
