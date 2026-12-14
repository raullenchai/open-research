#pragma once

#include "int_wide.hpp"
#include "k635_ring.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace bn80 {

// ============================================================================
// Self-Contained SHA-256 (Zero External Dependencies)
// ============================================================================
struct Sha256 {
    static std::array<uint8_t, 32> digest(const std::string& msg) {
        static constexpr u32 K[64] = {
            0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
            0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
            0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
            0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
            0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
            0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
            0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
            0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2
        };
        auto rotr = [](u32 x, int n) -> u32 { return (x >> n) | (x << (32 - n)); };

        std::vector<uint8_t> data(msg.begin(), msg.end());
        u64 bit_len = static_cast<u64>(data.size()) * 8ULL;
        data.push_back(0x80);
        while ((data.size() % 64) != 56) data.push_back(0x00);
        for (int i = 7; i >= 0; --i) {
            data.push_back(static_cast<uint8_t>((bit_len >> (i * 8)) & 0xFF));
        }

        u32 H[8] = {
            0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
            0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19
        };

        for (size_t off = 0; off < data.size(); off += 64) {
            u32 w[64];
            for (int i = 0; i < 16; ++i) {
                w[i] = (static_cast<u32>(data[off + 4*i]) << 24) |
                       (static_cast<u32>(data[off + 4*i + 1]) << 16) |
                       (static_cast<u32>(data[off + 4*i + 2]) << 8) |
                       (static_cast<u32>(data[off + 4*i + 3]));
            }
            for (int i = 16; i < 64; ++i) {
                u32 s0 = rotr(w[i-15], 7) ^ rotr(w[i-15], 18) ^ (w[i-15] >> 3);
                u32 s1 = rotr(w[i-2], 17) ^ rotr(w[i-2], 19) ^ (w[i-2] >> 10);
                w[i] = w[i-16] + s0 + w[i-7] + s1;
            }
            u32 a=H[0], b=H[1], c=H[2], d=H[3], e=H[4], f=H[5], g=H[6], h=H[7];
            for (int i = 0; i < 64; ++i) {
                u32 S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
                u32 ch = (e & f) ^ ((~e) & g);
                u32 t1 = h + S1 + ch + K[i] + w[i];
                u32 S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
                u32 maj = (a & b) ^ (a & c) ^ (b & c);
                u32 t2 = S0 + maj;
                h = g; g = f; f = e; e = d + t1;
                d = c; c = b; b = a; a = t1 + t2;
            }
            H[0]+=a; H[1]+=b; H[2]+=c; H[3]+=d;
            H[4]+=e; H[5]+=f; H[6]+=g; H[7]+=h;
        }

        std::array<uint8_t, 32> out{};
        for (int i = 0; i < 8; ++i) {
            out[4*i + 0] = static_cast<uint8_t>((H[i] >> 24) & 0xFF);
            out[4*i + 1] = static_cast<uint8_t>((H[i] >> 16) & 0xFF);
            out[4*i + 2] = static_cast<uint8_t>((H[i] >> 8) & 0xFF);
            out[4*i + 3] = static_cast<uint8_t>(H[i] & 0xFF);
        }
        return out;
    }
};

// ============================================================================
// Elliptic Curve E(F_p): y^2 = x^3 + b (Affine Points)
// ============================================================================
struct EcPointFp {
    u128 x = 0;
    u128 y = 0;
    bool inf = true;

    bool operator==(const EcPointFp& o) const {
        if (inf && o.inf) return true;
        if (inf != o.inf) return false;
        return x == o.x && y == o.y;
    }
    bool operator!=(const EcPointFp& o) const { return !(*this == o); }
};

inline EcPointFp ec_add_fp(const EcPointFp& P, const EcPointFp& Q, const Mont128& mp) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    if (P.x == Q.x) {
        if (mp.add_raw(P.y, Q.y) == 0) return EcPointFp{};
        // Doubling: lam = 3*x1^2 / (2*y1)
        u128 x1_m = mp.to_mont(P.x);
        u128 y1_m = mp.to_mont(P.y);
        u128 x1_2 = mp.mul_mont(x1_m, x1_m);
        u128 num = mp.add_raw(mp.add_raw(x1_2, x1_2), x1_2);
        u128 den = mp.add_raw(y1_m, y1_m);
        u128 lam = mp.mul_mont(num, mp.inv_prime_mont(den));
        u128 x3_m = mp.sub_raw(mp.mul_mont(lam, lam), mp.add_raw(x1_m, x1_m));
        u128 y3_m = mp.sub_raw(mp.mul_mont(lam, mp.sub_raw(x1_m, x3_m)), y1_m);
        return {mp.from_mont(x3_m), mp.from_mont(y3_m), false};
    }
    u128 x1_m = mp.to_mont(P.x), y1_m = mp.to_mont(P.y);
    u128 x2_m = mp.to_mont(Q.x), y2_m = mp.to_mont(Q.y);
    u128 lam = mp.mul_mont(mp.sub_raw(y2_m, y1_m), mp.inv_prime_mont(mp.sub_raw(x2_m, x1_m)));
    u128 x3_m = mp.sub_raw(mp.sub_raw(mp.mul_mont(lam, lam), x1_m), x2_m);
    u128 y3_m = mp.sub_raw(mp.mul_mont(lam, mp.sub_raw(x1_m, x3_m)), y1_m);
    return {mp.from_mont(x3_m), mp.from_mont(y3_m), false};
}

inline EcPointFp ec_mul_fp(u128 k, const EcPointFp& P, const Mont128& mp) {
    EcPointFp R{};
    EcPointFp Q = P;
    while (k > 0) {
        if (k & 1) R = ec_add_fp(R, Q, mp);
        Q = ec_add_fp(Q, Q, mp);
        k >>= 1;
    }
    return R;
}

inline bool sqrt_mod_p_3mod4(u128 a, const Mont128& mp, u128& out) {
    a %= mp.m;
    if (a == 0) { out = 0; return true; }
    u128 exp = (mp.m + 1) >> 2;
    u128 y = mp.pow_std(a, exp);
    if (mp.mul_std(y, y) == a) {
        out = y;
        return true;
    }
    return false;
}

// ============================================================================
// K_6 mod p helpers (for startup dynamic s_{P,1} evaluation)
// ============================================================================
inline K6u128 k6_mul_mont(const K6u128& a, const K6u128& b, const Mont128& mp) {
    auto k3m = [&](const u128* x, const u128* y) -> std::array<u128, 3> {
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
    };
    auto uu = k3m(&a[0], &b[0]);
    auto vv = k3m(&a[3], &b[3]);
    auto uv = k3m(&a[0], &b[3]);
    auto vu = k3m(&a[3], &b[0]);
    return {
        mp.add_raw(uu[0], vv[0]), mp.add_raw(uu[1], vv[1]), mp.add_raw(uu[2], vv[2]),
        mp.add_raw(mp.add_raw(uv[0], vu[0]), vv[0]),
        mp.add_raw(mp.add_raw(uv[1], vu[1]), vv[1]),
        mp.add_raw(mp.add_raw(uv[2], vu[2]), vv[2])
    };
}

inline K6u128 k6_pow_mont(K6u128 base, u128 exp, const Mont128& mp) {
    K6u128 res = {mp.r_mod, 0, 0, 0, 0, 0};
    while (exp > 0) {
        if (exp & 1) res = k6_mul_mont(res, base, mp);
        base = k6_mul_mont(base, base, mp);
        exp >>= 1;
    }
    return res;
}

// ============================================================================
// Polynomial Selection Mode & Preset Configuration
// ============================================================================
enum class PolyMode {
    Special48, // g(X) = X^2 - u*tau0 (deg 12), f(X) = P_BN(X^2/tau0)*tau0^4 (deg 48), 4-SM / 2-SM
    Conj24     // g(X) = c1*X^2 - c0*tau0 (deg 12), f(X) = X^4 + tau0*X^2 + tau0^2 (deg 24), 2-SM / 1-SM
};

inline std::string poly_mode_name(PolyMode pm) {
    return (pm == PolyMode::Conj24) ? "conj24" : "special48";
}

struct SievePreset {
    std::string name;
    i64 u_seed = 0;
    std::string sieve_mode = "sq-f"; // "sq-f", "sq-g", or "q1"
    double log2_Bg = 14.5;
    double log2_Bf = 15.5;
    double log2_Lg = 18.5;
    double log2_Lf = 19.5;
    int r6_sq = 12;          // inner/outer 6D ball squared radius for sq-f / sq-g
    int q1_r_in_sq = 55;     // inner 6D squared radius for q1 mode
    int q1_r_out_sq = 90;    // outer 6D squared radius for q1 mode
    u64 m_req = 7519;        // target unique C_12-folded relations
    double w_target = 90.0;  // UP-SGE stopping mean row weight W_L0
    PolyMode poly_mode = PolyMode::Special48;
    double skew = 0.0;       // 0.0 => auto (0.75 for Special48, 2.0 for Conj24)
};

inline SievePreset get_preset_by_name(const std::string& name) {
    if (name == "smoke-bn35") {
        return {"smoke-bn35", 173, "sq-f", 14.5, 15.5, 18.5, 19.5, 12, 30, 50, 7519, 90.0, PolyMode::Special48, 0.0};
    }
    if (name == "fast-bn48") {
        return {"fast-bn48", 1951, "q1", 18.0, 19.0, 21.5, 22.5, 14, 55, 90, 46747, 90.0, PolyMode::Special48, 0.0};
    }
    if (name == "med-bn56") {
        return {"med-bn56", 7307, "sq-f", 16.0, 17.0, 20.0, 21.0, 20, 55, 90, 19075, 90.0, PolyMode::Special48, 0.0};
    }
    if (name == "laptop-bn64") {
        return {"laptop-bn64", 25663, "sq-f", 18.0, 19.0, 22.5, 23.5, 14, 55, 90, 89091, 90.0, PolyMode::Special48, 0.0};
    }
    if (name == "target-bn80") {
        return {"target-bn80", 360387, "sq-f", 21.5, 23.0, 25.5, 27.0, 17, 55, 90, 789012, 90.0, PolyMode::Special48, 0.0};
    }
    // Eisenstein Degree-24 Conjugation presets over K_{6,35}^+ (100% real-sieved E2E!)
    if (name == "conj-bn32") {
        // Empirically proven on 28-core Apple M3 Ultra: 200,097 real unique rels in 64.2 min -> 140k x 109k 2-core -> [k]G_1 == Q_1 PASS!
        return {"conj-bn32", -107, "sq-f", 19.5, 19.0, 25.0, 23.0, 12, 12, 16, 200000, 90.0, PolyMode::Conj24, 0.0};
    }
    if (name == "conj-bn35") {
        return {"conj-bn35", 173, "sq-f", 20.0, 19.5, 25.5, 23.5, 12, 12, 16, 280000, 90.0, PolyMode::Conj24, 0.0};
    }
    if (name == "conj-bn38") {
        return {"conj-bn38", -293, "sq-f", 20.5, 20.0, 26.0, 24.0, 12, 12, 16, 380000, 90.0, PolyMode::Conj24, 0.0};
    }
    if (name == "conj-bn42") {
        return {"conj-bn42", -559, "sq-f", 21.0, 20.5, 26.5, 24.5, 12, 12, 16, 520000, 90.0, PolyMode::Conj24, 0.0};
    }
    if (name == "conj-bn44") {
        return {"conj-bn44", 811, "sq-f", 21.5, 21.0, 27.0, 25.0, 12, 12, 16, 680000, 90.0, PolyMode::Conj24, 0.0};
    }
    if (name == "conj-bn48") {
        return {"conj-bn48", 1951, "sq-f", 22.0, 21.5, 27.5, 25.5, 12, 12, 16, 900000, 90.0, PolyMode::Conj24, 0.0};
    }
    throw std::runtime_error("Unknown preset: " + name +
        " (expected: smoke-bn35, fast-bn48, med-bn56, laptop-bn64, target-bn80, "
        "conj-bn32, conj-bn35, conj-bn38, conj-bn42, conj-bn44, conj-bn48)");
}

// Auto-parameterizer for arbitrary user-supplied --u seed
inline SievePreset auto_preset_for_u(i64 u_seed) {
    if (u_seed == 173) return get_preset_by_name("smoke-bn35");
    if (u_seed == 1951) return get_preset_by_name("fast-bn48");
    if (u_seed == 7307) return get_preset_by_name("med-bn56");
    if (u_seed == 25663) return get_preset_by_name("laptop-bn64");
    if (u_seed == 360387) return get_preset_by_name("target-bn80");

    double au = std::abs(static_cast<double>(u_seed));
    double log2_p = std::log2(36.0) + 4.0 * std::log2(std::max(2.0, au));
    SievePreset sp;
    sp.name = "custom-u" + std::to_string(u_seed);
    sp.u_seed = u_seed;
    sp.sieve_mode = "sq-f";
    if (log2_p <= 40.0) {
        sp.log2_Bg = 14.5; sp.log2_Bf = 15.5; sp.log2_Lg = 18.5; sp.log2_Lf = 19.5;
        sp.r6_sq = 12; sp.m_req = 7500;
    } else if (log2_p <= 52.0) {
        sp.log2_Bg = 15.5; sp.log2_Bf = 16.5; sp.log2_Lg = 19.5; sp.log2_Lf = 20.5;
        sp.r6_sq = 15; sp.m_req = 15000;
    } else if (log2_p <= 60.0) {
        sp.log2_Bg = 16.5; sp.log2_Bf = 17.5; sp.log2_Lg = 20.5; sp.log2_Lf = 21.5;
        sp.r6_sq = 18; sp.m_req = 28000;
    } else if (log2_p <= 68.0) {
        sp.log2_Bg = 18.0; sp.log2_Bf = 19.0; sp.log2_Lg = 22.5; sp.log2_Lf = 23.5;
        sp.r6_sq = 14; sp.m_req = 89000;
    } else if (log2_p <= 74.0) {
        sp.log2_Bg = 19.5; sp.log2_Bf = 21.0; sp.log2_Lg = 24.0; sp.log2_Lf = 25.5;
        sp.r6_sq = 16; sp.m_req = 260000;
    } else {
        sp.log2_Bg = 21.5; sp.log2_Bf = 23.0; sp.log2_Lg = 25.5; sp.log2_Lf = 27.0;
        sp.r6_sq = 17; sp.m_req = 789000;
    }
    return sp;
}

struct BNParams {
    i64 u = 0;
    PolyMode poly_mode = PolyMode::Special48;
    i64 g_c1 = 1; // Leading coeff of g(X) = g_c1*X^2 - g_c0*tau0
    i64 g_c0 = 0; // Constant coeff of g(X) = g_c1*X^2 - g_c0*tau0
    u128 mu_p = 0; // g_c0 * g_c1^{-1} mod p (so X^2 == mu_p * tau0 mod p)
    std::vector<u64> ramified_g_primes; // Odd-valuation ramified primes > 7 dividing g_c1*g_c0 (vlog == 0)

    u128 p = 0;
    u128 r = 0;
    u128 t = 0;
    u128 omega12 = 0; // p mod r = 6*u^2 mod r
    u64 b_curve = 0;
    EcPointFp G1;
    bool eta_case_a = true; // true iff p % 7 in {2, 5} (eta -> eta^2 - 2)
    int s_p1 = 1;           // +1 or -1: Gamma_12(X) = s_p1 * phi * X
    int f_K_r = 1;          // residue degree of r in K_{6,35}^+
    double log2_p = 0.0;
    double log2_r = 0.0;
    Mont128 mont_p;
    Mont128 mont_r;

    bool is_ramified_g_prime(u64 ell) const {
        for (u64 q : ramified_g_primes) {
            if (q == ell) return true;
        }
        return false;
    }

    int sm_ambient_dim() const {
        return (poly_mode == PolyMode::Conj24) ? 2 : 4;
    }

    void init(i64 u_seed, PolyMode pm = PolyMode::Special48) {
        u = u_seed;
        poly_mode = pm;
        ramified_g_primes.clear();
        if (u == 0) throw std::runtime_error("u must be non-zero");
        i128 u1 = u;
        i128 u2 = u1 * u1;
        i128 u3 = u2 * u1;
        i128 u4 = u2 * u2;
        i128 pv = 36 * u4 + 36 * u3 + 24 * u2 + 6 * u1 + 1;
        i128 rv = 36 * u4 + 36 * u3 + 18 * u2 + 6 * u1 + 1;
        i128 tv = 6 * u2 + 1;
        if (pv <= 0 || rv <= 0) throw std::runtime_error("Invalid BN seed u");
        p = static_cast<u128>(pv);
        r = static_cast<u128>(rv);
        t = static_cast<u128>(tv);

        if (!is_prime_u128(p)) {
            throw std::runtime_error("P_BN(u)=" + to_string_u128(p) + " is NOT prime!");
        }
        if (!is_prime_u128(r)) {
            throw std::runtime_error("R_BN(u)=" + to_string_u128(r) + " is NOT prime!");
        }
        u64 pm12 = static_cast<u64>(p % 12);
        u64 pm5  = static_cast<u64>(p % 5);
        u64 pm7  = static_cast<u64>(p % 7);
        if (pm12 != 7) {
            throw std::runtime_error("K_{6,35}^+ compatibility failed: p % 12 = " +
                std::to_string(pm12) + " != 7 (need odd u with p % 4 == 3)");
        }
        if (pm5 != 2 && pm5 != 3) {
            throw std::runtime_error("K_{6,35}^+ inertia failed: p % 5 = " +
                std::to_string(pm5) + " not in {2, 3}");
        }
        if (pm7 < 2 || pm7 > 5) {
            throw std::runtime_error("K_{6,35}^+ inertia failed: p % 7 = " +
                std::to_string(pm7) + " not in {2, 3, 4, 5}");
        }

        mont_p.init(p);
        mont_r.init(r);
        omega12 = p % r;
        // Verify Phi_12(omega12) == 0 mod r and omega12^6 == -1 mod r
        u128 w2 = mont_r.mul_std(omega12, omega12);
        u128 w4 = mont_r.mul_std(w2, w2);
        u128 w6 = mont_r.mul_std(w4, w2);
        if (mont_r.add_raw(mont_r.sub_raw(w4, w2), 1) != 0 || w6 != r - 1) {
            throw std::runtime_error("omega12 primitive 12th root verification failed!");
        }

        // Configure polynomial pair g(X) = g_c1*X^2 - g_c0*tau0 and mu_p = g_c0 / g_c1 mod p
        auto mod_p_signed = [&](i128 val) -> u128 {
            i128 rem = val % static_cast<i128>(p);
            if (rem < 0) rem += static_cast<i128>(p);
            return static_cast<u128>(rem);
        };

        if (poly_mode == PolyMode::Special48) {
            g_c1 = 1;
            g_c0 = u;
            mu_p = mod_p_signed(u);
        } else {
            // Eisenstein Degree-24 Conjugation:
            //   c1 = 2*|u| > 0, c0 = 6u^2 + (2u if u>0 else 4u) + 1 > 0
            //   Exact BN identity: c0^2 + c0*c1 + c1^2 == P_BN(u) == p
            //   L_g = K[X]/(c1*X^2 - c0*tau0) is ALWAYS totally complex (CM => 0 g-SM!)
            //   L_f = K[X]/(X^4 + tau0*X^2 + tau0^2) is monic degree-24 (2-SM / 1-SM!)
            i128 c1_128 = (u > 0) ? (2 * u1) : (-2 * u1);
            i128 c0_128 = (u > 0) ? (6 * u2 + 2 * u1 + 1) : (6 * u2 + 4 * u1 + 1);
            if (c0_128 * c0_128 + c0_128 * c1_128 + c1_128 * c1_128 != pv) {
                throw std::runtime_error("Conj24 Eisenstein identity c0^2+c0*c1+c1^2 == p failed!");
            }
            g_c1 = static_cast<i64>(c1_128);
            g_c0 = static_cast<i64>(c0_128);
            u128 c0_p = mod_p_signed(c0_128);
            u128 c1_p = mod_p_signed(c1_128);
            mu_p = mont_p.mul_std(c0_p, mont_p.inv_prime_std(c1_p));
            // Verify mu_p^2 + mu_p + 1 == 0 (mod p)
            u128 mu2 = mont_p.mul_std(mu_p, mu_p);
            if (mont_p.add_raw(mont_p.add_raw(mu2, mu_p), 1) != 0) {
                throw std::runtime_error("Conj24 common-root verification mu^2 + mu + 1 == 0 mod p failed!");
            }
        }

        // Factor |g_c1| and |g_c0| to verify odd valuation on all f_K=1 primes > 7 (ramified => vlog == 0)
        auto record_ramified = [&](u64 val) {
            if (val <= 1) return;
            std::vector<u64> facs;
            u64 tmp = val;
            for (u64 d = 2; d <= 1000 && d * d <= tmp; d += (d == 2 ? 1 : 2)) {
                while (tmp % d == 0) { facs.push_back(d); tmp /= d; }
            }
            if (tmp > 1) {
                if (!factor_smooth_u128(tmp, tmp, facs, 20000)) {
                    throw std::runtime_error("Failed to factor g_c0/g_c1 for ramification check!");
                }
            }
            std::sort(facs.begin(), facs.end());
            for (size_t i = 0; i < facs.size(); ) {
                u64 ell = facs[i];
                size_t j = i;
                while (j < facs.size() && facs[j] == ell) ++j;
                size_t mult = j - i;
                i = j;
                if (ell <= 7) continue;
                u64 m5 = ell % 5, m7 = ell % 7;
                bool fk1 = (m5 == 1 || m5 == 4) && (m7 == 1 || m7 == 6);
                if (fk1 && (mult % 2 == 0)) {
                    throw std::runtime_error(
                        "Unsupported BN seed for " + poly_mode_name(poly_mode) +
                        ": f_K=1 prime ell=" + std::to_string(ell) + " divides g_c0*g_c1 to an EVEN power!"
                    );
                }
                if (!is_ramified_g_prime(ell)) ramified_g_primes.push_back(ell);
            }
        };
        record_ramified(static_cast<u64>(std::abs(g_c1)));
        record_ramified(static_cast<u64>(std::abs(g_c0)));

        // Auto-detect minimal curve constant b >= 1 with #E_b(F_p) == r
        bool found_b = false;
        for (u64 b = 1; b <= 500 && !found_b; ++b) {
            for (u64 x = 1; x <= 500; ++x) {
                u128 rhs = (mont_p.mul_std(mont_p.mul_std(x, x), x) + b) % p;
                if (rhs == 0) continue;
                u128 y = 0;
                if (sqrt_mod_p_3mod4(rhs, mont_p, y)) {
                    EcPointFp P{x, y, false};
                    if (ec_mul_fp(r, P, mont_p).inf) {
                        b_curve = b;
                        G1 = P;
                        found_b = true;
                    }
                    break;
                }
            }
        }
        if (!found_b) throw std::runtime_error("Failed to auto-detect BN curve constant b!");

        // Dynamic Frobenius Gamma_12 sign s_{P,1}: (mu_p * tau0)^((p-1)/2) mod p == s_{P,1} * phi
        eta_case_a = (pm7 == 2 || pm7 == 5);
        u128 mu_m = mont_p.to_mont(mu_p);
        u128 neg3_m = mont_p.to_mont(p - 3);
        K6u128 mutau_m = {
            mont_p.mul_mont(mu_m, neg3_m), 0, 0,
            mu_m, 0, 0
        };
        K6u128 res_m = k6_pow_mont(mutau_m, (p - 1) >> 1, mont_p);
        K6u128 res;
        for (int i = 0; i < 6; ++i) res[i] = mont_p.from_mont(res_m[i]);
        if (res[0] == 0 && res[1] == 0 && res[2] == 0 && res[4] == 0 && res[5] == 0) {
            if (res[3] == 1) s_p1 = 1;
            else if (res[3] == p - 1) s_p1 = -1;
            else throw std::runtime_error("Unexpected s_{P,1} value at phi coordinate!");
        } else {
            throw std::runtime_error("Dynamic Frobenius (mu_p*tau0)^((p-1)/2) is not +-phi!");
        }

        // Residue degree f_K(r)
        int f2 = (r % 5 == 1 || r % 5 == 4) ? 1 : 2;
        int f3 = (r % 7 == 1 || r % 7 == 6) ? 1 : 3;
        f_K_r = f2 * f3;

        log2_p = std::log2(static_cast<double>(p));
        log2_r = std::log2(static_cast<double>(r));
    }

    // Deterministic zero-oracle challenge point Q_1 via SHA-256 hash-to-curve
    EcPointFp hash_to_curve_challenge(const std::string& domain_sep = "") const {
        std::string base = domain_sep.empty()
            ? ("ZKNOX-BN-FILTERING-POC-u=" + std::to_string(u))
            : domain_sep;
        for (u32 ctr = 0; ctr < 100000; ++ctr) {
            std::string msg = base + ":" + std::to_string(ctr);
            auto h = Sha256::digest(msg);
            u128 x = 0;
            for (int i = 0; i < 16; ++i) x = (x << 8) | h[i];
            x %= p;
            if (x == 0) continue;
            u128 rhs = (mont_p.mul_std(mont_p.mul_std(x, x), x) + b_curve) % p;
            if (rhs == 0) continue;
            u128 y = 0;
            if (sqrt_mod_p_3mod4(rhs, mont_p, y)) {
                EcPointFp Q{x, y, false};
                if (ec_mul_fp(r, Q, mont_p).inf && Q != G1) return Q;
            }
        }
        throw std::runtime_error("hash_to_curve_challenge failed");
    }
};

// Dispatch exact g-side and f-side tower norms according to bp.poly_mode
inline Int320 norm_g_for_bp(const K6i64& a0, const K6i64& a1, const BNParams& bp) {
    return norm_g_int320(a0, a1, bp.g_c1, bp.g_c0);
}

inline Int320 norm_f_for_bp(const K6i64& a0, const K6i64& a1, const BNParams& bp) {
    return (bp.poly_mode == PolyMode::Conj24)
        ? norm_f_conj24_int320(a0, a1)
        : norm_f_int320(a0, a1);
}

} // namespace bn80
