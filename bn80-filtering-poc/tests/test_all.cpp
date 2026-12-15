#include "bn_params.hpp"
#include "cyc_ring.hpp"
#include "descent_dlp.hpp"
#include "factor_base.hpp"
#include "filter_upsge.hpp"
#include "int_wide.hpp"
#include "k635_ring.hpp"
#include "linalg_bw.hpp"
#include "lll_12d.hpp"
#include "pairing_bn.hpp"
#include "schirokauer.hpp"
#include "sieve_mitm.hpp"
#include "telemetry.hpp"

#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

using namespace bn80;

static void check(bool cond, const std::string& msg) {
    if (!cond) throw std::runtime_error("TEST FAILED: " + msg);
}

// 1. Test Mont128, Mont192, and Int320 on 1,000 random BN80 240+ bit norms
static void test_wide_arithmetic_and_int320_norm() {
    BNParams bp;
    bp.init(360387); // BN80

    // Test Mont128 against direct u128 arithmetic on random values mod p and mod r
    std::mt19937_64 rng(123456);
    for (int i = 0; i < 200; ++i) {
        u128 a = ((static_cast<u128>(rng()) << 64) | rng()) % bp.r;
        u128 b = ((static_cast<u128>(rng()) << 64) | rng()) % bp.r;
        u128 ab = bp.mont_r.mul_std(a, b);
        u128 ba = bp.mont_r.mul_std(b, a);
        check(ab == ba, "Mont128 commutativity");
        if (a != 0) {
            u128 inv_a = bp.mont_r.inv_prime_std(a);
            check(bp.mont_r.mul_std(a, inv_a) == 1, "Mont128 inverse");
        }
    }

    // Test Mont192 mod r^2: (a * b) mod r == (a mod r) * (b mod r) mod r, and inverse of 36
    UInt192 r2 = UInt192::mul_u128(bp.r, bp.r);
    Mont192 mr2(r2);
    for (int i = 0; i < 100; ++i) {
        u128 a = ((static_cast<u128>(rng()) << 64) | rng()) % bp.r;
        u128 b = ((static_cast<u128>(rng()) << 64) | rng()) % bp.r;
        UInt192 prod = mr2.from_mont(mr2.mul(mr2.to_mont(UInt192(a)), mr2.to_mont(UInt192(b))));
        u128 q = 0, rem = 0;
        UInt192::divmod_u128(prod, bp.r, q, rem);
        check(rem == bp.mont_r.mul_std(a, b), "Mont192 mod r consistency");
    }

    // Test Int320 2-step tower norm on 1,000 random BN80 vectors (reaching 220-260 bits!)
    // Cross-check exact residue of |N_f(a0, a1)| mod 1000000007 against independent K_6 mod q determinant!
    constexpr u64 Q_CHK = 1000000007ULL;
    auto k6_norm_mod_q = [&](const K6u64& a, u64 q) -> u64 {
        // 6x6 Gauss determinant of multiplication matrix mod q
        u64 M[6][6];
        for (int j = 0; j < 6; ++j) {
            K6u64 ej{}; ej[j] = 1;
            K6u64 col = k6_mul_mod_u64(a, ej, q);
            for (int i = 0; i < 6; ++i) M[i][j] = col[i];
        }
        u64 det = 1;
        for (int c = 0; c < 6; ++c) {
            int piv = -1;
            for (int r = c; r < 6; ++r) if (M[r][c] != 0) { piv = r; break; }
            if (piv == -1) return 0;
            if (piv != c) {
                for (int k = c; k < 6; ++k) std::swap(M[c][k], M[piv][k]);
                det = (q - det) % q;
            }
            det = mul_mod_u64(det, M[c][c], q);
            u64 invp = pow_mod_u64(M[c][c], q - 2, q);
            for (int r = c + 1; r < 6; ++r) {
                if (M[r][c] != 0) {
                    u64 f = mul_mod_u64(M[r][c], invp, q);
                    for (int k = c; k < 6; ++k) {
                        u64 sub = mul_mod_u64(f, M[c][k], q);
                        M[r][k] = (M[r][k] >= sub) ? (M[r][k] - sub) : (M[r][k] + q - sub);
                    }
                }
            }
        }
        return det;
    };

    int max_bits_seen = 0;
    for (int t = 0; t < 1000; ++t) {
        K6i64 a0, a1;
        for (int i = 0; i < 6; ++i) {
            a0[i] = static_cast<i64>(rng() % 71) - 35;
            a1[i] = static_cast<i64>(rng() % 71) - 35;
        }
        Int320 nf = norm_f_int320(a0, a1);
        max_bits_seen = std::max(max_bits_seen, nf.bit_length());

        // Independent mod Q_CHK resultant + 6x6 determinant
        auto red = [&](i64 v) -> u64 {
            i64 r = v % static_cast<i64>(Q_CHK);
            return static_cast<u64>(r < 0 ? r + static_cast<i64>(Q_CHK) : r);
        };
        K6u64 A0, A1, T1;
        for (int i = 0; i < 6; ++i) {
            A0[i] = red(a0[i]); A1[i] = red(a1[i]); T1[i] = red(TAU0_K6[i]);
        }
        auto add6 = [&](const K6u64& x, const K6u64& y) -> K6u64 {
            return {(x[0]+y[0])%Q_CHK, (x[1]+y[1])%Q_CHK, (x[2]+y[2])%Q_CHK,
                    (x[3]+y[3])%Q_CHK, (x[4]+y[4])%Q_CHK, (x[5]+y[5])%Q_CHK};
        };
        auto sc6 = [&](const K6u64& x, u64 s) -> K6u64 {
            return {mul_mod_u64(x[0],s,Q_CHK), mul_mod_u64(x[1],s,Q_CHK), mul_mod_u64(x[2],s,Q_CHK),
                    mul_mod_u64(x[3],s,Q_CHK), mul_mod_u64(x[4],s,Q_CHK), mul_mod_u64(x[5],s,Q_CHK)};
        };
        K6u64 x = k6_mul_mod_u64(A0, A0, Q_CHK);
        K6u64 y = k6_mul_mod_u64(T1, k6_mul_mod_u64(A1, A1, Q_CHK), Q_CHK);
        K6u64 y2 = k6_mul_mod_u64(y, y, Q_CHK);
        K6u64 y3 = k6_mul_mod_u64(y2, y, Q_CHK);
        K6u64 y4 = k6_mul_mod_u64(y2, y2, Q_CHK);
        K6u64 acc = add6(sc6(x, 36), sc6(y, 36));
        acc = add6(k6_mul_mod_u64(acc, x, Q_CHK), sc6(y2, 24));
        acc = add6(k6_mul_mod_u64(acc, x, Q_CHK), sc6(y3, 6));
        acc = add6(k6_mul_mod_u64(acc, x, Q_CHK), y4);
        u64 det_q = k6_norm_mod_q(acc, Q_CHK);
        u64 nf_q = nf.mod_u64(Q_CHK);
        check(nf_q == det_q || nf_q == (Q_CHK - det_q) % Q_CHK, "Int320 2-step tower norm mismatch!");
    }
    check(max_bits_seen >= 240, "Expected 240+ bit Int320 norms on BN80 test vectors!");
    std::cout << "  [PASS] Wide arithmetic & Int320 2-step tower norm (1,000 BN80 vectors, max="
              << max_bits_seen << "b)\n";
}

// 2. Test Z[zeta_12] units, Dual-Eisenstein min-L1 decomposition, and Q_HASH C_12 invariance
static void test_cyc_ring_and_qhash() {
    BNParams bp;
    bp.init(360387);
    const auto& ut = cyc_units();
    for (int i = 0; i < 36; ++i) {
        CycVal prod = ut.units[i] * ut.inv_units[i];
        check(prod == CycVal(1, 0, 0, 0), "36-unit inverse identity");
        if (i < 12) check(ut.find_unit12(ut.units[i]) == i, "12-unit lookup");
        check(ut.find_unit36(ut.units[i]) == i, "36-unit lookup");
    }

    // Verify Dual-Eisenstein bucket decomposition evaluates identically mod r
    std::mt19937_64 rng(777);
    for (int t = 0; t < 200; ++t) {
        CycVal v(
            static_cast<i64>(rng() % 41) - 20,
            static_cast<i64>(rng() % 41) - 20,
            static_cast<i64>(rng() % 41) - 20,
            static_cast<i64>(rng() % 41) - 20
        );
        auto bkts = v.to_tgcsr_buckets();
        CycVal recon(0, 0, 0, 0);
        i64 l1_sum = 0;
        for (int b = 0; b < 12; ++b) {
            l1_sum += bkts[b];
            CycVal zb = CycVal::zeta_pow(b);
            for (int k = 0; k < 4; ++k) recon.c[k] += bkts[b] * zb.c[k];
        }
        check(recon == v && l1_sum == v.l1_norm(), "Dual-Eisenstein TG-CSR bucket identity");
    }

    // Verify Q_HASH projective key is invariant under K_6 units (phi, eta) and Gamma_12, and rejects subfields
    K6i64 a0 = {3, -2, 5, 1, -4, 2};
    K6i64 a1 = {2, 1, -3, 4, 1, -2};
    ProjKey k_base;
    check(compute_projective_c12_key(a0, a1, bp.eta_case_a, bp.s_p1, k_base), "Valid generic Q_HASH key");

    // Multiply by fundamental unit phi = [0,0,0,1,0,0]
    K6i128 p_a0 = k6_mul(to_k6i128(a0), to_k6i128(PHI_K6));
    K6i128 p_a1 = k6_mul(to_k6i128(a1), to_k6i128(PHI_K6));
    K6i64 pa0{}, pa1{};
    for (int i = 0; i < 6; ++i) { pa0[i] = static_cast<i64>(p_a0[i]); pa1[i] = static_cast<i64>(p_a1[i]); }
    ProjKey k_unit;
    check(compute_projective_c12_key(pa0, pa1, bp.eta_case_a, bp.s_p1, k_unit), "Unit-scaled key");
    check(k_unit == k_base, "Q_HASH unit invariance");

    // Subfield element in Q(phi)[X] must be rejected (< 12 orbit)
    K6i64 sub0 = {3, 0, 0, 5, 0, 0}, sub1 = {1, 0, 0, -2, 0, 0};
    ProjKey k_sub;
    int orb = 0;
    check(!compute_projective_c12_key(sub0, sub1, bp.eta_case_a, bp.s_p1, k_sub, &orb) && orb < 12,
          "Subfield degeneracy rejection");

    std::cout << "  [PASS] Z[zeta_12] 36-unit ring, Dual-Eisenstein min-L1, & Q_HASH invariance\n";
}

// 3. Test Direct-Array MITM Siever bit-exactness across >262,144 cells and 50 prime ideals
static void test_mitm_sieve_exactness() {
    BNParams bp;
    bp.init(173); // smoke-bn35
    FactorBase fb;
    fb.build(bp, 1 << 14, 1 << 15, 1 << 18, 1 << 19);

    auto sqs = FactorBase::generate_f_special_qs(bp, 1000, 50000, 1);
    check(!sqs.empty(), "Need at least 1 special-q for MITM exactness test");
    auto basis = build_special_q_lattice_12d(sqs[0].q, sqs[0].w, sqs[0].e, sqs[0].rX);

    // Take first 50 unfolded g-side prime ideals
    std::vector<GSideIdeal> ideals(fb.g_unfolded.begin(), fb.g_unfolded.begin() + std::min<size_t>(50, fb.g_unfolded.size()));
    u32 max_ell = ideals.back().ell;

    // R_6^2 = 5 => N_in = 853, N_out = 427 (426 non-origin) => 363,378 > 262,144 cells!
    Ball6D ball_in, ball_out;
    ball_in.build(5, false);
    ball_out.build(5, true);
    const size_t n_in = ball_in.pts.size();
    const size_t n_out = ball_out.pts.size();
    const size_t n_cells = (n_out - 1) * n_in;
    check(n_cells >= 262144, "Expected >= 262,144 cells for MITM exactness test");

    auto mitm_scores = mitm_score_box_exact_test(basis, ball_in, ball_out, ideals, max_ell);

    // Brute-force independent verification: directly evaluate (a0 + a1*r_X) mod (ell, phi-w, eta-e) == 0
    std::vector<uint8_t> brute_scores(n_out * n_in, 0);
    for (size_t v = 1; v < n_out; ++v) {
        K6i64 o0{}, o1{};
        for (int d = 0; d < 6; ++d) {
            if (ball_out.pts[v][d] != 0) {
                i64 z = ball_out.pts[v][d];
                for (int i = 0; i < 6; ++i) { o0[i] += z * basis[6 + d][i]; o1[i] += z * basis[6 + d][6 + i]; }
            }
        }
        for (size_t u = 0; u < n_in; ++u) {
            K6i64 a0 = o0, a1 = o1;
            for (int d = 0; d < 6; ++d) {
                if (ball_in.pts[u][d] != 0) {
                    i64 z = ball_in.pts[u][d];
                    for (int i = 0; i < 6; ++i) { a0[i] += z * basis[d][i]; a1[i] += z * basis[d][6 + i]; }
                }
            }
            int acc = 0;
            for (const auto& id : ideals) {
                u64 v0 = eval_k6_fk1(to_k6i128(a0), id.ell, id.w, id.e);
                u64 v1 = eval_k6_fk1(to_k6i128(a1), id.ell, id.w, id.e);
                if ((v0 + mul_mod_u64(v1, id.rX, id.ell)) % id.ell == 0) {
                    acc += id.logp;
                    if (acc > 255) acc = 255;
                }
            }
            brute_scores[v * n_in + u] = static_cast<uint8_t>(acc);
        }
    }

    u64 mismatches = 0;
    for (size_t v = 1; v < n_out; ++v) {
        for (size_t u = 0; u < n_in; ++u) {
            if (mitm_scores[v * n_in + u] != brute_scores[v * n_in + u]) ++mismatches;
        }
    }
    check(mismatches == 0, "MITM sieve score mismatch count = " + std::to_string(mismatches));
    std::cout << "  [PASS] MITM sieve bit-exactness (" << n_cells
              << " cells x " << ideals.size() << " ideals: 0 mismatches)\n";
}

// 4. Stage 2 (3-Regime UP-SGE Ablation + Planted-Kernel) & Stage 3 (80-bit TG-CSR Block Wiedemann)
//    Live verification over BN80's exact 80-bit r = 607267686187888092320869!
static void test_stage2_upsge_and_stage3_bw_bn80() {
    auto t0 = std::chrono::steady_clock::now();
    BNParams bp;
    bp.init(360387); // target-bn80 (80-bit r!)

    // Generate a realistic Zipf-1/(p ln p) C_12-folded STNFS matrix with planted dim=3 (1 DLP + 2 pure-f gauge)
    auto syn = generate_zipf_c12_benchmark_matrix(bp, 3200, 180, 320, 600, 1000, 0xB807E57ULL);

    FilterOutput fo = run_stage2_sge_on_matrix(
        bp, syn.ideals, syn.rows, syn.sm_cols, syn.B_g, syn.B_f, 90.0, true
    );

    check(fo.tel.planted_kernel_pass, "Planted-kernel SGE invariance failed");
    check(fo.tel.sge_12unit.non_cyc_pct == 0.0, "12-unit UP-SGE must have 0.000% non-cyclotomic fallback");
    check(fo.tel.sge_12unit.post_cols > 0 && fo.tel.sge_12unit.post_cols < fo.tel.cols_2core,
          "UP-SGE failed to compress 2-core");

    i64 col_delta = static_cast<i64>(fo.tel.sge_12unit.post_cols)
                  - static_cast<i64>(fo.tel.sge_fr_unrestricted.post_cols);
    double col_delta_pct = 100.0 * static_cast<double>(col_delta)
                         / static_cast<double>(fo.tel.sge_fr_unrestricted.post_cols);

    // Run full Stage 3: 80-bit TG-CSR Block Wiedemann (4-SM dim=3 audit + 2-SM dim=1 solve + back-sub)
    LinalgResult lr = run_stage3_linalg_bw(bp, fo, 0, true);

    check(lr.dim_4sm == 3, "4-SM augmented nullspace dim must be 3 (got " + std::to_string(lr.dim_4sm) + ")");
    check(lr.pure_f_gauge_count == 2,
          "Expected exactly 2 pure-f gauge vectors (got " + std::to_string(lr.pure_f_gauge_count) + ")");
    check(lr.residual_4sm_pass, "4-SM full 2-core residual check failed");
    check(lr.dim_2sm == 1, "2-SM gauge-fixed nullspace dim must be 1");
    check(lr.residual_2core_pass && lr.contradictions == 0, "Full unreduced 2-core residual check failed");

    // Verify 100% bit-exact recovery of the planted secret DLP virtual logs mod 80-bit r!
    std::unordered_map<IdealKey, u128, IdealKeyHash> planted_map;
    planted_map.reserve(syn.ideals.size() * 2);
    for (size_t i = 0; i < syn.ideals.size(); ++i) {
        planted_map[syn.ideals[i]] = syn.planted_dlp_vlogs[i];
    }
    const Mont128& mr = bp.mont_r;
    u128 p0 = planted_map.at(fo.cols_2core_ideals[0]);
    u128 r0 = lr.vlogs_2core[0];
    check(r0 != 0, "Recovered vlog[0] is zero");
    u128 scale = mr.mul_std(p0, mr.inv_prime_std(r0));
    for (size_t c = 0; c < fo.cols_2core_ideals.size(); ++c) {
        u128 expected = planted_map.at(fo.cols_2core_ideals[c]);
        u128 got = mr.mul_std(lr.vlogs_2core[c], scale);
        check(got == expected, "Back-substituted vlog mismatch at 2-core col " + std::to_string(c));
    }
    for (int k = 0; k < 2; ++k) {
        u128 got_sm = mr.mul_std(lr.sm_weights[k], scale);
        check(got_sm == syn.planted_dlp_sm[k], "Recovered SM weight mismatch at idx " + std::to_string(k));
    }

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "  [PASS] Stage 2 UP-SGE ablation & Stage 3 80-bit TG-CSR Block Wiedemann ("
              << fo.tel.rows_2core << "x" << fo.tel.cols_2core << " -> "
              << fo.tel.sge_12unit.post_rows << "x" << fo.tel.sge_12unit.post_cols
              << ", " << std::fixed << std::setprecision(2) << fo.tel.sge_12unit.col_ratio << "x, "
              << "delta vs F_r=" << (col_delta >= 0 ? "+" : "") << std::setprecision(3) << col_delta_pct << "%, "
              << "L1/L0=" << fo.tel.sge_12unit.l1_over_l0
              << ", 4SM=dim3 [2 pure-f], 2SM=dim1, 100% planted vlogs exact mod 80b r in "
              << std::setprecision(2) << sec << "s)\n";
}

// 5. Stage 4 Algebra: Pairing Bilinearity, Mod-r^2 L_f SM Rank=4, & Theorem 3.1 12D Bootstrap Lattice
static void test_stage4_pairing_sm_and_bootstrap() {
    const i64 test_us[3] = {173, 1951, 360387}; // smoke-bn35, fast-bn48, target-bn80
    for (i64 u : test_us) {
        BNParams bp;
        bp.init(u);

        // (a) Mod-r^2 L_f Schirokauer ambient rank == 4 & pivots == [6, 18, 30, 42]
        SchirokauerEngine sm_eng;
        sm_eng.init(bp);
        std::vector<std::array<u128, 48>> sm_rows;
        for (int k = 1; k <= 8; ++k) {
            K6i64 a0 = {k + 2, -k, 1, 3 - k, k % 3, -1};
            K6i64 a1 = {1, k, -1, 2, -k + 1, 1};
            sm_rows.push_back(sm_eng.compute_sm_48(a0, a1));
        }
        auto pivs = sm_eng.detect_pivots(sm_rows);
        check(pivs.size() == 4 && pivs[0] == 6 && pivs[1] == 18 && pivs[2] == 30 && pivs[3] == 42,
              "SM pivots != [6, 18, 30, 42] for u=" + std::to_string(u));

        // (b) Reduced Tate pairing bilinearity & non-degeneracy
        PairingEngine pe;
        pe.init(bp);
        u128 k_sec = 0x123456789ULL % (bp.r - 2) + 2;
        EcPointFp Q1 = ec_mul_fp(k_sec, bp.G1, bp.mont_p);
        Fp12Elem g_T = pe.tate_pairing(bp.G1);
        Fp12Elem h_T = pe.tate_pairing(Q1);
        Fp12Elem g_Tk = pe.fp12_pow_u128(g_T, k_sec);
        check(h_T == g_Tk, "Pairing bilinearity e([k]G1, Q2) == e(G1, Q2)^k failed");

        // (c) Theorem 3.1 F_{p^6}^*-projective 12D LLL bootstrap identity:
        //     Construct L_proj(h_T), LLL-reduce, take shortest vector (a0, a1), and verify
        //     ((a0 + a1*X) mod p)^{(p^12 - 1)/r} == h_T^{(p^12 - 1)/r} in G_T!
        const Mont128& mp = bp.mont_p;
        K6u128 r_tgt_m = k6_mul_mont(h_T.c0, pe.k6_inv_fp6(h_T.c1), mp);
        auto center_p = [&](u128 v_std) -> i128 {
            return (v_std > bp.p / 2) ? (static_cast<i128>(v_std) - static_cast<i128>(bp.p))
                                      : static_cast<i128>(v_std);
        };
        Basis12 B{};
        for (int j = 0; j < 6; ++j) B[j][j] = static_cast<i128>(bp.p);
        for (int j = 0; j < 6; ++j) {
            K6u128 ej{}; ej[j] = mp.r_mod;
            K6u128 col_m = k6_mul_mont(r_tgt_m, ej, mp);
            for (int i = 0; i < 6; ++i) B[6 + j][i] = center_p(mp.from_mont(col_m[i]));
            B[6 + j][6 + j] = 1;
        }
        double u_q = std::pow(static_cast<double>(std::abs(bp.u)), 0.25);
        Embedding12D emb(1.0 / u_q, u_q);
        lll_reduce_12d(B, emb, 0.99, 12000);

        Fp12Elem lift{};
        for (int i = 0; i < 6; ++i) {
            i128 c0 = B[0][i] % static_cast<i128>(bp.p);
            if (c0 < 0) c0 += static_cast<i128>(bp.p);
            i128 c1 = B[0][6 + i] % static_cast<i128>(bp.p);
            if (c1 < 0) c1 += static_cast<i128>(bp.p);
            lift.c0[i] = mp.to_mont(static_cast<u128>(c0));
            lift.c1[i] = mp.to_mont(static_cast<u128>(c1));
        }
        Fp12Elem lift_gt = pe.fp12_final_exp(lift);
        Fp12Elem h_gt = pe.fp12_final_exp(h_T);
        check(lift_gt == h_gt && lift_gt != pe.fp12_one(),
              "Theorem 3.1 projective 12D LLL bootstrap identity failed for u=" + std::to_string(u));
    }
    std::cout << "  [PASS] Stage 4 algebra: Pairing bilinearity, Mod-r^2 SM [6,18,30,42], & Theorem 3.1 12D bootstrap (BN35, BN48, BN80)\n";
}

// 6. Eisenstein Degree-24 Conjugation (--poly conj24) Algebra, SM24 Rank=2, Pairing, & Bootstrap
static void test_conj24_tower_algebra() {
    const i64 test_us[4] = {-107, 173, -559, 1951}; // BN32, BN35, BN42, BN48
    for (i64 u : test_us) {
        BNParams bp;
        bp.init(u, PolyMode::Conj24);
        check(bp.g_c1 > 0 && bp.g_c0 > 0, "Conj24 g_c1, g_c0 must be positive (totally complex L_g)");

        // (a) Mod-r^2 24D L_f Schirokauer ambient rank == 2 & pivots == [6, 18]
        SchirokauerEngine sm_eng;
        sm_eng.init(bp);
        check(sm_eng.deg_x == 4 && sm_eng.sm_dim == 2, "Conj24 SM engine must have deg_x=4, sm_dim=2");
        std::vector<std::array<u128, 48>> sm_rows;
        for (int k = 1; k <= 8; ++k) {
            K6i64 a0 = {k + 2, -k, 1, 3 - k, k % 3, -1};
            K6i64 a1 = {1, k, -1, 2, -k + 1, 1};
            sm_rows.push_back(sm_eng.compute_sm_48(a0, a1));
        }
        auto pivs = sm_eng.detect_pivots(sm_rows);
        check(pivs.size() == 2 && pivs[0] == 6 && pivs[1] == 18,
              "Conj24 SM24 pivots != [6, 18] for u=" + std::to_string(u));

        // (b) Reduced Tate pairing bilinearity in Conj24 F_{p^12} = O_{L_g}/(p)
        PairingEngine pe;
        pe.init(bp);
        u128 k_sec = 0x987654321ULL % (bp.r - 2) + 2;
        EcPointFp Q1 = ec_mul_fp(k_sec, bp.G1, bp.mont_p);
        Fp12Elem g_T = pe.tate_pairing(bp.G1);
        Fp12Elem h_T = pe.tate_pairing(Q1);
        check(h_T == pe.fp12_pow_u128(g_T, k_sec), "Conj24 pairing bilinearity failed");

        // (c) Verify FactorBase + sq-g special-q generation & exact divisibility on real lattice vectors!
        FactorBase fb;
        fb.build(bp, 4096, 4096, 16384, 16384);
        check(fb.fb_g_orbits > 10 && fb.fb_f_orbits_fk1 > 10 && fb.fb_f_orbits_fk2 == 0,
              "Conj24 FB orbit count / zero-f_K=2 invariant failed");
        auto sqg = FactorBase::generate_g_special_qs(bp, 2000, 16384, 16);
        check(!sqg.empty(), "Conj24 generate_g_special_qs returned empty");
        auto basis = build_special_q_lattice_12d(sqg[0].q, sqg[0].w, sqg[0].e, sqg[0].rX,
                                                 1.0 / std::sqrt(2.0), std::sqrt(2.0));
        for (int bi = 0; bi < 12; ++bi) {
            K6i64 a0{}, a1{};
            for (int i = 0; i < 6; ++i) { a0[i] = basis[bi][i]; a1[i] = basis[bi][6 + i]; }
            Int320 ng = norm_g_for_bp(a0, a1, bp);
            check(ng.mod_u64(sqg[0].q) == 0, "Conj24 sq-g lattice vector not divisible by q!");
        }
    }
        std::cout << "  [PASS] Conj24 Eisenstein degree-24 tower: algebra, SM24 [6,18], pairing, FB, & sq-g lattice (BN32..BN48)\n";
}

// ============================================================================
// Test 7: Conj24 2-SM Orphan-Column Invariance + Synthetic TG-CSR BW Regression
// ============================================================================
static void test_conj24_2sm_upsge_and_bw_regression() {
    BNParams bp;
    bp.init(-107, PolyMode::Conj24); // conj-bn32
    auto syn = generate_zipf_c12_benchmark_matrix(
        bp, 2400, 140, 120, 480, 360, 42ULL, 4096, 65536, 4096, 32768
    );
    FilterOutput fo = run_stage2_sge_on_matrix(
        bp, syn.ideals, syn.rows, syn.sm_cols, syn.B_g, syn.B_f, 90.0, true
    );
    check(fo.tel.planted_kernel_pass, "Conj24 seed-42 UP-SGE planted-kernel invariance failed!");
    LinalgResult lr = run_stage3_linalg_bw(bp, fo, 2);
    check(lr.dim_4sm == 2 && lr.pure_f_gauge_count == 1, "Conj24 2-SM expected dim=2 (1 DLP + 1 pure-f gauge)");
    check(lr.dim_2sm == 1 && lr.residual_2core_pass, "Conj24 1-SM gauge-fixed solve failed");
    std::cout << "  [PASS] Conj24 2-SM UP-SGE orphan-column guard & TG-CSR BW regression ("
              << fo.tel.rows_2core << "x" << fo.tel.cols_2core << " -> "
              << fo.tel.sge_12unit.post_rows << "x" << fo.tel.sge_12unit.post_cols
              << ", 2SM=dim2, 1SM=dim1)\n";
}

int main() {
    try {
        std::cout << "=== C_12-Folded STNFS & UP-SGE C++17 Verification Test Suite ===\n";
        test_wide_arithmetic_and_int320_norm();
        test_cyc_ring_and_qhash();
        test_mitm_sieve_exactness();
        test_stage2_upsge_and_stage3_bw_bn80();
        test_stage4_pairing_sm_and_bootstrap();
        test_conj24_tower_algebra();
        test_conj24_2sm_upsge_and_bw_regression();
        std::cout << "=== ALL C++17 UNIT & INTEGRATION TESTS PASSED ===\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "[TEST ERROR] " << ex.what() << "\n";
        return 1;
    }
}
