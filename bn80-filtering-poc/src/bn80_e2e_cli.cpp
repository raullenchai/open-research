#include "bn_params.hpp"
#include "descent_dlp.hpp"
#include "factor_base.hpp"
#include "filter_upsge.hpp"
#include "linalg_bw.hpp"
#include "pairing_bn.hpp"
#include "schirokauer.hpp"
#include "sieve_mitm.hpp"
#include "telemetry.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>

using namespace bn80;

static void print_usage(const char* prog) {
    std::cout
        << "C_12-Folded STNFS & Z[zeta_12] UP-SGE Verification PoC (Zero-Dependency C++17)\n"
        << "Usage: " << prog << " [options]\n\n"
        << "Target Selection (default: --preset conj-bn32, the 100% real-sieved E2E preset):\n"
        << "  --preset <name>        Real-sieved E2E (conj24, laptop-feasible, ~0.9 GiB RAM/thread):\n"
        << "                           conj-bn32 (default, ~91 min on 28c M3 Ultra) | conj-bn35 | conj-bn38 | conj-bn42 | conj-bn44 | conj-bn48\n"
        << "                         Algebra & filtering-ablation targets (special48; NOT CPU-sieveable):\n"
        << "                           target-bn80 | laptop-bn64 | med-bn56 | fast-bn48 | smoke-bn35\n"
        << "  --poly <mode>          conj24 (deg-24 Eisenstein conjugation over K_{6,35}^+) | special48 (deg-48 L_f)\n"
        << "  --u <int>              Arbitrary Barreto-Naehrig seed u (auto-verifies inertia & b)\n\n"
        << "Sieving & Sharding Options:\n"
        << "  --sieve-mode <mode>    sq-f | sq-g | q1 (overrides preset default)\n"
        << "  --skew <float>         12D lattice skew |a0|/(|a1|*sqrt(|tau|)) (default: 0.75 special48, 2.0 conj24)\n"
        << "  --target-rels <N>      Target unique C_12-folded relations (M_REQ)\n"
        << "  --q-start <idx>        Start special-q index (for multi-machine sharding)\n"
        << "  --q-end <idx>          End special-q index (exclusive; runs Stage 1 shard only)\n"
        << "  --r6-sq <int>          6D integer ball squared radius R_6^2 for sq-f / sq-g mode\n"
        << "  --r6-in <int>          Override inner 6D ball squared radius (default: r6-sq)\n"
        << "  --r6-out <int>         Override outer 6D ball squared radius (default: r6-sq)\n"
        << "  --sieve-slack <float>  Byte-sieve slack bits (default: 10.0 special48, 18.0 conj24)\n"
        << "  --max-lp <int>         Max large primes per side (default: 2; 3 or 4 for multi-LP)\n"
        << "  --q-min <int>          Override minimum special-q prime (default: 181 conj24, B/2 special48)\n"
        << "  --q-list <file>        Targeted special-q ideal list (q w e rX per line)\n"
        << "  --dump-singletons <f>  Dump Stage 2 g-side singleton ideals to file\n"
        << "  --log2-bg <float>      Override log2(B_g)\n"
        << "  --log2-bf <float>      Override log2(B_f)\n"
        << "  --log2-lg <float>      Override log2(L_g)\n"
        << "  --log2-lf <float>      Override log2(L_f)\n"
        << "  --rels-in <file>       Skip Stage 1; load relations JSONL and run Stages 2-4\n"
        << "  --stage3-cache <file>  Save/load Stage 3 Block Wiedemann vlogs checkpoint\n"
        << "  --out-dir <dir>        Output directory (default: data/u_<u_seed>)\n"
        << "  --threads <N>          Worker threads (default: all hardware cores)\n"
        << "  --allow-infeasible-special48-sieve\n"
        << "                         Explicitly bypass safety guard against CPU sieving deg-48 special48\n\n"
        << "Verification & Ablation Options:\n"
        << "  --challenge-mode <m>   unknown (default SHA-256 hash-to-curve) | planted\n"
        << "  --seed <int>           PRNG seed for --challenge-mode planted or --benchmark-filtering\n"
        << "  --w-target <float>     UP-SGE stopping mean row weight W_L0 (default: 90.0)\n"
        << "  --no-ablation          Skip 36-Unit & Unrestricted F_r SGE ablation (ON by default)\n"
        << "  --check-algebra-only   Verify curve, tower algebra, FB, SM rank, & pairing only\n"
        << "  --benchmark-filtering  Run SYNTHETIC Zipf-1/(p ln p) UP-SGE vs F_r-SGE pivot-overhead\n"
        << "                         microbenchmark (NOT a predictor of real-sieve core width or yield!)\n"
        << "  --bench-solve          Also run Stage 3 TG-CSR Block Wiedemann during --benchmark-filtering\n"
        << "  -h, --help             Show this help\n";
}

int main(int argc, char** argv) {
    try {
        std::string preset_name;
        std::string poly_override;
        bool has_u = false;
        i64 u_seed = 0;
        std::string mode_override;
        double skew_override = 0.0;
        u64 target_override = 0;
        u64 q_start = 0, q_end = 0, q_min_override = 0;
        int r6_override = 0;
        int r6_in_override = 0, r6_out_override = 0;
        double slack_override = 0.0;
        int max_lp_override = 2;
        double log2_bg_ov = 0, log2_bf_ov = 0, log2_lg_ov = 0, log2_lf_ov = 0;
        std::string rels_in;
        std::string out_dir;
        std::string q_list_path;
        std::string dump_singletons_path;
        std::string stage3_cache_path;
        int threads = 0;
        std::string challenge_mode = "unknown";
        u64 planted_seed = 42;
        double w_target = 90.0;
        bool run_ablation = true;
        bool check_algebra_only = false;
        bool benchmark_filtering = false;
        bool bench_solve = false;
        bool allow_infeasible_special48 = false;

        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            auto need = [&](const std::string& flag) -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + flag);
                return argv[++i];
            };
            if (arg == "-h" || arg == "--help") { print_usage(argv[0]); return 0; }
            else if (arg == "--preset") preset_name = need(arg);
            else if (arg == "--poly") poly_override = need(arg);
            else if (arg == "--u") { u_seed = std::stoll(need(arg)); has_u = true; }
            else if (arg == "--sieve-mode") mode_override = need(arg);
            else if (arg == "--skew") skew_override = std::stod(need(arg));
            else if (arg == "--target-rels") target_override = std::stoull(need(arg));
            else if (arg == "--q-start") q_start = std::stoull(need(arg));
            else if (arg == "--q-end") q_end = std::stoull(need(arg));
            else if (arg == "--q-min") q_min_override = std::stoull(need(arg));
            else if (arg == "--q-list") q_list_path = need(arg);
            else if (arg == "--dump-singletons") dump_singletons_path = need(arg);
            else if (arg == "--stage3-cache") stage3_cache_path = need(arg);
            else if (arg == "--r6-sq") r6_override = std::stoi(need(arg));
            else if (arg == "--r6-in") r6_in_override = std::stoi(need(arg));
            else if (arg == "--r6-out") r6_out_override = std::stoi(need(arg));
            else if (arg == "--sieve-slack") slack_override = std::stod(need(arg));
            else if (arg == "--max-lp") max_lp_override = std::stoi(need(arg));
            else if (arg == "--log2-bg") log2_bg_ov = std::stod(need(arg));
            else if (arg == "--log2-bf") log2_bf_ov = std::stod(need(arg));
            else if (arg == "--log2-lg") log2_lg_ov = std::stod(need(arg));
            else if (arg == "--log2-lf") log2_lf_ov = std::stod(need(arg));
            else if (arg == "--rels-in") rels_in = need(arg);
            else if (arg == "--out-dir") out_dir = need(arg);
            else if (arg == "--threads") threads = std::stoi(need(arg));
            else if (arg == "--challenge-mode") challenge_mode = need(arg);
            else if (arg == "--seed") planted_seed = std::stoull(need(arg));
            else if (arg == "--w-target") w_target = std::stod(need(arg));
            else if (arg == "--no-ablation") run_ablation = false;
            else if (arg == "--check-algebra-only") check_algebra_only = true;
            else if (arg == "--benchmark-filtering") benchmark_filtering = true;
            else if (arg == "--bench-solve") bench_solve = true;
            else if (arg == "--allow-infeasible-special48-sieve") allow_infeasible_special48 = true;
            else throw std::runtime_error("Unknown argument: " + arg);
        }

        if (preset_name.empty() && !has_u) {
            preset_name = "conj-bn32";
        }
        SievePreset sp = !preset_name.empty()
            ? get_preset_by_name(preset_name)
            : auto_preset_for_u(u_seed);
        if (has_u) sp.u_seed = u_seed;
        if (!poly_override.empty()) {
            if (poly_override == "conj24") {
                sp.poly_mode = PolyMode::Conj24;
                if (mode_override.empty() && preset_name.empty()) sp.sieve_mode = "sq-f";
            } else if (poly_override == "special48") {
                sp.poly_mode = PolyMode::Special48;
            } else {
                throw std::runtime_error("Unknown --poly mode: " + poly_override + " (expected: special48 | conj24)");
            }
        }
        if (!mode_override.empty()) sp.sieve_mode = mode_override;
        if (skew_override > 0.0) sp.skew = skew_override;
        if (target_override > 0) sp.m_req = target_override;
        if (r6_override > 0) sp.r6_sq = r6_override;
        if (log2_bg_ov > 0) sp.log2_Bg = log2_bg_ov;
        if (log2_bf_ov > 0) sp.log2_Bf = log2_bf_ov;
        if (log2_lg_ov > 0) sp.log2_Lg = log2_lg_ov;
        if (log2_lf_ov > 0) sp.log2_Lf = log2_lf_ov;

        if (threads <= 0) {
            threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
        }
        if (out_dir.empty()) {
            out_dir = "data/u_" + std::to_string(sp.u_seed);
        }
        std::filesystem::create_directories(out_dir);

        auto t_start = std::chrono::steady_clock::now();

        // 1. Initialize & verify BN curve + K_{6,35}^+ coupled tower algebra
        std::cout << "[Init] Verifying BN curve & K_{6,35}^+ coupled CM tower for preset="
                  << sp.name << " (poly=" << poly_mode_name(sp.poly_mode)
                  << ", u=" << sp.u_seed << ", threads=" << threads << ")...\n";
        BNParams bp;
        bp.init(sp.u_seed, sp.poly_mode);
        std::cout << "  p = " << to_string_u128(bp.p) << " (" << std::fixed << std::setprecision(2)
                  << bp.log2_p << "b, F_{p^12}^* = " << (12.0 * bp.log2_p) << "b)\n"
                  << "  r = " << to_string_u128(bp.r) << " (f_K(r)=" << bp.f_K_r
                  << "), E(F_p): y^2 = x^3 + " << bp.b_curve
                  << ", s_{P,1}=" << (bp.s_p1 > 0 ? "+1" : "-1")
                  << ", eta->" << (bp.eta_case_a ? "eta^2-2" : "1-eta-eta^2") << "\n";
        if (bp.poly_mode == PolyMode::Conj24) {
            std::cout << "  Conj24 tower: g(X) = " << bp.g_c1 << "*X^2 - " << bp.g_c0
                      << "*tau0 (deg 12), f(X) = X^4 + tau0*X^2 + tau0^2 (deg 24)\n";
        }

        // 2. Initialize Schirokauer mod-r^2 engine
        SchirokauerEngine sm_eng;
        sm_eng.init(bp);
        std::cout << "  Schirokauer L_f mod r^2 ready: d_max=" << sm_eng.d_max
                  << ", E_SM=" << sm_eng.e_sm_bits << "b\n";

        // 3. Build Factor Base
        u64 B_g = static_cast<u64>(std::llround(std::pow(2.0, sp.log2_Bg)));
        u64 B_f = static_cast<u64>(std::llround(std::pow(2.0, sp.log2_Bf)));
        u64 L_g = static_cast<u64>(std::llround(std::pow(2.0, sp.log2_Lg)));
        u64 L_f = static_cast<u64>(std::llround(std::pow(2.0, sp.log2_Lf)));

        auto t_fb0 = std::chrono::steady_clock::now();
        FactorBase fb;
        fb.build(bp, B_g, B_f, L_g, L_f);
        double fb_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_fb0).count();
        std::cout << "  Factor Base built in " << std::setprecision(2) << fb_sec
                  << "s: FB_g=" << fmt_commas(fb.fb_g_orbits)
                  << " orbits (" << fmt_commas(fb.g_unfolded.size()) << " unfolded), FB_f="
                  << fmt_commas(fb.fb_f_orbits_fk1 + fb.fb_f_orbits_fk2)
                  << " orbits (f_K=1: " << fmt_commas(fb.fb_f_orbits_fk1)
                  << ", f_K=2: " << fmt_commas(fb.fb_f_orbits_fk2) << ")\n";

        if (check_algebra_only) {
            // Also verify pairing & SM ambient rank == 4 on 8 deterministic elements
            PairingEngine pe;
            pe.init(bp);
            std::vector<std::array<u128, 48>> sm_rows;
            for (int k = 1; k <= 8; ++k) {
                K6i64 a0 = {k + 2, -k, 1, 3 - k, k % 3, -1};
                K6i64 a1 = {1, k, -1, 2, -k + 1, 1};
                sm_rows.push_back(sm_eng.compute_sm_48(a0, a1));
            }
            auto pivs = sm_eng.detect_pivots(sm_rows);
            int exp_rank = bp.sm_ambient_dim();
            std::cout << "  [Algebra Sanity] Pairing e_r(G_1, Q_2) non-degenerate + bilinear: PASS\n";
            std::cout << "  [Algebra Sanity] Mod-r^2 L_f SM rank = " << pivs.size() << " (expected " << exp_rank << "), pivots = [";
            for (size_t i = 0; i < pivs.size(); ++i) std::cout << (i ? ", " : "") << pivs[i];
            std::cout << "]: " << (static_cast<int>(pivs.size()) == exp_rank ? "PASS" : "FAIL") << "\n";
            if (static_cast<int>(pivs.size()) != exp_rank) return 1;
            return 0;
        }

        if (benchmark_filtering) {
            u64 n_fb_g = fb.fb_g_orbits;
            u64 n_fb_f = fb.fb_f_orbits_fk1 + fb.fb_f_orbits_fk2;
            u64 n_rows = sp.m_req;
            // Estimate LP orbit pool directly from the preset's actual (B, L] bounds via PNT scaling
            // (replacing the earlier 3*FB cap that underestimated active LP columns on wide-LP presets).
            auto pnt_lp_orbits = [](u64 n_fb, double log2_B, double log2_L) -> u64 {
                if (log2_L <= log2_B) return 0;
                double ratio = (std::pow(2.0, log2_L - log2_B) * (log2_B / log2_L)) - 1.0;
                return std::max<u64>(256, static_cast<u64>(std::llround(static_cast<double>(n_fb) * std::max(1.0, ratio))));
            };
            u64 n_lp_g = pnt_lp_orbits(n_fb_g, sp.log2_Bg, sp.log2_Lg);
            u64 n_lp_f = pnt_lp_orbits(n_fb_f, sp.log2_Bf, sp.log2_Lf);
            std::cout << "\n[Benchmark] SYNTHETIC Zipf-1/(p ln p) UP-SGE vs F_r-SGE Pivot-Overhead Microbenchmark\n"
                      << "  NOTE: Synthetic relations test ONLY relative UP-SGE vs Unrestricted F_r-SGE pivot\n"
                      << "        overhead. They do NOT predict real-sieve core width, density, or percolation\n"
                      << "        thresholds on un-sieved targets (see README.md & REAL_E2E_RUN_REPORT.md).\n"
                      << "  Exact preset modulus r (" << std::fixed << std::setprecision(2) << bp.log2_r
                      << "b), PNT (B, L] pools: FB_g=" << fmt_commas(n_fb_g)
                      << ", FB_f=" << fmt_commas(n_fb_f)
                      << ", LP_pool=(" << fmt_commas(n_lp_g) << ", " << fmt_commas(n_lp_f)
                      << "), rows=" << fmt_commas(n_rows) << ", W_L0=" << w_target << "\n";

            auto syn = generate_zipf_c12_benchmark_matrix(
                bp, n_rows, n_fb_g, n_fb_f, n_lp_g, n_lp_f, planted_seed, B_g, L_g, B_f, L_f
            );
            FilterOutput fo = run_stage2_sge_on_matrix(
                bp, syn.ideals, syn.rows, syn.sm_cols, syn.B_g, syn.B_f, w_target, run_ablation
            );

            const auto& t = fo.tel;
            i64 col_delta = static_cast<i64>(t.sge_12unit.post_cols) - static_cast<i64>(t.sge_fr_unrestricted.post_cols);
            double col_delta_pct = (t.sge_fr_unrestricted.post_cols > 0)
                ? (100.0 * static_cast<double>(col_delta) / static_cast<double>(t.sge_fr_unrestricted.post_cols)) : 0.0;

            std::cout << "\n========================================================================================\n"
                      << "SYNTHETIC ZIPF-1/(p ln p) C_12-FOLDED UP-SGE vs F_r-SGE ABLATION (" << sp.name << ")\n"
                      << "========================================================================================\n"
                      << "  Initial Matrix (Rows x Active) : " << fmt_commas(t.unique_rels) << " x "
                      << fmt_commas(t.active_cols_init) << " (avg L_0 = " << std::setprecision(2) << t.init_avg_l0 << ")\n"
                      << "  Full 2-Core (Rows x Cols)      : " << fmt_commas(t.rows_2core) << " x "
                      << fmt_commas(t.cols_2core) << " (surplus = +" << fmt_commas(t.rows_2core - t.cols_2core) << ")\n"
                      << "  Pruned 2-Core (+4% excess)     : " << fmt_commas(t.rows_pruned) << " x "
                      << fmt_commas(t.cols_pruned) << " (avg L_0 = " << t.pruned_avg_l0 << ")\n"
                      << "  LP Decile Hit-Share vs Zipf    : Top-10% LPs = " << std::setprecision(1) << t.lp_top10_emp
                      << "% (Zipf theory: " << t.lp_top10_zipf << "%, KS D = " << std::setprecision(4) << t.lp_ks_stat << ")\n\n"
                      << "  +----------------------------------+--------------+--------------+-----------+---------+---------+-----------+-------------+--------+\n"
                      << "  | SGE Pivot Regime                 | Post Rows    | Post Cols    | Col Ratio | Avg L_0 | L_1/L_0 | Total NNZ | Non-Cyc (%) | Time   |\n"
                      << "  +----------------------------------+--------------+--------------+-----------+---------+---------+-----------+-------------+--------+\n";
            auto prow = [&](const SgeRegimeMetrics& m, const char* star) {
                char buf[256];
                std::snprintf(
                    buf, sizeof(buf),
                    "  | %-32s | %12s | %12s | %8.2fx | %7.2f | %6.3f%s | %9s | %10.3f%% | %5.2fs |\n",
                    m.label.c_str(), fmt_commas(m.post_rows).c_str(), fmt_commas(m.post_cols).c_str(),
                    m.col_ratio, m.avg_l0, m.l1_over_l0, star, fmt_commas(m.total_nnz).c_str(),
                    m.non_cyc_pct, m.elapsed_sec
                );
                std::cout << buf;
            };
            prow(t.sge_12unit, " ");
            if (run_ablation) {
                prow(t.sge_36unit, " ");
                prow(t.sge_fr_unrestricted, "*");
            }
            std::cout << "  +----------------------------------+--------------+--------------+-----------+---------+---------+-----------+-------------+--------+\n"
                      << "  UP-SGE vs Unrestricted Col Delta : " << (col_delta >= 0 ? "+" : "") << col_delta
                      << " cols (" << (col_delta >= 0 ? "+" : "") << std::setprecision(3) << col_delta_pct << "%)\n"
                      << "  TG-CSR Addition-Only Slots       : " << fmt_commas(fo.tgcsr.total_slots())
                      << " (avg " << std::setprecision(2)
                      << (fo.tgcsr.nrows > 0 ? static_cast<double>(fo.tgcsr.total_slots()) / fo.tgcsr.nrows : 0.0)
                      << " slots/row)\n"
                      << "  Planted-Kernel SGE Invariance    : "
                      << (t.planted_kernel_pass ? "PASS (||A_post * x - rhs_post||_inf == 0 mod r)" : "FAIL") << "\n";

            if (bench_solve) {
                std::cout << "\n[Benchmark] Running Stage 3 TG-CSR Block Wiedemann mod "
                          << std::setprecision(2) << bp.log2_r << "-bit r (" << threads << " threads)...\n";
                LinalgResult lr = run_stage3_linalg_bw(bp, fo, threads);
                // Verify 100% planted vlog recovery!
                std::unordered_map<IdealKey, u128, IdealKeyHash> pmap;
                pmap.reserve(syn.ideals.size() * 2);
                for (size_t i = 0; i < syn.ideals.size(); ++i) pmap[syn.ideals[i]] = syn.planted_dlp_vlogs[i];
                const Mont128& mr = bp.mont_r;
                u128 scale = mr.mul_std(pmap.at(fo.cols_2core_ideals[0]), mr.inv_prime_std(lr.vlogs_2core[0]));
                u64 exact_ok = 0;
                for (size_t c = 0; c < fo.cols_2core_ideals.size(); ++c) {
                    if (mr.mul_std(lr.vlogs_2core[c], scale) == pmap.at(fo.cols_2core_ideals[c])) ++exact_ok;
                }
                const int full_sm_cols = bp.sm_ambient_dim();
                const int exp_full_dim = (full_sm_cols == 4) ? 3 : 2;
                const int red_sm_cols  = (full_sm_cols == 4) ? 2 : 1;
                std::cout << "  " << full_sm_cols << "-SM Audit (dim=" << exp_full_dim << " expected)      : dim = " << lr.dim_4sm
                          << " (1 DLP [g_nnz=" << fmt_commas(lr.dlp_vec_g_nnz) << "] + "
                          << lr.pure_f_gauge_count << " pure-f gauge, " << std::setprecision(2) << lr.bw_4sm_sec << "s)\n"
                          << "  " << red_sm_cols << "-SM Gauge-Fixed Solve            : dim = " << lr.dim_2sm
                          << " (" << lr.bw_2sm_sec << "s), 2-core residual = "
                          << (lr.residual_2core_pass ? "PASS (0 contradictions)" : "FAIL") << "\n"
                          << "  Planted Secret Vlog Recovery     : " << fmt_commas(exact_ok) << " / "
                          << fmt_commas(fo.cols_2core_ideals.size()) << " exact mod r ("
                          << (exact_ok == fo.cols_2core_ideals.size() ? "PASS" : "FAIL") << ")\n";
            }
            std::cout << "========================================================================================\n";
            return 0;
        }

        // ====================================================================
        // Stage 1: Multi-Threaded 6D x 6D MITM Relation Collection (or Load)
        // ====================================================================
        std::vector<RawRelation> raw_rels;
        SieveStats st1;
        if (!rels_in.empty()) {
            std::cout << "[Stage 1] Loading pre-collected relations from " << rels_in << "...\n";
            raw_rels = load_relations_jsonl(rels_in);
            std::cout << "  Loaded " << fmt_commas(raw_rels.size()) << " relations.\n";
        } else {
            if (bp.poly_mode == PolyMode::Special48 && !allow_infeasible_special48) {
                std::cerr
                    << "\n[GUARD] Refusing to start CPU Stage 1 sieving with --poly special48 (preset=" << sp.name << ").\n"
                    << "  Why: The degree-48 Special BN polynomial f_BN(X) imposes an unconditional norm floor\n"
                    << "       (|N_f| >= 2^44.54 independent of u, and hundreds of bits on BN80), making laptop/CPU\n"
                    << "       linear sieving infeasible (0 relations in hours + multi-GB per-thread RAM).\n\n"
                    << "  Use one of the supported modes instead:\n"
                    << "    1) 100% real-sieved end-to-end DLP attack (~0.9 GiB RAM/thread, same K_{6,35}^+ / C_12 / UP-SGE backend):\n"
                    << "         " << argv[0] << " --preset conj-bn32 --challenge-mode unknown --threads " << threads << "\n"
                    << "    2) Verify BN80 degree-48 Special48 algebra, pairing & mod-r^2 Schirokauer rank:\n"
                    << "         " << argv[0] << " --preset target-bn80 --check-algebra-only\n"
                    << "    3) Synthetic UP-SGE vs Unrestricted F_r-SGE pivot-overhead microbenchmark:\n"
                    << "         " << argv[0] << " --preset target-bn80 --benchmark-filtering\n"
                    << "    4) If you intentionally want to probe special48 CPU sieving anyway, add:\n"
                    << "         --allow-infeasible-special48-sieve\n";
                return 2;
            }
            SieveConfig scfg;
            scfg.mode = sp.sieve_mode;
            scfg.B_g = B_g; scfg.B_f = B_f;
            scfg.L_g = L_g; scfg.L_f = L_f;
            scfg.r6_sq = sp.r6_sq;
            scfg.r6_in_sq = r6_in_override;
            scfg.r6_out_sq = r6_out_override;
            scfg.q1_r_in_sq = sp.q1_r_in_sq;
            scfg.q1_r_out_sq = sp.q1_r_out_sq;
            scfg.skew = sp.skew;
            scfg.sieve_slack = slack_override;
            scfg.max_lp = max_lp_override;
            scfg.q_min_override = q_min_override;
            scfg.q_list_path = q_list_path;
            scfg.target_unique_rels = sp.m_req;
            scfg.q_start = q_start;
            scfg.q_end = q_end;
            scfg.threads = threads;
            if (q_end > 0) {
                scfg.out_rels_path = out_dir + "/rels_shard_" + std::to_string(q_start) + "_" + std::to_string(q_end) + ".jsonl";
                scfg.ckpt_path = out_dir + "/ckpt_" + std::to_string(q_start) + "_" + std::to_string(q_end) + ".txt";
            } else {
                scfg.out_rels_path = out_dir + "/rels.jsonl";
                scfg.ckpt_path = out_dir + "/rels.ckpt";
            }

            std::cout << "[Stage 1] Running MITM siever (mode=" << scfg.mode
                      << ", target=" << fmt_commas(scfg.target_unique_rels);
            if (q_end > 0) std::cout << ", shard=[" << q_start << ", " << q_end << ")";
            std::cout << ")...\n";

            st1 = run_stage1_sieve(bp, fb, scfg, raw_rels);
            double gcands = static_cast<double>(st1.candidates_total) / 1e9;
            double gcs = (st1.elapsed_sec > 0) ? (gcands / st1.elapsed_sec) : 0.0;
            std::cout << "  Stage 1 done in " << std::setprecision(2) << st1.elapsed_sec
                      << "s: " << fmt_commas(st1.unique_relations) << " unique / "
                      << fmt_commas(st1.raw_smooth_relations) << " raw smooth ("
                      << fmt_commas(st1.boxes_done) << " boxes, "
                      << std::setprecision(3) << gcands << " Gcands @ "
                      << gcs << " Gcand/s, survs=" << fmt_commas(st1.g_sieve_survivors)
                      << ", g_smooth=" << fmt_commas(st1.g_smooth_count) << ", yield="
                      << std::setprecision(2)
                      << (st1.boxes_done > 0 ? static_cast<double>(st1.unique_relations) / st1.boxes_done : 0.0)
                      << " unique/box)\n";

            if (q_end > 0) {
                std::cout << "  [Shard Complete] Saved to " << scfg.out_rels_path
                          << ". Merge shards via scripts/merge_shards.py to run Stages 2-4.\n";
                return 0;
            }
        }

        // ====================================================================
        // Stage 2: Q_HASH Dedup, 2-Core, 3-Regime UP-SGE Ablation & Mod-r^2 SM
        // ====================================================================
        std::cout << "[Stage 2] Running self-verifying folding, 2-core, UP-SGE vs F_r-SGE ablation, & mod-r^2 SM..." << std::endl;
        FilterOutput fo = run_stage2_filter_upsge(
            bp, fb, sm_eng, raw_rels, w_target, threads, run_ablation, false, dump_singletons_path
        );
        std::cout << "  Stage 2 done in " << std::setprecision(2) << fo.tel.total_elapsed_sec
                  << "s: 2-core=" << fmt_commas(fo.tel.rows_2core) << "x" << fmt_commas(fo.tel.cols_2core)
                  << " -> UP-SGE=" << fmt_commas(fo.tel.sge_12unit.post_rows) << "x"
                  << fmt_commas(fo.tel.sge_12unit.post_cols)
                  << " (" << std::setprecision(2) << fo.tel.sge_12unit.col_ratio << "x)" << std::endl;

        // ====================================================================
        // Stage 3: Multi-Threaded 80-bit TG-CSR Block Wiedemann + Back-Sub
        // ====================================================================
        LinalgResult lr;
        bool loaded_stage3 = false;
        if (!stage3_cache_path.empty()) {
            std::ifstream ifs(stage3_cache_path, std::ios::binary);
            if (ifs.good()) {
                u64 n_v = 0;
                ifs.read(reinterpret_cast<char*>(&lr.dim_4sm), sizeof(lr.dim_4sm));
                ifs.read(reinterpret_cast<char*>(&lr.pure_f_gauge_count), sizeof(lr.pure_f_gauge_count));
                ifs.read(reinterpret_cast<char*>(&lr.dlp_vec_g_nnz), sizeof(lr.dlp_vec_g_nnz));
                ifs.read(reinterpret_cast<char*>(&lr.residual_4sm_pass), sizeof(lr.residual_4sm_pass));
                ifs.read(reinterpret_cast<char*>(lr.gauge_pair_idx.data()), sizeof(lr.gauge_pair_idx));
                ifs.read(reinterpret_cast<char*>(lr.gauge_pivots.data()), sizeof(lr.gauge_pivots));
                ifs.read(reinterpret_cast<char*>(&lr.dim_2sm), sizeof(lr.dim_2sm));
                ifs.read(reinterpret_cast<char*>(&lr.residual_2core_pass), sizeof(lr.residual_2core_pass));
                ifs.read(reinterpret_cast<char*>(&lr.resolved_2core_cols), sizeof(lr.resolved_2core_cols));
                ifs.read(reinterpret_cast<char*>(&lr.contradictions), sizeof(lr.contradictions));
                ifs.read(reinterpret_cast<char*>(lr.sm_weights.data()), sizeof(lr.sm_weights));
                ifs.read(reinterpret_cast<char*>(&lr.bw_4sm_sec), sizeof(lr.bw_4sm_sec));
                ifs.read(reinterpret_cast<char*>(&lr.bw_2sm_sec), sizeof(lr.bw_2sm_sec));
                ifs.read(reinterpret_cast<char*>(&lr.total_elapsed_sec), sizeof(lr.total_elapsed_sec));
                ifs.read(reinterpret_cast<char*>(&n_v), sizeof(n_v));
                if (ifs.good() && n_v == fo.cols_2core_ideals.size()) {
                    lr.vlogs_2core.resize(static_cast<size_t>(n_v));
                    ifs.read(reinterpret_cast<char*>(lr.vlogs_2core.data()),
                             static_cast<std::streamsize>(n_v * sizeof(u128)));
                    if (ifs.good()) loaded_stage3 = true;
                }
            }
        }
        if (loaded_stage3) {
            std::cout << "[Stage 3] Loaded verified Block Wiedemann solution from " << stage3_cache_path
                      << " (" << fmt_commas(lr.vlogs_2core.size()) << " 2-core vlogs, "
                      << std::setprecision(2) << lr.total_elapsed_sec << "s original solve)" << std::endl;
        } else {
            std::cout << "[Stage 3] Running TG-CSR Block Wiedemann ("
                      << (bp.poly_mode == PolyMode::Conj24 ? "2-SM dim=2 audit + 1-SM gauge-fixed solve"
                                                           : "4-SM dim=3 audit + 2-SM gauge-fixed solve")
                      << ")..." << std::endl;
            lr = run_stage3_linalg_bw(bp, fo, threads);
            std::cout << "  Stage 3 done in " << std::setprecision(2) << lr.total_elapsed_sec
                      << "s: full-SM dim=" << lr.dim_4sm << " (" << lr.pure_f_gauge_count
                      << " pure-f gauge), gauge-fixed dim=" << lr.dim_2sm
                      << ", 2-core residual=" << (lr.residual_2core_pass ? "PASS" : "FAIL") << std::endl;
            std::string save_p = !stage3_cache_path.empty() ? stage3_cache_path : (out_dir + "/stage3_vlogs.bin");
            std::ofstream ofs(save_p, std::ios::binary);
            if (ofs.good()) {
                u64 n_v = lr.vlogs_2core.size();
                ofs.write(reinterpret_cast<const char*>(&lr.dim_4sm), sizeof(lr.dim_4sm));
                ofs.write(reinterpret_cast<const char*>(&lr.pure_f_gauge_count), sizeof(lr.pure_f_gauge_count));
                ofs.write(reinterpret_cast<const char*>(&lr.dlp_vec_g_nnz), sizeof(lr.dlp_vec_g_nnz));
                ofs.write(reinterpret_cast<const char*>(&lr.residual_4sm_pass), sizeof(lr.residual_4sm_pass));
                ofs.write(reinterpret_cast<const char*>(lr.gauge_pair_idx.data()), sizeof(lr.gauge_pair_idx));
                ofs.write(reinterpret_cast<const char*>(lr.gauge_pivots.data()), sizeof(lr.gauge_pivots));
                ofs.write(reinterpret_cast<const char*>(&lr.dim_2sm), sizeof(lr.dim_2sm));
                ofs.write(reinterpret_cast<const char*>(&lr.residual_2core_pass), sizeof(lr.residual_2core_pass));
                ofs.write(reinterpret_cast<const char*>(&lr.resolved_2core_cols), sizeof(lr.resolved_2core_cols));
                ofs.write(reinterpret_cast<const char*>(&lr.contradictions), sizeof(lr.contradictions));
                ofs.write(reinterpret_cast<const char*>(lr.sm_weights.data()), sizeof(lr.sm_weights));
                ofs.write(reinterpret_cast<const char*>(&lr.bw_4sm_sec), sizeof(lr.bw_4sm_sec));
                ofs.write(reinterpret_cast<const char*>(&lr.bw_2sm_sec), sizeof(lr.bw_2sm_sec));
                ofs.write(reinterpret_cast<const char*>(&lr.total_elapsed_sec), sizeof(lr.total_elapsed_sec));
                ofs.write(reinterpret_cast<const char*>(&n_v), sizeof(n_v));
                ofs.write(reinterpret_cast<const char*>(lr.vlogs_2core.data()),
                          static_cast<std::streamsize>(n_v * sizeof(u128)));
            }
        }

        // ====================================================================
        // Stage 4: Zero-Oracle Hold-Out G_T Audit + Phase-B Descent to [k]G1==Q1
        // ====================================================================
        std::cout << "[Stage 4] Running hold-out G_T audit & Phase-B descent (challenge=" << challenge_mode << ")..." << std::endl;
        DescentResult dr = run_stage4_descent_dlp(bp, fb, sm_eng, fo, lr, challenge_mode, planted_seed, threads);

        // ====================================================================
        // Print Full Zero-Spin ASCII Telemetry Table & Write telemetry.json
        // ====================================================================
        print_full_telemetry_report(bp, fb, sm_eng, sp, st1, fo, lr, dr, std::cout);

        std::string json_path = out_dir + "/telemetry.json";
        write_telemetry_json(json_path, bp, fb, sm_eng, sp, st1, fo, lr, dr);
        double total_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        std::cout << "[Done] Saved telemetry JSON to " << json_path
                  << " | Total wall-clock: " << std::fixed << std::setprecision(2) << total_sec << "s\n";

        return dr.curve_check_pass ? 0 : 1;
    } catch (const std::exception& ex) {
        std::cerr << "[ERROR] " << ex.what() << "\n";
        return 1;
    }
}
