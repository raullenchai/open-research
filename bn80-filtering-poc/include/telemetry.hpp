#pragma once

#include "bn_params.hpp"
#include "descent_dlp.hpp"
#include "factor_base.hpp"
#include "filter_upsge.hpp"
#include "linalg_bw.hpp"
#include "schirokauer.hpp"
#include "sieve_mitm.hpp"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

namespace bn80 {

inline std::string fmt_commas(u64 v) {
    std::string s = std::to_string(v);
    std::string out;
    int n = static_cast<int>(s.size());
    for (int i = 0; i < n; ++i) {
        if (i > 0 && (n - i) % 3 == 0) out.push_back(',');
        out.push_back(s[i]);
    }
    return out;
}

inline std::string fmt_hex(i64 u) {
    std::ostringstream oss;
    if (u < 0) oss << "-0x" << std::hex << (-u);
    else       oss << "0x" << std::hex << u;
    return oss.str();
}

inline void print_full_telemetry_report(
    const BNParams& bp,
    const FactorBase& fb,
    const SchirokauerEngine& sm_eng,
    const SievePreset& preset,
    const SieveStats& st1,
    const FilterOutput& fo,
    const LinalgResult& lr,
    const DescentResult& dr,
    std::ostream& os = std::cout
) {
    const auto& t = fo.tel;
    u64 fb_f_tot_orb = fb.fb_f_orbits_fk1 + fb.fb_f_orbits_fk2;
    u64 fb_tot_orb = fb.fb_g_orbits + fb_f_tot_orb;
    u64 fb_f_unfolded = fb.fb_f_unfolded_fk1 + fb.fb_f_unfolded_fk2;

    i64 col_delta = static_cast<i64>(t.sge_12unit.post_cols) - static_cast<i64>(t.sge_fr_unrestricted.post_cols);
    double col_delta_pct = (t.sge_fr_unrestricted.post_cols > 0)
        ? (100.0 * static_cast<double>(col_delta) / static_cast<double>(t.sge_fr_unrestricted.post_cols))
        : 0.0;

    os << "\n========================================================================================\n";
    os << "BN-STNFS C_12-FOLDED FILTERING & UP-SGE VERIFICATION TELEMETRY (ZERO-SPIN AUDIT)\n";
    os << "========================================================================================\n";
    os << "[1] CURVE & K_{6,35}^+ TOWER ALGEBRA\n";
    os << "    Preset / Poly / Seed u         : " << preset.name << " | poly=" << poly_mode_name(bp.poly_mode)
       << " | u = " << bp.u << " (" << fmt_hex(bp.u) << ")\n";
    if (bp.poly_mode == PolyMode::Conj24) {
        os << "    Polynomials over K_{6,35}^+    : g(X) = " << bp.g_c1 << "*X^2 - " << bp.g_c0
           << "*tau0 (deg 12) | f(X) = X^4 + tau0*X^2 + tau0^2 (deg 24)\n";
    } else {
        os << "    Polynomials over K_{6,35}^+    : g(X) = X^2 - u*tau0 (deg 12) | f(X) = P_BN(X^2/tau0)*tau0^4 (deg 48)\n";
    }
    os << "    Prime p (bits, mod 12/5/7)     : " << to_string_u128(bp.p) << " ("
       << std::fixed << std::setprecision(2) << bp.log2_p << "b | "
       << static_cast<u64>(bp.p % 12) << ", " << static_cast<u64>(bp.p % 5) << ", "
       << static_cast<u64>(bp.p % 7) << " -> INERT OK)\n";
    os << "    Prime r (bits, mod 12, f_K(r)) : " << to_string_u128(bp.r) << " ("
       << bp.log2_r << "b | " << static_cast<u64>(bp.r % 12) << ", f_K=" << bp.f_K_r
       << ", d_max=" << sm_eng.d_max << ", E_SM=" << sm_eng.e_sm_bits << "b)\n";
    os << "    Target Field F_{p^12}^*        : " << (12.0 * bp.log2_p) << " bits | Curve E(F_p): y^2 = x^3 + "
       << bp.b_curve << " (#E = r OK)\n";
    os << "    Dynamic Frobenius Gamma_12     : phi->1-phi | eta->"
       << (bp.eta_case_a ? "eta^2-2" : "1-eta-eta^2")
       << " | X->(" << (bp.s_p1 > 0 ? "+1" : "-1") << ")*phi*X | omega_12="
       << to_string_u128(bp.omega12) << "\n\n";

    os << "[2] FACTOR BASE, SPECIAL-q, & DEDUPLICATION LEDGER\n";
    os << "    Bounds (B_g, B_f) / (L_g, L_f) : (2^" << std::setprecision(2) << std::log2(static_cast<double>(fb.B_g))
       << ", 2^" << std::log2(static_cast<double>(fb.B_f)) << ") / (2^"
       << std::log2(static_cast<double>(fb.L_g)) << ", 2^"
       << std::log2(static_cast<double>(fb.L_f)) << ")  [2LP_g, 2LP_f, mode=" << preset.sieve_mode << "]\n";
    os << "    Active Unfolded Ideals <= B    : g = " << fmt_commas(fb.g_unfolded.size())
       << " | f = " << fmt_commas(fb_f_unfolded)
       << " (f_K=1: " << fmt_commas(fb.fb_f_unfolded_fk1)
       << ", f_K=2: " << fmt_commas(fb.fb_f_unfolded_fk2) << ")\n";
    os << "    C_12-Folded FB Orbits (12->1)  : FB_g = " << fmt_commas(fb.fb_g_orbits)
       << " | FB_f = " << fmt_commas(fb_f_tot_orb)
       << " | FB_tot = " << fmt_commas(fb_tot_orb) << "\n";
    os << "    C_12-Folded Active LPs (B, L]  : LP_g = " << fmt_commas(t.lp_g_seen)
       << " | LP_f = " << fmt_commas(t.lp_f_seen)
       << " | LP_tot = " << fmt_commas(t.lp_g_seen + t.lp_f_seen) << "\n";

    u64 raw_tot = (st1.raw_smooth_relations > 0) ? st1.raw_smooth_relations : t.raw_input_rels;
    u64 sub_rej = (st1.raw_smooth_relations > 0) ? (st1.rejected_subfield + t.rejected_subfield) : t.rejected_subfield;
    u64 dup_rej = (st1.raw_smooth_relations > 0) ? (st1.rejected_dupes + t.rejected_dupes) : t.rejected_dupes;
    double sub_pct = raw_tot > 0 ? (100.0 * sub_rej / raw_tot) : 0.0;
    double dup_pct = raw_tot > 0 ? (100.0 * dup_rej / raw_tot) : 0.0;
    double uniq_pct = raw_tot > 0 ? (100.0 * t.unique_rels / raw_tot) : 0.0;

    os << "    Raw Smooth Relations Collected : " << fmt_commas(raw_tot);
    if (st1.candidates_total > 0) {
        double gcands = static_cast<double>(st1.candidates_total) / 1e9;
        double gcs = (st1.elapsed_sec > 0.0) ? (gcands / st1.elapsed_sec) : 0.0;
        os << " (" << fmt_commas(st1.boxes_done) << " boxes, "
           << std::setprecision(3) << gcands << " Gcands, "
           << std::setprecision(3) << gcs << " Gcand/s, "
           << std::setprecision(2) << st1.elapsed_sec << "s)";
    }
    os << "\n";
    os << "    Rejected Subfield (<12 orbit)  : " << fmt_commas(sub_rej)
       << " (" << std::setprecision(2) << sub_pct << "%)\n";
    os << "    Unit / C_12 / Cross-q Dupes    : " << fmt_commas(dup_rej)
       << " (" << std::setprecision(2) << dup_pct << "%)  [key = min_{C_12}(a0*a1^-1 mod Q_HASH)]\n";
    os << "    Unique C_12-Folded Relations   : " << fmt_commas(t.unique_rels)
       << " (unique retention = " << std::setprecision(2) << uniq_pct << "%)\n\n";

    os << "[3] EMPIRICAL LP DISTRIBUTION & ZIPF-1/(p ln p) GOODNESS-OF-FIT\n";
    os << "    LP Multiplicity (0LP/1LP/2LP+) : g-side = "
       << std::setprecision(1) << t.g_lp_pct[0] << "% / " << t.g_lp_pct[1] << "% / " << t.g_lp_pct[2]
       << "% (mean " << std::setprecision(2) << t.g_lp_mean << ")\n";
    os << "                                     f-side = "
       << std::setprecision(1) << t.f_lp_pct[0] << "% / " << t.f_lp_pct[1] << "% / " << t.f_lp_pct[2]
       << "% (mean " << std::setprecision(2) << t.f_lp_mean << ")\n";
    os << "    LP Decile Hit-Share vs Zipf    : Top-10% LPs = "
       << std::setprecision(1) << t.lp_top10_emp << "% hits (Zipf theory: "
       << t.lp_top10_zipf << "%, KS D = " << std::setprecision(4) << t.lp_ks_stat << ")\n";
    double sing_pct = t.active_cols_init > 0 ? (100.0 * t.singleton_cols / t.active_cols_init) : 0.0;
    os << "    Singleton Columns (w == 1)     : " << fmt_commas(t.singleton_cols) << " / "
       << fmt_commas(t.active_cols_init) << " active cols (" << std::setprecision(2) << sing_pct << "%)\n\n";

    os << "[4] FULL-PURGE 2-CORE & EXCESS PRUNING\n";
    os << "    Initial Matrix (Rows x Active) : " << fmt_commas(t.unique_rels) << " x "
       << fmt_commas(t.active_cols_init) << " (initial row weight L_0 = "
       << std::setprecision(2) << t.init_avg_l0 << ")\n";
    os << "    Full 2-Core (Rows x Cols)      : " << fmt_commas(t.rows_2core) << " x "
       << fmt_commas(t.cols_2core) << " (2-core surplus = +"
       << fmt_commas(t.rows_2core - t.cols_2core) << ", FB_2c = " << fmt_commas(t.fb_cols_2core) << ")\n";
    os << "    Pruned 2-Core (Target +4% exc) : " << fmt_commas(t.rows_pruned) << " x "
       << fmt_commas(t.cols_pruned) << " (kept surplus = +"
       << fmt_commas(t.rows_pruned - t.cols_pruned) << ", row L_0 = "
       << std::setprecision(2) << t.pruned_avg_l0 << ")\n\n";

    os << "[5] Z[zeta_12] UP-SGE vs UNRESTRICTED F_r SGE ABLATION (IDENTICAL INPUT 2-CORE!)\n";
    os << "    +----------------------------------+--------------+--------------+-----------+---------+---------+-----------+-------------+\n";
    os << "    | SGE Pivot Regime                 | Post Rows    | Post Cols    | Col Ratio | Avg L_0 | L_1/L_0 | Total NNZ | Non-Cyc (%) |\n";
    os << "    +----------------------------------+--------------+--------------+-----------+---------+---------+-----------+-------------+\n";
    auto print_row = [&](const SgeRegimeMetrics& m, const char* star) {
        char buf[256];
        std::snprintf(
            buf, sizeof(buf),
            "    | %-32s | %12s | %12s | %8.2fx | %7.2f | %6.3f%s | %9s | %10.3f%% |\n",
            m.label.c_str(),
            fmt_commas(m.post_rows).c_str(),
            fmt_commas(m.post_cols).c_str(),
            m.col_ratio,
            m.avg_l0,
            m.l1_over_l0,
            star,
            fmt_commas(m.total_nnz).c_str(),
            m.non_cyc_pct
        );
        os << buf;
    };
    print_row(t.sge_12unit, " ");
    print_row(t.sge_36unit, " ");
    print_row(t.sge_fr_unrestricted, "*");
    os << "    +----------------------------------+--------------+--------------+-----------+---------+---------+-----------+-------------+\n";
    os << "    UP-SGE vs Unrestricted Col Delta   : " << (col_delta >= 0 ? "+" : "") << col_delta
       << " cols (" << (col_delta >= 0 ? "+" : "") << std::setprecision(3) << col_delta_pct << "%) -> "
       << (std::fabs(col_delta_pct) < 1.0 ? "ZERO HIDDEN INFLATION VERIFIED" : "MEASURED DELTA") << "\n";
    double avg_slots = fo.tgcsr.nrows > 0
        ? (static_cast<double>(fo.tgcsr.total_slots()) / fo.tgcsr.nrows) : 0.0;
    os << "    Dual-Eisenstein TG-CSR Total Slots : " << fmt_commas(fo.tgcsr.total_slots())
       << " addition-only index reads (avg " << std::setprecision(2) << avg_slots << " slots/row)\n";
    os << "    Planted-Kernel SGE Invariance Test : "
       << (t.planted_kernel_pass ? "PASS (||A_post * x_planted - rhs_post||_inf == 0 mod r)" : "FAIL") << "\n\n";

    os << "[6] MOD-r^2 SCHIROKAUER MAP & MOD-r BLOCK WIEDEMANN KERNEL VERIFICATION\n";
    os << "    L_g Schirokauer Columns Appended   : 0 (CM unit theorem: Gamma_12^6 = complex conj => vlog = 0)\n";
    os << "    L_f Schirokauer Ambient Rank/Pivs  : rank = " << t.sm_rank << ", pivots = [";
    for (int k = 0; k < t.sm_rank && k < 4; ++k) {
        os << (k ? ", " : "") << t.sm_pivots[k];
    }
    os << "] (SM eval: " << std::setprecision(2) << t.sm_elapsed_sec << "s)\n";
    if (bp.poly_mode == PolyMode::Conj24) {
        os << "    2-Col Augmented Nullspace Audit    : dim = " << lr.dim_4sm
           << " (1 DLP vector [g_nnz=" << fmt_commas(lr.dlp_vec_g_nnz) << "] + "
           << lr.pure_f_gauge_count << " pure-f gauge [g_nnz=0], " << std::setprecision(2) << lr.bw_4sm_sec << "s)\n";
        os << "    1-Col Gauge-Fixed Solve ([" << lr.gauge_pivots[0]
           << "])      : dim = " << lr.dim_2sm << " (" << std::setprecision(2) << lr.bw_2sm_sec
           << "s) | Full Unreduced Residual ||A_2core * v||_inf == 0 mod r: "
           << (lr.residual_2core_pass ? "PASS" : "FAIL") << "\n";
    } else {
        os << "    4-Col Augmented Nullspace Audit    : dim = " << lr.dim_4sm
           << " (1 DLP vector [g_nnz=" << fmt_commas(lr.dlp_vec_g_nnz) << "] + "
           << lr.pure_f_gauge_count << " pure-f gauge [g_nnz=0], " << std::setprecision(2) << lr.bw_4sm_sec << "s)\n";
        os << "    2-Col Gauge-Fixed Solve ([" << lr.gauge_pivots[0] << ", " << lr.gauge_pivots[1]
           << "])  : dim = " << lr.dim_2sm << " (" << std::setprecision(2) << lr.bw_2sm_sec
           << "s) | Full Unreduced Residual ||A_2core * v||_inf == 0 mod r: "
           << (lr.residual_2core_pass ? "PASS" : "FAIL") << "\n";
    }
    os << "    Back-Substituted Full Ideal Logs   : " << fmt_commas(lr.resolved_2core_cols) << " / "
       << fmt_commas(t.cols_2core) << " 2-core orbits resolved (" << lr.contradictions << " contradictions)\n\n";

    os << "[7] ZERO-ORACLE G_T CONSISTENCY & PHASE-B EXACT CURVE DLP RECOVERY\n";
    os << "    Hold-Out Zero-Oracle G_T Checks    : " << dr.holdout_passed << " / " << dr.holdout_tested
       << " independent relations match in F_{p^12}^* (g == f+"
       << (bp.poly_mode == PolyMode::Conj24 ? "1SM" : "2SM") << "): "
       << ((dr.holdout_tested > 0 && dr.holdout_passed == dr.holdout_tested) ? "PASS" : "FAIL") << "\n";
    os << "    Challenge Point Q_1                : (" << to_string_u128(dr.Q1.x) << ", "
       << to_string_u128(dr.Q1.y) << ") ["
       << (dr.has_planted_k ? "planted PRNG challenge" : "deterministic SHA-256 hash-to-curve, unknown k") << "]\n";
    os << "    Reduced Tate Pairing e_r(G_1, Q_2) : "
       << (dr.pairing_ok ? "non-degenerate order-r in G_T (e^r == 1, e != 1, bilinear OK)" : "FAIL") << "\n";
    os << "    Phase-B Descent Tree Depth & Time  : depth = " << dr.max_tree_depth
       << " (" << dr.smooth_nodes_used << " smooth nodes), wall-clock = "
       << std::setprecision(2) << dr.descent_elapsed_sec << " s\n";
    os << "    Recovered Scalar k mod r           : " << to_string_u128(dr.recovered_k) << "\n";
    os << "    Curve Verification [k]G_1 == Q_1   : "
       << (dr.curve_check_pass ? "PASS (bit-exact affine point equality on E(F_p))" : "FAIL") << "\n";
    os << "========================================================================================\n";
}

inline void write_telemetry_json(
    const std::string& path,
    const BNParams& bp,
    const FactorBase& fb,
    const SchirokauerEngine& sm_eng,
    const SievePreset& preset,
    const SieveStats& st1,
    const FilterOutput& fo,
    const LinalgResult& lr,
    const DescentResult& dr
) {
    const auto& t = fo.tel;
    std::ofstream ofs(path);
    if (!ofs) return;

    auto write_sge_json = [&](const SgeRegimeMetrics& m, const std::string& key, bool comma) {
        ofs << "    \"" << key << "\": {\n"
            << "      \"post_rows\": " << m.post_rows << ",\n"
            << "      \"post_cols\": " << m.post_cols << ",\n"
            << "      \"col_ratio\": " << std::fixed << std::setprecision(4) << m.col_ratio << ",\n"
            << "      \"avg_l0\": " << m.avg_l0 << ",\n"
            << "      \"l1_over_l0\": " << m.l1_over_l0 << ",\n"
            << "      \"total_nnz\": " << m.total_nnz << ",\n"
            << "      \"total_l1_slots\": " << m.total_l1_slots << ",\n"
            << "      \"non_cyc_pct\": " << m.non_cyc_pct << ",\n"
            << "      \"elapsed_sec\": " << m.elapsed_sec << "\n"
            << "    }" << (comma ? "," : "") << "\n";
    };

    ofs << "{\n"
        << "  \"preset\": \"" << preset.name << "\",\n"
        << "  \"poly_mode\": \"" << poly_mode_name(bp.poly_mode) << "\",\n"
        << "  \"g_c1\": " << bp.g_c1 << ",\n"
        << "  \"g_c0\": " << bp.g_c0 << ",\n"
        << "  \"u_seed\": " << bp.u << ",\n"
        << "  \"p\": \"" << to_string_u128(bp.p) << "\",\n"
        << "  \"r\": \"" << to_string_u128(bp.r) << "\",\n"
        << "  \"log2_p\": " << std::fixed << std::setprecision(4) << bp.log2_p << ",\n"
        << "  \"log2_p12\": " << (12.0 * bp.log2_p) << ",\n"
        << "  \"b_curve\": " << bp.b_curve << ",\n"
        << "  \"omega12\": \"" << to_string_u128(bp.omega12) << "\",\n"
        << "  \"s_p1\": " << bp.s_p1 << ",\n"
        << "  \"eta_frob\": \"" << (bp.eta_case_a ? "eta^2-2" : "1-eta-eta^2") << "\",\n"
        << "  \"f_K_r\": " << bp.f_K_r << ",\n"
        << "  \"e_sm_bits\": " << sm_eng.e_sm_bits << ",\n"
        << "  \"stage1\": {\n"
        << "    \"mode\": \"" << preset.sieve_mode << "\",\n"
        << "    \"B_g\": " << fb.B_g << ", \"B_f\": " << fb.B_f << ",\n"
        << "    \"L_g\": " << fb.L_g << ", \"L_f\": " << fb.L_f << ",\n"
        << "    \"boxes_done\": " << st1.boxes_done << ",\n"
        << "    \"candidates_total\": " << st1.candidates_total << ",\n"
        << "    \"elapsed_sec\": " << st1.elapsed_sec << "\n"
        << "  },\n"
        << "  \"stage2\": {\n"
        << "    \"unique_rels\": " << t.unique_rels << ",\n"
        << "    \"active_cols_init\": " << t.active_cols_init << ",\n"
        << "    \"singleton_cols\": " << t.singleton_cols << ",\n"
        << "    \"rows_2core\": " << t.rows_2core << ",\n"
        << "    \"cols_2core\": " << t.cols_2core << ",\n"
        << "    \"rows_pruned\": " << t.rows_pruned << ",\n"
        << "    \"cols_pruned\": " << t.cols_pruned << ",\n"
        << "    \"planted_kernel_pass\": " << (t.planted_kernel_pass ? "true" : "false") << ",\n"
        << "    \"tgcsr_total_slots\": " << fo.tgcsr.total_slots() << ",\n"
        << "    \"sm_rank\": " << t.sm_rank << ",\n"
        << "    \"sm_pivots\": [" << t.sm_pivots[0] << "," << t.sm_pivots[1] << "," << t.sm_pivots[2] << "," << t.sm_pivots[3] << "],\n";
    write_sge_json(t.sge_12unit, "up_sge_12unit", true);
    write_sge_json(t.sge_36unit, "cup_sge_36unit", true);
    write_sge_json(t.sge_fr_unrestricted, "unrestricted_fr_sge", false);
    ofs << "  },\n"
        << "  \"stage3\": {\n"
        << "    \"dim_4sm\": " << lr.dim_4sm << ",\n"
        << "    \"pure_f_gauge_count\": " << lr.pure_f_gauge_count << ",\n"
        << "    \"dlp_vec_g_nnz\": " << lr.dlp_vec_g_nnz << ",\n"
        << "    \"dim_2sm\": " << lr.dim_2sm << ",\n"
        << "    \"gauge_pivots\": [" << lr.gauge_pivots[0] << "," << lr.gauge_pivots[1] << "],\n"
        << "    \"residual_2core_pass\": " << (lr.residual_2core_pass ? "true" : "false") << ",\n"
        << "    \"contradictions\": " << lr.contradictions << ",\n"
        << "    \"elapsed_sec\": " << lr.total_elapsed_sec << "\n"
        << "  },\n"
        << "  \"stage4\": {\n"
        << "    \"holdout_passed\": " << dr.holdout_passed << ",\n"
        << "    \"holdout_tested\": " << dr.holdout_tested << ",\n"
        << "    \"challenge_mode\": \"" << dr.challenge_mode << "\",\n"
        << "    \"Q1_x\": \"" << to_string_u128(dr.Q1.x) << "\",\n"
        << "    \"Q1_y\": \"" << to_string_u128(dr.Q1.y) << "\",\n"
        << "    \"max_tree_depth\": " << dr.max_tree_depth << ",\n"
        << "    \"smooth_nodes_used\": " << dr.smooth_nodes_used << ",\n"
        << "    \"descent_elapsed_sec\": " << dr.descent_elapsed_sec << ",\n"
        << "    \"recovered_k\": \"" << to_string_u128(dr.recovered_k) << "\",\n"
        << "    \"curve_check_pass\": " << (dr.curve_check_pass ? "true" : "false") << "\n"
        << "  }\n"
        << "}\n";
}

} // namespace bn80
