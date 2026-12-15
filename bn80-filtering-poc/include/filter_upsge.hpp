#pragma once

#include "bn_params.hpp"
#include "cyc_ring.hpp"
#include "factor_base.hpp"
#include "int_wide.hpp"
#include "schirokauer.hpp"
#include "sieve_mitm.hpp"
#include <array>
#include <cstdint>
#include <vector>

namespace bn80 {

// ============================================================================
// Sparse Cyclotomic Matrix Row (Z[zeta_12] entries)
// ============================================================================
struct CycEntry {
    u32 col = 0;
    CycVal val;
};

struct CycRow {
    std::vector<CycEntry> entries;
    u32 rel_id = 0; // index into FilterOutput::unique_rels
};

// ============================================================================
// Back-Substitution Record for Each Eliminated Pivot Column
// Equation at elimination time:
//   v_piv * x[piv_col] + sum_j entries[j].val * x[entries[j].col] + sum_{k=0}^3 sm[k] * x_sm[k] == 0 (mod r)
// So x[piv_col] = -inv_piv * (sum_j entries[j].val * x[entries[j].col] + sum_k sm[k] * x_sm[k]) mod r
// ============================================================================
struct SgePivotStep {
    u32 piv_col = 0;
    CycVal inv_piv;
    std::vector<CycEntry> entries; // remaining non-pivot columns in pivot row
    std::array<u128, 4> sm_vals{}; // transformed 4 SM values of pivot row mod r
};

// ============================================================================
// 12-Bucket Dual-Eisenstein Addition-Only TG-CSR Sparse Matrix
// ============================================================================
struct TgCsrMatrix {
    u32 nrows = 0;
    u32 ncols = 0; // sparse core ideal columns (excluding the 4 dense SM columns)
    // For each row r and bucket b in [0..11], col indices sit in col_idx[row_ptr[r*12+b] .. row_ptr[r*12+b+1])
    std::vector<u32> row_ptr;  // size nrows * 12 + 1
    std::vector<u32> col_idx;  // flat addition-only index array
    std::vector<std::array<u128, 4>> sm_cols; // 4 dense SM columns mod r, size nrows

    u64 total_slots() const { return col_idx.size(); }
};

struct SgeRegimeMetrics {
    std::string label;
    u64 post_rows = 0;
    u64 post_cols = 0;
    double col_ratio = 1.0;
    double avg_l0 = 0.0;
    double l1_over_l0 = 1.0;
    u64 total_nnz = 0;
    u64 total_l1_slots = 0;
    double non_cyc_pct = 0.0;
    double elapsed_sec = 0.0;
};

struct FilterTelemetry {
    // Dedup & Folding ledger
    u64 raw_input_rels = 0;
    u64 rejected_subfield = 0;
    u64 rejected_dupes = 0;
    u64 rejected_invalid = 0;
    u64 unique_rels = 0;
    u64 active_cols_init = 0;
    double init_avg_l0 = 0.0;
    u64 lp_g_seen = 0;
    u64 lp_f_seen = 0;

    // Empirical LP distribution & Zipf fit
    double g_lp_pct[3] = {0, 0, 0}; // 0LP, 1LP, 2+LP
    double f_lp_pct[3] = {0, 0, 0};
    double g_lp_mean = 0.0;
    double f_lp_mean = 0.0;
    double lp_top10_emp = 0.0;
    double lp_top10_zipf = 0.0;
    double lp_ks_stat = 0.0;
    u64 singleton_cols = 0;

    // 2-core & excess pruning
    u64 rows_2core = 0;
    u64 cols_2core = 0;
    u64 fb_cols_2core = 0;
    u64 rows_pruned = 0;
    u64 cols_pruned = 0;
    double pruned_avg_l0 = 0.0;

    // 3-regime SGE ablation
    SgeRegimeMetrics sge_12unit;
    SgeRegimeMetrics sge_36unit;
    SgeRegimeMetrics sge_fr_unrestricted;
    bool planted_kernel_pass = false;

    // Schirokauer audit
    int sm_rank = 0;
    std::array<int, 4> sm_pivots = {6, 18, 30, 42};
    double sm_elapsed_sec = 0.0;
    double total_elapsed_sec = 0.0;
};

struct FilterOutput {
    FilterTelemetry tel;

    // All unique verified relations
    std::vector<RawRelation> unique_rels;
    // Full 2-core columns (canonical IdealKey per 2-core column ID 0..cols_2core-1)
    std::vector<IdealKey> cols_2core_ideals;
    // Full unreduced 2-core rows (column IDs in 0..cols_2core-1) for exact residual verification
    std::vector<CycRow> rows_2core;
    std::vector<std::array<u128, 4>> rows_2core_sm; // computed for 2-core residual verification

    // Mapping between post-UP-SGE core columns [0..core.ncols-1] and 2-core column IDs
    std::vector<u32> core_col_to_2core;
    std::vector<i32> col2core_to_core; // -1 if eliminated during UP-SGE

    // Primary 12-Unit UP-SGE TG-CSR matrix + back-substitution history
    TgCsrMatrix tgcsr;
    std::vector<SgePivotStep> sge_history;

    // Independent hold-out relations (excluded from UP-SGE & linalg, all ideals in 2-core!)
    std::vector<u32> holdout_rel_ids;
    std::vector<CycRow> holdout_rows_2core; // column IDs in 0..cols_2core-1
};

// Run full Stage 2: Q_HASH dedup, self-verifying folding, LP/Zipf stats,
// 2-core + pruning, 3-regime SGE ablation, planted-kernel test, and mod-r^2 SM.
FilterOutput run_stage2_filter_upsge(
    const BNParams& bp,
    const FactorBase& fb,
    const SchirokauerEngine& sm_eng,
    const std::vector<RawRelation>& raw_rels,
    double w_target = 90.0,
    int threads = 0,
    bool run_ablation = true,
    bool quiet = false,
    const std::string& dump_singletons_path = ""
);

// Run Stage 2 filtering (2-core purge, safe excess pruning, 3-regime UP-SGE ablation,
// planted-kernel invariance test, SM row-op replay, and 12-bucket TG-CSR export) directly
// on a pre-built Z[zeta_12] sparse matrix + 4-SM columns (used by --benchmark-filtering
// and unit tests).
FilterOutput run_stage2_sge_on_matrix(
    const BNParams& bp,
    const std::vector<IdealKey>& all_ideals,
    const std::vector<CycRow>& init_rows,
    const std::vector<std::array<u128, 4>>& init_sm,
    u64 B_g,
    u64 B_f,
    double w_target = 90.0,
    bool run_ablation = true
);

// Synthetic Zipf-1/(p ln p) C_12-folded STNFS matrix generator for standalone filtering &
// Block Wiedemann benchmarking (strictly labeled SYNTHETIC — never used for real DLP claims).
struct SyntheticBenchmarkInput {
    std::vector<IdealKey> ideals;
    std::vector<CycRow> rows;
    std::vector<std::array<u128, 4>> sm_cols;
    std::vector<u128> planted_dlp_vlogs; // true planted virtual logs mod r (for exact check)
    std::array<u128, 4> planted_dlp_sm{};
    u64 B_g = 0;
    u64 B_f = 0;
};

SyntheticBenchmarkInput generate_zipf_c12_benchmark_matrix(
    const BNParams& bp,
    u64 n_rows,
    u64 n_fb_g,
    u64 n_fb_f,
    u64 n_lp_g,
    u64 n_lp_f,
    u64 seed = 0xB802026ULL,
    u64 B_g_actual = 0,
    u64 L_g_actual = 0,
    u64 B_f_actual = 0,
    u64 L_f_actual = 0
);

// Back-substitute post-SGE core solution (size core.ncols) + 4 SM weights into full 2-core vector
std::vector<u128> back_substitute_sge(
    const FilterOutput& fo,
    const BNParams& bp,
    const std::vector<u128>& x_core,
    const std::array<u128, 4>& x_sm
);

} // namespace bn80
