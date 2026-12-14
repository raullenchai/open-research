#pragma once

#include "bn_params.hpp"
#include "filter_upsge.hpp"
#include "int_wide.hpp"
#include <array>
#include <vector>

namespace bn80 {

struct LinalgResult {
    // 4-SM Augmented Nullspace Audit
    int dim_4sm = 0;
    int pure_f_gauge_count = 0;
    u64 dlp_vec_g_nnz = 0;
    bool residual_4sm_pass = false;

    // 2-SM Gauge-Fixed Solve (default pivots [6, 18])
    std::array<int, 2> gauge_pair_idx = {0, 1}; // indices into sm_pivots[0..3]
    std::array<int, 2> gauge_pivots = {6, 18};
    int dim_2sm = 0;
    bool residual_2core_pass = false;
    u64 resolved_2core_cols = 0;
    u64 contradictions = 0;

    // Canonical 1D virtual-log solution on full 2-core + 4 SM weights (2 non-zero for gauge-fixed)
    std::vector<u128> vlogs_2core; // size = fo.cols_2core_ideals.size()
    std::array<u128, 4> sm_weights{};

    double bw_4sm_sec = 0.0;
    double bw_2sm_sec = 0.0;
    double total_elapsed_sec = 0.0;
};

// Run Stage 3: Multi-threaded 80-bit TG-CSR Block Wiedemann mod r,
// 4-SM dim=3 audit + 2-SM gauge-fixed dim=1 solve + full 2-core residual verification.
LinalgResult run_stage3_linalg_bw(
    const BNParams& bp,
    const FilterOutput& fo,
    int threads = 0,
    bool quiet = false
);

} // namespace bn80
