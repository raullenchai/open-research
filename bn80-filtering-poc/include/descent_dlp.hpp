#pragma once

#include "bn_params.hpp"
#include "factor_base.hpp"
#include "filter_upsge.hpp"
#include "int_wide.hpp"
#include "linalg_bw.hpp"
#include "pairing_bn.hpp"
#include "schirokauer.hpp"
#include <string>

namespace bn80 {

struct DescentResult {
    // Hold-out zero-oracle G_T consistency audit
    u64 holdout_tested = 0;
    u64 holdout_passed = 0;

    // Challenge point & pairing check
    std::string challenge_mode = "unknown";
    EcPointFp Q1;
    bool pairing_ok = false;
    bool has_planted_k = false;
    u128 planted_k = 0;

    // Phase-B descent metrics
    int max_tree_depth = 0;
    int smooth_nodes_used = 0;
    double descent_elapsed_sec = 0.0;

    // Recovered secret scalar k mod r and exact curve check [k]G_1 == Q_1
    u128 recovered_k = 0;
    bool curve_check_pass = false;
    double total_elapsed_sec = 0.0;
};

// Run Stage 4: 100/100 Hold-out G_T Audit + Optimal/Tate Pairing + Phase-B Descent -> [k]G_1 == Q_1
DescentResult run_stage4_descent_dlp(
    const BNParams& bp,
    const FactorBase& fb,
    const SchirokauerEngine& sm_eng,
    const FilterOutput& fo,
    const LinalgResult& lr,
    const std::string& challenge_mode = "unknown", // "unknown" or "planted"
    u64 planted_seed = 42,
    int threads = 0,
    bool quiet = false
);

} // namespace bn80
