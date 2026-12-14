#pragma once

#include "bn_params.hpp"
#include "factor_base.hpp"
#include "int_wide.hpp"
#include "k635_ring.hpp"
#include "lll_12d.hpp"
#include <atomic>
#include <cstdint>
#include <string>
#include <vector>

namespace bn80 {

// ============================================================================
// 6D Integer Ball with 1-Add-Per-Node Spanning Tree
// ============================================================================
struct Ball6D {
    std::vector<std::array<int8_t, 6>> pts;
    std::vector<u32> parent;
    std::vector<uint8_t> step_dim;
    std::vector<int8_t> step_sgn; // +1 or -1

    // Build full ball {z in Z^6 : ||z||_2^2 <= r_sq} (half_space=false)
    // or half-space {z in Z^6 : 1 <= ||z||_2^2 <= r_sq, first_nz(z) > 0} (half_space=true)
    void build(int r_sq, bool half_space);

    // Evaluate linear form mod ell across [0, limit) ball points using 1 add + cmov per node
    inline void eval_mod(const u32 step[6], u32 ell, u32* out, size_t limit = 0) const {
        u32 neg_step[6];
        for (int d = 0; d < 6; ++d) {
            neg_step[d] = (step[d] == 0) ? 0 : (ell - step[d]);
        }
        const size_t n = (limit > 0 && limit < pts.size()) ? limit : pts.size();
        if (n == 0) return;
        out[0] = 0; // Index 0 is always origin (virtual origin for half_space)
        for (size_t i = 1; i < n; ++i) {
            u32 delta = (step_sgn[i] > 0) ? step[step_dim[i]] : neg_step[step_dim[i]];
            u32 v = out[parent[i]] + delta;
            if (v >= ell) v -= ell;
            out[i] = v;
        }
    }
};

// ============================================================================
// Raw Relation Record (Self-Verifying: Only 12 integer coordinates + optional q hint)
// ============================================================================
struct RawRelation {
    K6i64 a0{};
    K6i64 a1{};
    u64 q_hint = 1; // 1 for q1 mode, special-q prime for sq-f mode
};

struct SieveStats {
    u64 boxes_done = 0;
    u64 candidates_total = 0;
    u64 g_sieve_survivors = 0;
    u64 g_smooth_count = 0;
    u64 raw_smooth_relations = 0;
    u64 rejected_subfield = 0;
    u64 rejected_dupes = 0;
    u64 unique_relations = 0;
    double elapsed_sec = 0.0;
};

struct SieveConfig {
    std::string mode = "sq-f"; // "sq-f", "sq-g", or "q1"
    u64 B_g = 0;
    u64 B_f = 0;
    u64 L_g = 0;
    u64 L_f = 0;
    int r6_sq = 12;
    int r6_in_sq = 0;  // 0 => use r6_sq
    int r6_out_sq = 0; // 0 => use r6_sq
    int q1_r_in_sq = 14;
    int q1_r_out_sq = 16;
    double skew = 0.0;        // 0.0 => auto (0.75 for Special48, 0.5*sqrt(c0/c1) for Conj24)
    double sieve_slack = 0.0; // 0.0 => auto (10.0 for Special48, 18.0 for Conj24)
    int max_lp = 2;           // Max large primes per side (2 = standard 2LP, 3/4 = multi-LP)
    u64 q_min_override = 0;   // 0 => auto (181 for Conj24, B/2 for Special48)
    u64 target_unique_rels = 7519;
    u64 q_start = 0;
    u64 q_end = 0; // 0 = auto (until target_unique_rels reached)
    int threads = 0;
    std::string out_rels_path;
    std::string ckpt_path;
    std::string q_list_path;
    bool quiet = false;
};

// Exactness unit-test helper: returns MITM byte score array for a single basis & subset of g-ideals
std::vector<uint8_t> mitm_score_box_exact_test(
    const std::array<Vec12i64, 12>& basis,
    const Ball6D& ball_in,
    const Ball6D& ball_out,
    const std::vector<GSideIdeal>& ideals,
    u32 max_ell
);

// Run multi-threaded Stage 1 MITM Siever + 2LP Cofactoring + JSONL checkpointing
SieveStats run_stage1_sieve(
    const BNParams& bp,
    const FactorBase& fb,
    const SieveConfig& cfg,
    std::vector<RawRelation>& out_rels
);

// Load relations from JSONL file (supports merged shards!)
std::vector<RawRelation> load_relations_jsonl(const std::string& path);

} // namespace bn80
