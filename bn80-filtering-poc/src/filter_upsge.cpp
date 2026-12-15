#include "filter_upsge.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <thread>
#include <unordered_map>
#include <unordered_set>

namespace bn80 {

// ============================================================================
// Fast Radix-2^64 Divisibility Helper (local to Stage 2 self-verifying parse)
// ============================================================================
struct Stage2FastDiv {
    u32 p = 0;
    u32 p64 = 0, p128 = 0, p192 = 0, p256 = 0;
    u64 inv64 = 0, lim64 = 0;

    static Stage2FastDiv make(u32 prime) {
        Stage2FastDiv fd;
        fd.p = prime;
        u64 p64 = static_cast<u64>((static_cast<u128>(1) << 64) % prime);
        u64 p128 = (p64 * p64) % prime;
        u64 p192 = (p128 * p64) % prime;
        u64 p256 = (p192 * p64) % prime;
        fd.p64 = static_cast<u32>(p64);
        fd.p128 = static_cast<u32>(p128);
        fd.p192 = static_cast<u32>(p192);
        fd.p256 = static_cast<u32>(p256);
        u64 inv = 1;
        for (int i = 0; i < 6; ++i) inv *= (2ULL - static_cast<u64>(prime) * inv);
        fd.inv64 = inv;
        fd.lim64 = UINT64_MAX / prime;
        return fd;
    }

    inline bool divides(const Int320& x) const {
        if ((x.w[5] | x.w[6] | x.w[7]) != 0) return x.mod_u64(p) == 0;
        if ((x.w[1] | x.w[2] | x.w[3] | x.w[4]) == 0) return (x.w[0] * inv64) <= lim64;
        u128 s = static_cast<u128>(x.w[0])
               + static_cast<u128>(x.w[1]) * p64
               + static_cast<u128>(x.w[2]) * p128
               + static_cast<u128>(x.w[3]) * p192
               + static_cast<u128>(x.w[4]) * p256;
        u128 s2 = static_cast<u128>(static_cast<u64>(s))
                + static_cast<u128>(static_cast<u64>(s >> 64)) * p64;
        u64 lo = static_cast<u64>(s2);
        u64 hi = static_cast<u64>(s2 >> 64);
        if (hi) {
            u64 sum = lo + hi * p64;
            if (sum < lo) sum += p64;
            lo = sum;
        }
        return (lo * inv64) <= lim64;
    }
};

// Factor an Int320 norm using small primes + split prime table + 128-bit rho
static bool factor_norm_full(
    Int320 n,
    u64 hint_q,
    u64 max_lp,
    const std::vector<u64>& extra_zero_strip,
    const std::vector<u32>& small_256,
    const std::vector<Stage2FastDiv>& split_fast,
    std::vector<std::pair<u64, int>>& prime_powers
) {
    prime_powers.clear();
    if (n.is_zero()) return false;
    n.strip_small(2); n.strip_small(3); n.strip_small(5); n.strip_small(7);
    for (u64 rp : extra_zero_strip) {
        if (n.fits_u128() && n.to_u128() == 1) break;
        while (n.try_div_u64(rp)) {}
    }

    std::vector<u64> raw_facs;
    if (hint_q > 7) {
        while (n.try_div_u64(hint_q)) raw_facs.push_back(hint_q);
    }
    for (u32 p : small_256) {
        if (n.fits_u128() && n.to_u128() == 1) break;
        while (n.try_div_u64(p)) raw_facs.push_back(p);
    }
    for (const auto& fd : split_fast) {
        if (n.fits_u128() && n.to_u128() == 1) break;
        if (fd.p <= 256) continue;
        if (fd.divides(n)) {
            while (fd.divides(n)) {
                n.div_rem_u64(fd.p);
                raw_facs.push_back(fd.p);
            }
        }
    }
    if (!n.fits_u128()) return false;
    u128 rem = n.to_u128();
    if (rem > 1) {
        if (!factor_smooth_u128(rem, max_lp, raw_facs, 12000)) return false;
    }
    std::sort(raw_facs.begin(), raw_facs.end());
    for (u64 p : raw_facs) {
        if (!prime_powers.empty() && prime_powers.back().first == p) {
            ++prime_powers.back().second;
        } else {
            prime_powers.push_back({p, 1});
        }
    }
    return true;
}

// ============================================================================
// Internal Row-Operation Log for SM Replay & Planted-Kernel Verification
// ============================================================================
struct SgeRowOp {
    u32 dst_row = 0;
    u32 piv_row = 0;
    CycVal mult; // dst_row -= mult * piv_row
};

// ============================================================================
// Cyclotomic UP-SGE / CUP-SGE Engine (unit_mode = 12 or 36)
// ============================================================================
struct CycSgeResult {
    SgeRegimeMetrics metrics;
    std::vector<CycRow> post_rows;     // column IDs remapped to 0..post_cols-1
    std::vector<u32> post_row_orig_id; // original pruned-2core row index for each post row
    std::vector<u32> core_col_to_in;   // post_col -> input pruned-2core col
    std::vector<i32> in_col_to_core;   // input col -> post_col (-1 if eliminated)
    std::vector<SgePivotStep> history;
    std::vector<u32> history_piv_row;  // original pruned-2core row index of each pivot step
    std::vector<SgeRowOp> row_ops;
    bool planted_pass = false;
};

static CycSgeResult run_sge_cyclotomic(
    const std::vector<CycRow>& in_rows,
    u32 n_cols,
    u64 full_2core_cols,
    int unit_mode, // 12 or 36
    double w_target,
    const BNParams& bp,
    bool do_planted_check
) {
    auto t0 = std::chrono::steady_clock::now();
    CycSgeResult res;
    res.metrics.label = (unit_mode == 12)
        ? "12-Unit Z[zeta_12] UP-SGE (+-z^j)"
        : "36-Unit Z[zeta_12] CUP-SGE";

    const u32 n_rows = static_cast<u32>(in_rows.size());
    std::vector<std::vector<CycEntry>> rows(n_rows);
    for (u32 r = 0; r < n_rows; ++r) {
        rows[r] = in_rows[r].entries;
        std::sort(rows[r].begin(), rows[r].end(),
                  [](const CycEntry& a, const CycEntry& b) { return a.col < b.col; });
    }

    // Planted-kernel test setup (deterministic PRNG vector x_planted in F_r^{n_cols})
    const Mont128& mr = bp.mont_r;
    std::vector<u128> x_planted;
    std::vector<u128> rhs_planted;
    if (do_planted_check) {
        x_planted.resize(n_cols);
        std::mt19937_64 rng(0xB80F17E2ULL);
        for (u32 c = 0; c < n_cols; ++c) {
            u128 v = (static_cast<u128>(rng()) << 64) | rng();
            x_planted[c] = v % bp.r;
        }
        rhs_planted.assign(n_rows, 0);
        for (u32 r = 0; r < n_rows; ++r) {
            u128 acc = 0;
            for (const auto& e : rows[r]) {
                u128 ev = e.val.eval_mod_r(bp.omega12, mr);
                acc = mr.add_raw(acc, mr.mul_std(ev, x_planted[e.col]));
            }
            rhs_planted[r] = acc;
        }
    }

    std::vector<uint8_t> row_alive(n_rows, 1);
    std::vector<uint8_t> col_alive(n_cols, 1);
    std::vector<u32> col_weight(n_cols, 0);
    std::vector<std::vector<u32>> col_rows(n_cols);

    u64 total_nnz = 0;
    u64 alive_r = 0;
    u64 alive_c = 0;
    for (u32 r = 0; r < n_rows; ++r) {
        if (rows[r].empty()) {
            row_alive[r] = 0;
            continue;
        }
        ++alive_r;
        total_nnz += rows[r].size();
        for (const auto& e : rows[r]) {
            col_rows[e.col].push_back(r);
            ++col_weight[e.col];
        }
    }
    for (u32 c = 0; c < n_cols; ++c) {
        if (col_weight[c] > 0) ++alive_c;
        else col_alive[c] = 0;
    }

    auto find_unit_idx = [unit_mode](const CycVal& v) -> int {
        return (unit_mode == 12) ? cyc_units().find_unit12(v) : cyc_units().find_unit36(v);
    };

    const u64 fill_cap = 400;
    std::vector<CycEntry> merged;
    merged.reserve(512);

    // Helper: eliminate a single column c if it has a valid unit pivot within pass_w & fill_cap
    auto try_eliminate_col = [&](u32 c, u32 max_w) -> bool {
        if (!col_alive[c]) return false;
        if (col_weight[c] == 0) { col_alive[c] = 0; --alive_c; return false; }
        if (col_weight[c] > max_w) return false;

        // Clean stale dead rows from col_rows[c] and find best unit pivot row
        std::vector<u32> live_inc;
        live_inc.reserve(col_weight[c]);
        int best_rp = -1;
        int best_unit_idx = -1;
        size_t best_len = SIZE_MAX;

        for (u32 r : col_rows[c]) {
            if (!row_alive[r]) continue;
            // Verify c is actually still in rows[r]
            auto it = std::lower_bound(rows[r].begin(), rows[r].end(), c,
                [](const CycEntry& e, u32 col) { return e.col < col; });
            if (it == rows[r].end() || it->col != c) continue;
            live_inc.push_back(r);
            int uidx = find_unit_idx(it->val);
            if (uidx >= 0 && rows[r].size() < best_len) {
                best_len = rows[r].size();
                best_rp = static_cast<int>(r);
                best_unit_idx = uidx;
            }
        }
        col_rows[c].swap(live_inc);
        col_weight[c] = static_cast<u32>(col_rows[c].size());
        if (col_weight[c] == 0) { col_alive[c] = 0; --alive_c; return false; }
        if (col_weight[c] > max_w || best_rp < 0) return false;

        const u32 rp = static_cast<u32>(best_rp);
        const u64 cw = col_weight[c];
        const u64 score = (best_len > 0) ? (best_len - 1) : 0;
        if (cw >= 2 && score * (cw - 1) > fill_cap) return false;

        const CycVal inv_piv = cyc_units().inv_units[static_cast<size_t>(best_unit_idx)];

        // Extract pivot row entries excluding pivot column c
        std::vector<CycEntry> piv_rest;
        piv_rest.reserve(rows[rp].size() - 1);
        for (const auto& e : rows[rp]) {
            if (e.col != c) piv_rest.push_back(e);
        }

        // Overflow + orphan-column dry-check before mutating any row:
        // Never commit a pivot that overflows safe CycVal bounds OR drives another alive
        // column's weight to 0 (which would orphan that column out of both history & core).
        std::vector<u32> cancel_cnt(piv_rest.size(), 0);
        for (u32 r : col_rows[c]) {
            if (r == rp) continue;
            auto it = std::lower_bound(rows[r].begin(), rows[r].end(), c,
                [](const CycEntry& e, u32 col) { return e.col < col; });
            CycVal mult = it->val * inv_piv;
            if (mult.overflows_safe(1LL << 22)) return false;
            const auto& rr = rows[r];
            size_t ri = 0;
            for (size_t pj = 0; pj < piv_rest.size(); ++pj) {
                const auto& pe = piv_rest[pj];
                CycVal prod = mult * pe.val;
                if (prod.overflows_safe(1LL << 24)) return false;
                while (ri < rr.size() && rr[ri].col < pe.col) ++ri;
                if (ri < rr.size() && rr[ri].col == pe.col) {
                    CycVal nv = rr[ri].val - prod;
                    if (nv.is_zero()) ++cancel_cnt[pj];
                }
            }
        }
        for (size_t pj = 0; pj < piv_rest.size(); ++pj) {
            if (1U + cancel_cnt[pj] >= col_weight[piv_rest[pj].col]) return false;
        }

        // Commit elimination!
        row_alive[rp] = 0;
        --alive_r;
        col_alive[c] = 0;
        --alive_c;
        total_nnz -= rows[rp].size();
        for (const auto& pe : piv_rest) {
            if (col_weight[pe.col] > 0) --col_weight[pe.col];
        }

        SgePivotStep step;
        step.piv_col = c;
        step.inv_piv = inv_piv;
        step.entries = piv_rest;
        res.history.push_back(std::move(step));
        res.history_piv_row.push_back(rp);

        for (u32 r : col_rows[c]) {
            if (r == rp) continue;
            auto it = std::lower_bound(rows[r].begin(), rows[r].end(), c,
                [](const CycEntry& e, u32 col) { return e.col < col; });
            CycVal mult = it->val * inv_piv;

            res.row_ops.push_back({r, rp, mult});
            if (do_planted_check) {
                u128 mv = mult.eval_mod_r(bp.omega12, mr);
                rhs_planted[r] = mr.sub_raw(rhs_planted[r], mr.mul_std(mv, rhs_planted[rp]));
            }

            // Merge rows[r] - mult * piv_rest (skipping column c)
            const size_t old_sz = rows[r].size();
            merged.clear();
            size_t i = 0, j = 0;
            const auto& rr = rows[r];
            while (i < rr.size() && j < piv_rest.size()) {
                if (rr[i].col == c) { ++i; continue; }
                if (rr[i].col < piv_rest[j].col) {
                    merged.push_back(rr[i++]);
                } else if (piv_rest[j].col < rr[i].col) {
                    CycVal nv = -(mult * piv_rest[j].val);
                    if (!nv.is_zero()) {
                        merged.push_back({piv_rest[j].col, nv});
                        col_rows[piv_rest[j].col].push_back(r);
                        ++col_weight[piv_rest[j].col];
                    }
                    ++j;
                } else {
                    CycVal nv = rr[i].val - (mult * piv_rest[j].val);
                    if (!nv.is_zero()) {
                        merged.push_back({rr[i].col, nv});
                    } else {
                        if (col_weight[rr[i].col] > 0) --col_weight[rr[i].col];
                    }
                    ++i; ++j;
                }
            }
            while (i < rr.size()) {
                if (rr[i].col != c) merged.push_back(rr[i]);
                ++i;
            }
            while (j < piv_rest.size()) {
                CycVal nv = -(mult * piv_rest[j].val);
                if (!nv.is_zero()) {
                    merged.push_back({piv_rest[j].col, nv});
                    col_rows[piv_rest[j].col].push_back(r);
                    ++col_weight[piv_rest[j].col];
                }
                ++j;
            }

            total_nnz = total_nnz - old_sz + merged.size();
            rows[r] = merged;
            if (rows[r].empty()) {
                row_alive[r] = 0;
                --alive_r;
            }
        }
        col_rows[c].clear();
        col_weight[c] = 0;
        rows[rp].clear();
        return true;
    };

    // Pass schedule: w = 2 .. 12 (flushing w = 1 singletons first in each pass!)
    for (u32 pass_w = 2; pass_w <= 12; ++pass_w) {
        if (alive_r == 0 || alive_c == 0) break;
        if (static_cast<double>(total_nnz) / static_cast<double>(alive_r) >= w_target) break;

        for (int sub = 0; sub < 4; ++sub) {
            u64 elim_in_sub = 0;
            // First sweep any weight-1 columns
            for (u32 c = 0; c < n_cols; ++c) {
                if (col_alive[c] && col_weight[c] == 1) {
                    if (try_eliminate_col(c, 1)) ++elim_in_sub;
                }
            }
            // Sweep columns up to pass_w
            for (u32 c = 0; c < n_cols; ++c) {
                if (alive_r == 0 || static_cast<double>(total_nnz) / static_cast<double>(alive_r) >= w_target) break;
                if (col_alive[c] && col_weight[c] <= pass_w) {
                    if (try_eliminate_col(c, pass_w)) ++elim_in_sub;
                }
            }
            if (elim_in_sub == 0) break;
            if (alive_r == 0 || static_cast<double>(total_nnz) / static_cast<double>(alive_r) >= w_target) break;
        }
    }

    // Compact surviving columns & rows
    res.in_col_to_core.assign(n_cols, -1);
    for (u32 c = 0; c < n_cols; ++c) {
        if (col_alive[c] && col_weight[c] > 0) {
            res.in_col_to_core[c] = static_cast<i32>(res.core_col_to_in.size());
            res.core_col_to_in.push_back(c);
        }
    }

    u64 nnz_post = 0;
    u64 l1_post = 0;
    for (u32 r = 0; r < n_rows; ++r) {
        if (!row_alive[r] || rows[r].empty()) continue;
        CycRow cr;
        cr.rel_id = in_rows[r].rel_id;
        cr.entries.reserve(rows[r].size());
        for (const auto& e : rows[r]) {
            i32 nc = res.in_col_to_core[e.col];
            assert(nc >= 0);
            cr.entries.push_back({static_cast<u32>(nc), e.val});
            ++nnz_post;
            l1_post += static_cast<u64>(e.val.l1_norm());
        }
        res.post_rows.push_back(std::move(cr));
        res.post_row_orig_id.push_back(r);
    }

    // Verify Planted-Kernel SGE Invariance AND Back-Substitution Recovery!
    if (do_planted_check) {
        bool ok = true;
        // 1. Check A_post * x_planted == rhs_post (mod r)
        for (size_t idx = 0; idx < res.post_rows.size(); ++idx) {
            u32 orig_r = res.post_row_orig_id[idx];
            u128 acc = 0;
            for (const auto& e : res.post_rows[idx].entries) {
                u32 orig_c = res.core_col_to_in[e.col];
                u128 ev = e.val.eval_mod_r(bp.omega12, mr);
                acc = mr.add_raw(acc, mr.mul_std(ev, x_planted[orig_c]));
            }
            if (acc != rhs_planted[orig_r]) { ok = false; break; }
        }
        // 2. Check back-substitution recovers x_planted[piv_col] for every eliminated column
        if (ok) {
            std::vector<u128> x_rec(n_cols, 0);
            for (u32 core_c = 0; core_c < res.core_col_to_in.size(); ++core_c) {
                u32 orig_c = res.core_col_to_in[core_c];
                x_rec[orig_c] = x_planted[orig_c];
            }
            for (int si = static_cast<int>(res.history.size()) - 1; si >= 0; --si) {
                const auto& st = res.history[static_cast<size_t>(si)];
                u32 piv_r = res.history_piv_row[static_cast<size_t>(si)];
                u128 sum = 0;
                for (const auto& e : st.entries) {
                    u128 ev = e.val.eval_mod_r(bp.omega12, mr);
                    sum = mr.add_raw(sum, mr.mul_std(ev, x_rec[e.col]));
                }
                u128 diff = mr.sub_raw(rhs_planted[piv_r], sum);
                u128 inv_v = st.inv_piv.eval_mod_r(bp.omega12, mr);
                x_rec[st.piv_col] = mr.mul_std(diff, inv_v);
                if (x_rec[st.piv_col] != x_planted[st.piv_col]) { ok = false; break; }
            }
        }
        res.planted_pass = ok;
    }

    auto t1 = std::chrono::steady_clock::now();
    res.metrics.post_rows = res.post_rows.size();
    res.metrics.post_cols = res.core_col_to_in.size();
    res.metrics.col_ratio = (res.metrics.post_cols > 0)
        ? (static_cast<double>(full_2core_cols) / static_cast<double>(res.metrics.post_cols))
        : 0.0;
    res.metrics.total_nnz = nnz_post;
    res.metrics.total_l1_slots = l1_post;
    res.metrics.avg_l0 = (res.metrics.post_rows > 0)
        ? (static_cast<double>(nnz_post) / static_cast<double>(res.metrics.post_rows))
        : 0.0;
    res.metrics.l1_over_l0 = (nnz_post > 0)
        ? (static_cast<double>(l1_post) / static_cast<double>(nnz_post))
        : 1.0;
    res.metrics.non_cyc_pct = 0.0;
    res.metrics.elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
    return res;
}

// ============================================================================
// Unrestricted F_r SGE Ablation Engine (Identical Schedule & Caps as UP-SGE!)
// ============================================================================
struct FrEntry {
    u32 col = 0;
    u128 val_r = 0;  // exact mod r
    bool is_cyc = true;
    CycVal cyc;
};

static SgeRegimeMetrics run_sge_unrestricted_fr(
    const std::vector<CycRow>& in_rows,
    u32 n_cols,
    u64 full_2core_cols,
    double w_target,
    const BNParams& bp
) {
    auto t0 = std::chrono::steady_clock::now();
    SgeRegimeMetrics met;
    met.label = "Unrestricted F_r SGE (Ablation)";
    const Mont128& mr = bp.mont_r;
    const u32 n_rows = static_cast<u32>(in_rows.size());

    std::vector<std::vector<FrEntry>> rows(n_rows);
    for (u32 r = 0; r < n_rows; ++r) {
        rows[r].reserve(in_rows[r].entries.size());
        for (const auto& e : in_rows[r].entries) {
            u128 vr = e.val.eval_mod_r(bp.omega12, mr);
            if (vr != 0) rows[r].push_back({e.col, vr, true, e.val});
        }
        std::sort(rows[r].begin(), rows[r].end(),
                  [](const FrEntry& a, const FrEntry& b) { return a.col < b.col; });
    }

    std::vector<uint8_t> row_alive(n_rows, 1);
    std::vector<uint8_t> col_alive(n_cols, 1);
    std::vector<u32> col_weight(n_cols, 0);
    std::vector<std::vector<u32>> col_rows(n_cols);

    u64 total_nnz = 0, alive_r = 0, alive_c = 0;
    for (u32 r = 0; r < n_rows; ++r) {
        if (rows[r].empty()) { row_alive[r] = 0; continue; }
        ++alive_r;
        total_nnz += rows[r].size();
        for (const auto& e : rows[r]) {
            col_rows[e.col].push_back(r);
            ++col_weight[e.col];
        }
    }
    for (u32 c = 0; c < n_cols; ++c) {
        if (col_weight[c] > 0) ++alive_c;
        else col_alive[c] = 0;
    }

    const u64 fill_cap = 400;
    std::vector<FrEntry> merged;
    merged.reserve(512);

    auto try_elim = [&](u32 c, u32 max_w) -> bool {
        if (!col_alive[c]) return false;
        if (col_weight[c] == 0) { col_alive[c] = 0; --alive_c; return false; }
        if (col_weight[c] > max_w) return false;

        std::vector<u32> live_inc;
        live_inc.reserve(col_weight[c]);
        int best_rp = -1;
        size_t best_len = SIZE_MAX;
        int best_uidx = -1;
        u128 best_val_r = 0;

        for (u32 r : col_rows[c]) {
            if (!row_alive[r]) continue;
            auto it = std::lower_bound(rows[r].begin(), rows[r].end(), c,
                [](const FrEntry& e, u32 col) { return e.col < col; });
            if (it == rows[r].end() || it->col != c) continue;
            live_inc.push_back(r);
            // Unrestricted: ANY non-zero entry is a valid pivot! Prefer shortest row (tie-break: unit)
            int uidx = it->is_cyc ? cyc_units().find_unit12(it->cyc) : -1;
            if (rows[r].size() < best_len || (rows[r].size() == best_len && uidx >= 0 && best_uidx < 0)) {
                best_len = rows[r].size();
                best_rp = static_cast<int>(r);
                best_uidx = uidx;
                best_val_r = it->val_r;
            }
        }
        col_rows[c].swap(live_inc);
        col_weight[c] = static_cast<u32>(col_rows[c].size());
        if (col_weight[c] == 0) { col_alive[c] = 0; --alive_c; return false; }
        if (col_weight[c] > max_w || best_rp < 0) return false;

        const u32 rp = static_cast<u32>(best_rp);
        const u64 cw = col_weight[c];
        const u64 score = (best_len > 0) ? (best_len - 1) : 0;
        if (cw >= 2 && score * (cw - 1) > fill_cap) return false;

        const bool piv_is_unit = (best_uidx >= 0);
        const CycVal inv_piv_cyc = piv_is_unit ? cyc_units().inv_units[static_cast<size_t>(best_uidx)] : CycVal();
        const u128 inv_piv_r = piv_is_unit
            ? inv_piv_cyc.eval_mod_r(bp.omega12, mr)
            : mr.inv_prime_std(best_val_r);

        std::vector<FrEntry> piv_rest;
        piv_rest.reserve(rows[rp].size() - 1);
        for (const auto& e : rows[rp]) {
            if (e.col != c) piv_rest.push_back(e);
        }

        // Identical orphan-column dry-check as run_sge_cyclotomic (apples-to-apples ablation)
        std::vector<u32> cancel_cnt(piv_rest.size(), 0);
        for (u32 r : col_rows[c]) {
            if (r == rp) continue;
            auto it = std::lower_bound(rows[r].begin(), rows[r].end(), c,
                [](const FrEntry& e, u32 col) { return e.col < col; });
            u128 mult_r = mr.mul_std(it->val_r, inv_piv_r);
            const auto& rr = rows[r];
            size_t ri = 0;
            for (size_t pj = 0; pj < piv_rest.size(); ++pj) {
                const auto& pe = piv_rest[pj];
                while (ri < rr.size() && rr[ri].col < pe.col) ++ri;
                if (ri < rr.size() && rr[ri].col == pe.col) {
                    if (mr.sub_raw(rr[ri].val_r, mr.mul_std(mult_r, pe.val_r)) == 0) {
                        ++cancel_cnt[pj];
                    }
                }
            }
        }
        for (size_t pj = 0; pj < piv_rest.size(); ++pj) {
            if (1U + cancel_cnt[pj] >= col_weight[piv_rest[pj].col]) return false;
        }

        row_alive[rp] = 0; --alive_r;
        col_alive[c] = 0; --alive_c;
        total_nnz -= rows[rp].size();
        for (const auto& pe : piv_rest) {
            if (col_weight[pe.col] > 0) --col_weight[pe.col];
        }

        for (u32 r : col_rows[c]) {
            if (r == rp) continue;
            auto it = std::lower_bound(rows[r].begin(), rows[r].end(), c,
                [](const FrEntry& e, u32 col) { return e.col < col; });
            u128 mult_r = mr.mul_std(it->val_r, inv_piv_r);
            bool mult_is_cyc = piv_is_unit && it->is_cyc;
            CycVal mult_cyc = mult_is_cyc ? (it->cyc * inv_piv_cyc) : CycVal();
            if (mult_is_cyc && mult_cyc.overflows_safe(1LL << 22)) mult_is_cyc = false;

            const size_t old_sz = rows[r].size();
            merged.clear();
            size_t i = 0, j = 0;
            const auto& rr = rows[r];
            while (i < rr.size() && j < piv_rest.size()) {
                if (rr[i].col == c) { ++i; continue; }
                if (rr[i].col < piv_rest[j].col) {
                    merged.push_back(rr[i++]);
                } else if (piv_rest[j].col < rr[i].col) {
                    u128 nv_r = mr.neg_raw(mr.mul_std(mult_r, piv_rest[j].val_r));
                    if (nv_r != 0) {
                        bool nc = mult_is_cyc && piv_rest[j].is_cyc;
                        CycVal ncv = nc ? -(mult_cyc * piv_rest[j].cyc) : CycVal();
                        if (nc && ncv.overflows_safe(1LL << 24)) nc = false;
                        merged.push_back({piv_rest[j].col, nv_r, nc, ncv});
                        col_rows[piv_rest[j].col].push_back(r);
                        ++col_weight[piv_rest[j].col];
                    }
                    ++j;
                } else {
                    u128 nv_r = mr.sub_raw(rr[i].val_r, mr.mul_std(mult_r, piv_rest[j].val_r));
                    if (nv_r != 0) {
                        bool nc = rr[i].is_cyc && mult_is_cyc && piv_rest[j].is_cyc;
                        CycVal ncv = nc ? (rr[i].cyc - (mult_cyc * piv_rest[j].cyc)) : CycVal();
                        if (nc && ncv.overflows_safe(1LL << 24)) nc = false;
                        merged.push_back({rr[i].col, nv_r, nc, ncv});
                    } else {
                        if (col_weight[rr[i].col] > 0) --col_weight[rr[i].col];
                    }
                    ++i; ++j;
                }
            }
            while (i < rr.size()) {
                if (rr[i].col != c) merged.push_back(rr[i]);
                ++i;
            }
            while (j < piv_rest.size()) {
                u128 nv_r = mr.neg_raw(mr.mul_std(mult_r, piv_rest[j].val_r));
                if (nv_r != 0) {
                    bool nc = mult_is_cyc && piv_rest[j].is_cyc;
                    CycVal ncv = nc ? -(mult_cyc * piv_rest[j].cyc) : CycVal();
                    if (nc && ncv.overflows_safe(1LL << 24)) nc = false;
                    merged.push_back({piv_rest[j].col, nv_r, nc, ncv});
                    col_rows[piv_rest[j].col].push_back(r);
                    ++col_weight[piv_rest[j].col];
                }
                ++j;
            }

            total_nnz = total_nnz - old_sz + merged.size();
            rows[r] = merged;
            if (rows[r].empty()) { row_alive[r] = 0; --alive_r; }
        }
        col_rows[c].clear();
        col_weight[c] = 0;
        rows[rp].clear();
        return true;
    };

    for (u32 pass_w = 2; pass_w <= 12; ++pass_w) {
        if (alive_r == 0 || alive_c == 0) break;
        if (static_cast<double>(total_nnz) / static_cast<double>(alive_r) >= w_target) break;
        for (int sub = 0; sub < 4; ++sub) {
            u64 elim_in_sub = 0;
            for (u32 c = 0; c < n_cols; ++c) {
                if (col_alive[c] && col_weight[c] == 1) {
                    if (try_elim(c, 1)) ++elim_in_sub;
                }
            }
            for (u32 c = 0; c < n_cols; ++c) {
                if (alive_r == 0 || static_cast<double>(total_nnz) / static_cast<double>(alive_r) >= w_target) break;
                if (col_alive[c] && col_weight[c] <= pass_w) {
                    if (try_elim(c, pass_w)) ++elim_in_sub;
                }
            }
            if (elim_in_sub == 0) break;
            if (alive_r == 0 || static_cast<double>(total_nnz) / static_cast<double>(alive_r) >= w_target) break;
        }
    }

    u64 post_r = 0, post_c = 0, nnz_post = 0, l1_cyc_post = 0, non_cyc_cnt = 0;
    for (u32 c = 0; c < n_cols; ++c) {
        if (col_alive[c] && col_weight[c] > 0) ++post_c;
    }
    for (u32 r = 0; r < n_rows; ++r) {
        if (!row_alive[r] || rows[r].empty()) continue;
        ++post_r;
        for (const auto& e : rows[r]) {
            ++nnz_post;
            if (e.is_cyc) l1_cyc_post += static_cast<u64>(e.cyc.l1_norm());
            else { ++non_cyc_cnt; l1_cyc_post += 1; }
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    met.post_rows = post_r;
    met.post_cols = post_c;
    met.col_ratio = (post_c > 0) ? (static_cast<double>(full_2core_cols) / static_cast<double>(post_c)) : 0.0;
    met.total_nnz = nnz_post;
    met.total_l1_slots = l1_cyc_post;
    met.avg_l0 = (post_r > 0) ? (static_cast<double>(nnz_post) / static_cast<double>(post_r)) : 0.0;
    met.l1_over_l0 = (nnz_post > 0) ? (static_cast<double>(l1_cyc_post) / static_cast<double>(nnz_post)) : 1.0;
    met.non_cyc_pct = (nnz_post > 0) ? (100.0 * static_cast<double>(non_cyc_cnt) / static_cast<double>(nnz_post)) : 0.0;
    met.elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
    return met;
}

// ============================================================================
// Main Stage 2 Driver
// ============================================================================
FilterOutput run_stage2_filter_upsge(
    const BNParams& bp,
    const FactorBase& fb,
    const SchirokauerEngine& sm_eng,
    const std::vector<RawRelation>& raw_rels,
    double w_target,
    int threads,
    bool run_ablation,
    bool quiet,
    const std::string& dump_singletons_path
) {
    auto t_all0 = std::chrono::steady_clock::now();
    FilterOutput fo;
    fo.tel.raw_input_rels = raw_rels.size();

    const int nthreads = (threads > 0)
        ? threads
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));

    // Step 2.1a: Q_HASH Projective Unit + Subfield + C_12 Deduplication
    std::unordered_set<ProjKey, ProjKeyHash> seen_pk;
    seen_pk.reserve(raw_rels.size() + 64);
    std::vector<RawRelation> dedup_rels;
    dedup_rels.reserve(raw_rels.size());
    for (const auto& r : raw_rels) {
        ProjKey pk;
        if (!compute_projective_c12_key(r.a0, r.a1, bp.eta_case_a, bp.s_p1, pk)) {
            ++fo.tel.rejected_subfield;
            continue;
        }
        if (!seen_pk.insert(pk).second) {
            ++fo.tel.rejected_dupes;
            continue;
        }
        dedup_rels.push_back(r);
    }

    // Step 2.1b: Parallel self-verifying factorization & C_12 ideal folding
    std::vector<Stage2FastDiv> g_fast, f_fast;
    g_fast.reserve(fb.g_split_primes.size());
    for (u32 p : fb.g_split_primes) g_fast.push_back(Stage2FastDiv::make(p));
    f_fast.reserve(fb.f_split_primes.size());
    for (u32 p : fb.f_split_primes) f_fast.push_back(Stage2FastDiv::make(p));

    struct ParsedRow {
        bool valid = false;
        std::vector<FoldedTerm> terms;
        int g_lp_cnt = 0;
        int f_lp_cnt = 0;
    };
    std::vector<ParsedRow> parsed(dedup_rels.size());
    std::atomic<size_t> next_idx{0};

    auto parse_worker = [&]() {
        std::vector<std::pair<u64, int>> pp_g, pp_f;
        std::vector<FoldedTerm> raw_terms;
        const std::vector<u64> no_strip;
        while (true) {
            size_t i = next_idx.fetch_add(1);
            if (i >= dedup_rels.size()) break;
            const auto& rel = dedup_rels[i];
            Int320 ng = norm_g_for_bp(rel.a0, rel.a1, bp);
            Int320 nf = norm_f_for_bp(rel.a0, rel.a1, bp);
            if (!factor_norm_full(ng, rel.q_hint, fb.L_g, bp.ramified_g_primes, fb.small_primes_256, g_fast, pp_g)) continue;
            if (!factor_norm_full(nf, rel.q_hint, fb.L_f, no_strip, fb.small_primes_256, f_fast, pp_f)) continue;

            raw_terms.clear();
            bool ok = true;
            for (const auto& [ell, mult] : pp_g) {
                if (!decompose_prime_at_relation(rel.a0, rel.a1, bp, 0, ell, mult, fb.L_g, raw_terms)) {
                    ok = false; break;
                }
            }
            if (!ok) continue;
            for (const auto& [ell, mult] : pp_f) {
                if (!decompose_prime_at_relation(rel.a0, rel.a1, bp, 1, ell, mult, fb.L_f, raw_terms)) {
                    ok = false; break;
                }
            }
            if (!ok) continue;

            // Merge identical canonical ideal representatives within the row
            std::sort(raw_terms.begin(), raw_terms.end(),
                      [](const FoldedTerm& a, const FoldedTerm& b) { return a.rep < b.rep; });
            std::vector<FoldedTerm> merged_t;
            int glp = 0, flp = 0;
            for (const auto& t : raw_terms) {
                if (!merged_t.empty() && merged_t.back().rep == t.rep) {
                    merged_t.back().coeff += t.coeff;
                } else {
                    merged_t.push_back(t);
                }
            }
            // Drop cancelled terms and count active LPs
            std::vector<FoldedTerm> clean_t;
            clean_t.reserve(merged_t.size());
            for (const auto& t : merged_t) {
                if (t.coeff.is_zero()) continue;
                clean_t.push_back(t);
                u64 norm = (t.rep.fk == 1) ? t.rep.ell : (t.rep.ell * t.rep.ell);
                if (t.rep.side == 0 && norm > fb.B_g) ++glp;
                if (t.rep.side == 1 && norm > fb.B_f) ++flp;
            }
            if (clean_t.empty()) continue;

            parsed[i].valid = true;
            parsed[i].terms = std::move(clean_t);
            parsed[i].g_lp_cnt = glp;
            parsed[i].f_lp_cnt = flp;
        }
    };

    {
        std::vector<std::thread> pool;
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(parse_worker);
        for (auto& th : pool) th.join();
    }

    // Build initial global column dictionary & LP telemetry
    std::unordered_map<IdealKey, u32, IdealKeyHash> col_map;
    col_map.reserve(dedup_rels.size() * 2);
    std::vector<IdealKey> all_ideals;
    std::vector<CycRow> init_rows;
    init_rows.reserve(dedup_rels.size());

    u64 g_lp_bins[3] = {0, 0, 0}, f_lp_bins[3] = {0, 0, 0};
    u64 g_lp_sum = 0, f_lp_sum = 0;
    u64 init_nnz = 0;

    for (size_t i = 0; i < dedup_rels.size(); ++i) {
        if (!parsed[i].valid) {
            ++fo.tel.rejected_invalid;
            continue;
        }
        u32 rel_id = static_cast<u32>(fo.unique_rels.size());
        fo.unique_rels.push_back(dedup_rels[i]);

        g_lp_bins[std::min(2, parsed[i].g_lp_cnt)]++;
        f_lp_bins[std::min(2, parsed[i].f_lp_cnt)]++;
        g_lp_sum += static_cast<u64>(parsed[i].g_lp_cnt);
        f_lp_sum += static_cast<u64>(parsed[i].f_lp_cnt);

        CycRow cr;
        cr.rel_id = rel_id;
        cr.entries.reserve(parsed[i].terms.size());
        for (const auto& t : parsed[i].terms) {
            auto [it, ins] = col_map.emplace(t.rep, static_cast<u32>(all_ideals.size()));
            if (ins) all_ideals.push_back(t.rep);
            cr.entries.push_back({it->second, t.coeff});
        }
        init_nnz += cr.entries.size();
        init_rows.push_back(std::move(cr));
    }

    fo.tel.unique_rels = init_rows.size();
    fo.tel.active_cols_init = all_ideals.size();
    fo.tel.init_avg_l0 = init_rows.empty() ? 0.0 : (static_cast<double>(init_nnz) / init_rows.size());

    if (fo.tel.unique_rels > 0) {
        double inv_u = 100.0 / static_cast<double>(fo.tel.unique_rels);
        for (int k = 0; k < 3; ++k) {
            fo.tel.g_lp_pct[k] = g_lp_bins[k] * inv_u;
            fo.tel.f_lp_pct[k] = f_lp_bins[k] * inv_u;
        }
        fo.tel.g_lp_mean = static_cast<double>(g_lp_sum) / fo.tel.unique_rels;
        fo.tel.f_lp_mean = static_cast<double>(f_lp_sum) / fo.tel.unique_rels;
    }

    // Compute initial column weights, LP counts, singleton count, & Zipf-1/(p ln p) fit
    const u32 init_ncols = static_cast<u32>(all_ideals.size());
    std::vector<u32> col_w(init_ncols, 0);
    std::vector<std::vector<u32>> col_inc(init_ncols);
    for (u32 r = 0; r < init_rows.size(); ++r) {
        for (const auto& e : init_rows[r].entries) {
            ++col_w[e.col];
            col_inc[e.col].push_back(r);
        }
    }

    struct LpObs { u64 norm; u32 hits; };
    std::vector<LpObs> lp_obs;
    for (u32 c = 0; c < init_ncols; ++c) {
        if (col_w[c] == 1) ++fo.tel.singleton_cols;
        const auto& id = all_ideals[c];
        u64 norm = (id.fk == 1) ? id.ell : (id.ell * id.ell);
        if (id.side == 0 && norm > fb.B_g) {
            ++fo.tel.lp_g_seen;
            lp_obs.push_back({norm, col_w[c]});
        } else if (id.side == 1 && norm > fb.B_f) {
            ++fo.tel.lp_f_seen;
            lp_obs.push_back({norm, col_w[c]});
        }
    }
    if (lp_obs.size() >= 10) {
        std::sort(lp_obs.begin(), lp_obs.end(), [](const LpObs& a, const LpObs& b) { return a.norm < b.norm; });
        size_t n_lp = lp_obs.size();
        double tot_emp = 0.0, tot_zipf = 0.0;
        std::vector<double> zipf_w(n_lp);
        for (size_t i = 0; i < n_lp; ++i) {
            tot_emp += lp_obs[i].hits;
            double p = static_cast<double>(lp_obs[i].norm);
            zipf_w[i] = 1.0 / (p * std::max(1.0, std::log(p)));
            tot_zipf += zipf_w[i];
        }
        size_t decile = std::max<size_t>(1, n_lp / 10);
        double emp_cdf = 0.0, zipf_cdf = 0.0, max_d = 0.0;
        for (size_t i = 0; i < n_lp; ++i) {
            emp_cdf += lp_obs[i].hits / tot_emp;
            zipf_cdf += zipf_w[i] / tot_zipf;
            max_d = std::max(max_d, std::fabs(emp_cdf - zipf_cdf));
            if (i + 1 == decile) {
                fo.tel.lp_top10_emp = emp_cdf * 100.0;
                fo.tel.lp_top10_zipf = zipf_cdf * 100.0;
            }
        }
        fo.tel.lp_ks_stat = max_d;
    }

    // Count g-side vs f-side columns & singletons before 2-core purge
    u64 g_cols_init = 0, f_cols_init = 0, g_sings_init = 0, f_sings_init = 0;
    std::vector<IdealKey> g_singleton_ideals;
    for (u32 c = 0; c < init_ncols; ++c) {
        const auto& id = all_ideals[c];
        if (id.side == 0) {
            ++g_cols_init;
            if (col_w[c] == 1) {
                ++g_sings_init;
                if (id.fk == 1) g_singleton_ideals.push_back(id);
            }
        } else {
            ++f_cols_init;
            if (col_w[c] == 1) ++f_sings_init;
        }
    }
    if (!dump_singletons_path.empty()) {
        std::sort(g_singleton_ideals.begin(), g_singleton_ideals.end(),
                  [](const IdealKey& a, const IdealKey& b) { return a.ell < b.ell; });
        std::ofstream ofs_sg(dump_singletons_path);
        for (const auto& id : g_singleton_ideals) {
            ofs_sg << id.ell << " " << id.w << " " << id.e << " " << id.r0 << "\n";
        }
        if (!quiet) {
            std::cout << "  [Stage 2] Dumped " << g_singleton_ideals.size()
                      << " g-side singleton ideals to " << dump_singletons_path << "\n";
        }
    }

    // Step 2.2a: Full Iterative 2-Core Purge (Queue-driven singleton removal)
    std::vector<uint8_t> r_alive(init_rows.size(), 1);
    std::queue<u32> sing_q;
    for (u32 c = 0; c < init_ncols; ++c) {
        if (col_w[c] == 1) sing_q.push(c);
    }
    while (!sing_q.empty()) {
        u32 c = sing_q.front();
        sing_q.pop();
        if (col_w[c] != 1) continue;
        for (u32 r : col_inc[c]) {
            if (!r_alive[r]) continue;
            r_alive[r] = 0;
            for (const auto& e : init_rows[r].entries) {
                if (col_w[e.col] > 0) {
                    --col_w[e.col];
                    if (col_w[e.col] == 1) sing_q.push(e.col);
                }
            }
            break;
        }
    }

    // Remap Full 2-Core Columns & Rows
    std::vector<i32> init_to_2c(init_ncols, -1);
    for (u32 c = 0; c < init_ncols; ++c) {
        if (col_w[c] >= 2) {
            init_to_2c[c] = static_cast<i32>(fo.cols_2core_ideals.size());
            fo.cols_2core_ideals.push_back(all_ideals[c]);
            const auto& id = all_ideals[c];
            u64 norm = (id.fk == 1) ? id.ell : (id.ell * id.ell);
            if ((id.side == 0 && norm <= fb.B_g) || (id.side == 1 && norm <= fb.B_f)) {
                ++fo.tel.fb_cols_2core;
            }
        }
    }
    for (u32 r = 0; r < init_rows.size(); ++r) {
        if (!r_alive[r]) continue;
        CycRow cr;
        cr.rel_id = init_rows[r].rel_id;
        cr.entries.reserve(init_rows[r].entries.size());
        for (const auto& e : init_rows[r].entries) {
            i32 nc = init_to_2c[e.col];
            assert(nc >= 0);
            cr.entries.push_back({static_cast<u32>(nc), e.val});
        }
        fo.rows_2core.push_back(std::move(cr));
    }

    fo.tel.rows_2core = fo.rows_2core.size();
    fo.tel.cols_2core = fo.cols_2core_ideals.size();

    if (!quiet) {
        std::cout << "  [Stage 2 Diag] valid=" << fo.tel.unique_rels
                  << " rejected_invalid=" << fo.tel.rejected_invalid
                  << " init_cols=" << fo.tel.active_cols_init
                  << " (g=" << g_cols_init << ", f=" << f_cols_init << ")"
                  << " singletons=" << fo.tel.singleton_cols
                  << " (g=" << g_sings_init << ", f=" << f_sings_init << ")"
                  << " avg_L0=" << fo.tel.init_avg_l0
                  << " -> 2-core=" << fo.tel.rows_2core << "x" << fo.tel.cols_2core << "\n";
    }

    if (fo.tel.rows_2core <= fo.tel.cols_2core + 8) {
        throw std::runtime_error(
            "Insufficient 2-core surplus (" + std::to_string(fo.tel.rows_2core) +
            " rows x " + std::to_string(fo.tel.cols_2core) +
            " cols). Increase --target-rels to collect more smooth relations!"
        );
    }

    // Step 2.2b: Excess Pruning + Hold-Out Selection (100% column-preserving first!)
    const u32 n2c_rows = static_cast<u32>(fo.rows_2core.size());
    const u32 n2c_cols = static_cast<u32>(fo.cols_2core_ideals.size());
    std::vector<u32> w2c(n2c_cols, 0);
    for (const auto& row : fo.rows_2core) {
        for (const auto& e : row.entries) ++w2c[e.col];
    }

    std::vector<u32> order(n2c_rows);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](u32 a, u32 b) {
        return fo.rows_2core[a].entries.size() > fo.rows_2core[b].entries.size();
    });

    std::vector<uint8_t> keep_pruned(n2c_rows, 1);
    u64 cur_r = n2c_rows;
    const u64 target_excess = std::max<u64>(128, static_cast<u64>(std::llround(0.04 * n2c_cols)));

    // First, harvest up to 100 independent hold-out rows from safe excess rows (all cols w >= 3)
    // AND continue dropping heaviest safe excess rows down to target_excess!
    for (u32 r : order) {
        if (cur_r <= n2c_cols + target_excess && fo.holdout_rows_2core.size() >= 100) break;
        if (cur_r <= n2c_cols + 64) break;
        bool safe = true;
        for (const auto& e : fo.rows_2core[r].entries) {
            if (w2c[e.col] < 3) { safe = false; break; }
        }
        if (!safe) continue;
        keep_pruned[r] = 0;
        --cur_r;
        for (const auto& e : fo.rows_2core[r].entries) --w2c[e.col];
        if (fo.holdout_rows_2core.size() < 100) {
            fo.holdout_rel_ids.push_back(fo.rows_2core[r].rel_id);
            fo.holdout_rows_2core.push_back(fo.rows_2core[r]);
        }
    }

    std::vector<CycRow> pruned_rows;
    pruned_rows.reserve(cur_r);
    u64 pruned_nnz = 0;
    for (u32 r = 0; r < n2c_rows; ++r) {
        if (!keep_pruned[r]) continue;
        pruned_rows.push_back(fo.rows_2core[r]);
        pruned_nnz += fo.rows_2core[r].entries.size();
    }
    fo.tel.rows_pruned = pruned_rows.size();
    fo.tel.cols_pruned = n2c_cols; // Safe pruning preserves 100% of 2-core columns!
    fo.tel.pruned_avg_l0 = pruned_rows.empty() ? 0.0 : (static_cast<double>(pruned_nnz) / pruned_rows.size());

    // Step 2.3: Side-by-Side 3-Regime SGE Ablation on IDENTICAL Pruned 2-Core!
    auto res12 = run_sge_cyclotomic(pruned_rows, n2c_cols, n2c_cols, 12, w_target, bp, true);
    fo.tel.sge_12unit = res12.metrics;
    fo.tel.planted_kernel_pass = res12.planted_pass;
    if (!fo.tel.planted_kernel_pass) {
        throw std::runtime_error("Planted-Kernel SGE Invariance Test FAILED!");
    }

    if (run_ablation) {
        auto res36 = run_sge_cyclotomic(pruned_rows, n2c_cols, n2c_cols, 36, w_target, bp, false);
        fo.tel.sge_36unit = res36.metrics;
        fo.tel.sge_fr_unrestricted = run_sge_unrestricted_fr(pruned_rows, n2c_cols, n2c_cols, w_target, bp);
    } else {
        fo.tel.sge_36unit = fo.tel.sge_12unit;
        fo.tel.sge_fr_unrestricted = fo.tel.sge_12unit;
    }

    // Step 2.4: Parallel Mod-r^2 L_f Schirokauer Map on All Surviving 2-Core Rows!
    auto t_sm0 = std::chrono::steady_clock::now();
    const int expected_sm_rank = bp.sm_ambient_dim(); // 4 for Special48, 2 for Conj24
    // Auto-detect SM pivots via RREF on first min(64, n2c_rows) rows
    {
        size_t n_probe = std::min<size_t>(64, n2c_rows);
        std::vector<std::array<u128, 48>> probe_rows(n_probe);
        std::atomic<size_t> pidx{0};
        auto pw = [&]() {
            while (true) {
                size_t k = pidx.fetch_add(1);
                if (k >= n_probe) break;
                const auto& rel = fo.unique_rels[fo.rows_2core[k].rel_id];
                probe_rows[k] = sm_eng.compute_sm_48(rel.a0, rel.a1);
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(pw);
        for (auto& th : pool) th.join();

        auto pivs = sm_eng.detect_pivots(probe_rows);
        fo.tel.sm_rank = static_cast<int>(pivs.size());
        if (static_cast<int>(pivs.size()) != expected_sm_rank) {
            throw std::runtime_error(
                "L_f Schirokauer ambient rank != " + std::to_string(expected_sm_rank) +
                " (got " + std::to_string(pivs.size()) + ")"
            );
        }
        fo.tel.sm_pivots = {0, 0, 0, 0};
        for (int k = 0; k < expected_sm_rank; ++k) fo.tel.sm_pivots[k] = pivs[static_cast<size_t>(k)];
    }

    // Compute the pivot SM coordinates for every row in rows_2core in parallel
    fo.rows_2core_sm.assign(n2c_rows, {0, 0, 0, 0});
    {
        std::atomic<size_t> ridx{0};
        auto sm_worker = [&]() {
            while (true) {
                size_t r = ridx.fetch_add(1);
                if (r >= n2c_rows) break;
                const auto& rel = fo.unique_rels[fo.rows_2core[r].rel_id];
                auto full48 = sm_eng.compute_sm_48(rel.a0, rel.a1);
                for (int k = 0; k < expected_sm_rank; ++k) {
                    fo.rows_2core_sm[r][k] = full48[static_cast<size_t>(fo.tel.sm_pivots[k])];
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(sm_worker);
        for (auto& th : pool) th.join();
    }

    // Extract SM rows for pruned_rows and replay the exact UP-SGE row_ops!
    std::vector<std::array<u128, 4>> pruned_sm;
    pruned_sm.reserve(pruned_rows.size());
    for (u32 r = 0; r < n2c_rows; ++r) {
        if (keep_pruned[r]) pruned_sm.push_back(fo.rows_2core_sm[r]);
    }
    const Mont128& mr = bp.mont_r;
    for (const auto& op : res12.row_ops) {
        u128 mult_r = op.mult.eval_mod_r(bp.omega12, mr);
        for (int k = 0; k < 4; ++k) {
            u128 sub = mr.mul_std(mult_r, pruned_sm[op.piv_row][k]);
            pruned_sm[op.dst_row][k] = mr.sub_raw(pruned_sm[op.dst_row][k], sub);
        }
    }

    // Attach transformed SM values to SGE back-substitution history & TG-CSR output
    fo.sge_history = std::move(res12.history);
    for (size_t i = 0; i < fo.sge_history.size(); ++i) {
        fo.sge_history[i].sm_vals = pruned_sm[res12.history_piv_row[i]];
    }
    fo.core_col_to_2core = std::move(res12.core_col_to_in);
    fo.col2core_to_core = std::move(res12.in_col_to_core);

    // Build 12-Bucket Dual-Eisenstein Addition-Only TG-CSR Matrix!
    fo.tgcsr.nrows = static_cast<u32>(res12.post_rows.size());
    fo.tgcsr.ncols = static_cast<u32>(fo.core_col_to_2core.size());
    fo.tgcsr.row_ptr.resize(static_cast<size_t>(fo.tgcsr.nrows) * 12 + 1, 0);
    fo.tgcsr.col_idx.reserve(fo.tel.sge_12unit.total_l1_slots);
    fo.tgcsr.sm_cols.resize(fo.tgcsr.nrows);

    for (u32 r = 0; r < fo.tgcsr.nrows; ++r) {
        fo.tgcsr.sm_cols[r] = pruned_sm[res12.post_row_orig_id[r]];
        std::vector<u32> bkts[12];
        for (const auto& e : res12.post_rows[r].entries) {
            auto mults = e.val.to_tgcsr_buckets();
            for (int b = 0; b < 12; ++b) {
                for (i64 m = 0; m < mults[b]; ++m) bkts[b].push_back(e.col);
            }
        }
        for (int b = 0; b < 12; ++b) {
            fo.tgcsr.row_ptr[static_cast<size_t>(r) * 12 + b] = static_cast<u32>(fo.tgcsr.col_idx.size());
            for (u32 col : bkts[b]) fo.tgcsr.col_idx.push_back(col);
        }
    }
    fo.tgcsr.row_ptr[static_cast<size_t>(fo.tgcsr.nrows) * 12] = static_cast<u32>(fo.tgcsr.col_idx.size());

    auto t_all1 = std::chrono::steady_clock::now();
    fo.tel.sm_elapsed_sec = std::chrono::duration<double>(t_all1 - t_sm0).count();
    fo.tel.total_elapsed_sec = std::chrono::duration<double>(t_all1 - t_all0).count();
    (void)quiet;
    return fo;
}

// ============================================================================
// Exact SGE Back-Substitution: Post-SGE Core + 4 SM Weights -> Full 2-Core Vlogs
// ============================================================================
std::vector<u128> back_substitute_sge(
    const FilterOutput& fo,
    const BNParams& bp,
    const std::vector<u128>& x_core,
    const std::array<u128, 4>& x_sm
) {
    const Mont128& mr = bp.mont_r;
    const size_t n2c = fo.cols_2core_ideals.size();
    std::vector<u128> x_full(n2c, 0);
    for (size_t c = 0; c < fo.core_col_to_2core.size(); ++c) {
        x_full[fo.core_col_to_2core[c]] = x_core[c] % bp.r;
    }
    for (int si = static_cast<int>(fo.sge_history.size()) - 1; si >= 0; --si) {
        const auto& st = fo.sge_history[static_cast<size_t>(si)];
        u128 sum = 0;
        for (const auto& e : st.entries) {
            u128 ev = e.val.eval_mod_r(bp.omega12, mr);
            sum = mr.add_raw(sum, mr.mul_std(ev, x_full[e.col]));
        }
        for (int k = 0; k < 4; ++k) {
            if (x_sm[k] != 0 && st.sm_vals[k] != 0) {
                sum = mr.add_raw(sum, mr.mul_std(st.sm_vals[k], x_sm[k]));
            }
        }
        u128 inv_v = st.inv_piv.eval_mod_r(bp.omega12, mr);
        x_full[st.piv_col] = mr.mul_std(mr.neg_raw(sum), inv_v);
    }
    return x_full;
}

// ============================================================================
// Standalone Stage 2 Filtering on Pre-Built Z[zeta_12] Matrix + 4-SM Columns
// ============================================================================
FilterOutput run_stage2_sge_on_matrix(
    const BNParams& bp,
    const std::vector<IdealKey>& all_ideals,
    const std::vector<CycRow>& init_rows,
    const std::vector<std::array<u128, 4>>& init_sm,
    u64 B_g,
    u64 B_f,
    double w_target,
    bool run_ablation
) {
    auto t_all0 = std::chrono::steady_clock::now();
    FilterOutput fo;
    fo.tel.raw_input_rels = init_rows.size();
    fo.tel.unique_rels = init_rows.size();
    fo.tel.active_cols_init = all_ideals.size();
    fo.tel.sm_rank = 4;
    fo.tel.sm_pivots = {6, 18, 30, 42};

    const u32 init_ncols = static_cast<u32>(all_ideals.size());
    std::vector<u32> col_w(init_ncols, 0);
    std::vector<std::vector<u32>> col_inc(init_ncols);
    u64 init_nnz = 0;
    u64 g_lp_bins[3] = {0, 0, 0}, f_lp_bins[3] = {0, 0, 0};
    u64 g_lp_sum = 0, f_lp_sum = 0;

    for (u32 r = 0; r < init_rows.size(); ++r) {
        int glp = 0, flp = 0;
        for (const auto& e : init_rows[r].entries) {
            ++col_w[e.col];
            col_inc[e.col].push_back(r);
            const auto& id = all_ideals[e.col];
            u64 norm = (id.fk == 1) ? id.ell : (id.ell * id.ell);
            if (id.side == 0 && norm > B_g) ++glp;
            if (id.side == 1 && norm > B_f) ++flp;
        }
        g_lp_bins[std::min(2, glp)]++;
        f_lp_bins[std::min(2, flp)]++;
        g_lp_sum += static_cast<u64>(glp);
        f_lp_sum += static_cast<u64>(flp);
        init_nnz += init_rows[r].entries.size();
    }
    fo.tel.init_avg_l0 = init_rows.empty() ? 0.0 : (static_cast<double>(init_nnz) / init_rows.size());
    if (!init_rows.empty()) {
        double inv_u = 100.0 / static_cast<double>(init_rows.size());
        for (int k = 0; k < 3; ++k) {
            fo.tel.g_lp_pct[k] = g_lp_bins[k] * inv_u;
            fo.tel.f_lp_pct[k] = f_lp_bins[k] * inv_u;
        }
        fo.tel.g_lp_mean = static_cast<double>(g_lp_sum) / init_rows.size();
        fo.tel.f_lp_mean = static_cast<double>(f_lp_sum) / init_rows.size();
    }

    struct LpObs { u64 norm; u32 hits; };
    std::vector<LpObs> lp_obs;
    for (u32 c = 0; c < init_ncols; ++c) {
        if (col_w[c] == 1) ++fo.tel.singleton_cols;
        const auto& id = all_ideals[c];
        u64 norm = (id.fk == 1) ? id.ell : (id.ell * id.ell);
        if (id.side == 0 && norm > B_g && col_w[c] > 0) {
            ++fo.tel.lp_g_seen;
            lp_obs.push_back({norm, col_w[c]});
        } else if (id.side == 1 && norm > B_f && col_w[c] > 0) {
            ++fo.tel.lp_f_seen;
            lp_obs.push_back({norm, col_w[c]});
        }
    }
    if (lp_obs.size() >= 10) {
        std::sort(lp_obs.begin(), lp_obs.end(), [](const LpObs& a, const LpObs& b) { return a.norm < b.norm; });
        size_t n_lp = lp_obs.size();
        double tot_emp = 0.0, tot_zipf = 0.0;
        std::vector<double> zipf_w(n_lp);
        for (size_t i = 0; i < n_lp; ++i) {
            tot_emp += lp_obs[i].hits;
            double p = static_cast<double>(lp_obs[i].norm);
            zipf_w[i] = 1.0 / (p * std::max(1.0, std::log(p)));
            tot_zipf += zipf_w[i];
        }
        size_t decile = std::max<size_t>(1, n_lp / 10);
        double emp_cdf = 0.0, zipf_cdf = 0.0, max_d = 0.0;
        for (size_t i = 0; i < n_lp; ++i) {
            emp_cdf += lp_obs[i].hits / tot_emp;
            zipf_cdf += zipf_w[i] / tot_zipf;
            max_d = std::max(max_d, std::fabs(emp_cdf - zipf_cdf));
            if (i + 1 == decile) {
                fo.tel.lp_top10_emp = emp_cdf * 100.0;
                fo.tel.lp_top10_zipf = zipf_cdf * 100.0;
            }
        }
        fo.tel.lp_ks_stat = max_d;
    }

    // Iterative 2-Core Purge
    std::vector<uint8_t> r_alive(init_rows.size(), 1);
    std::queue<u32> sing_q;
    for (u32 c = 0; c < init_ncols; ++c) {
        if (col_w[c] == 1) sing_q.push(c);
    }
    while (!sing_q.empty()) {
        u32 c = sing_q.front();
        sing_q.pop();
        if (col_w[c] != 1) continue;
        for (u32 r : col_inc[c]) {
            if (!r_alive[r]) continue;
            r_alive[r] = 0;
            for (const auto& e : init_rows[r].entries) {
                if (col_w[e.col] > 0) {
                    --col_w[e.col];
                    if (col_w[e.col] == 1) sing_q.push(e.col);
                }
            }
            break;
        }
    }

    std::vector<i32> init_to_2c(init_ncols, -1);
    for (u32 c = 0; c < init_ncols; ++c) {
        if (col_w[c] >= 2) {
            init_to_2c[c] = static_cast<i32>(fo.cols_2core_ideals.size());
            fo.cols_2core_ideals.push_back(all_ideals[c]);
            const auto& id = all_ideals[c];
            u64 norm = (id.fk == 1) ? id.ell : (id.ell * id.ell);
            if ((id.side == 0 && norm <= B_g) || (id.side == 1 && norm <= B_f)) {
                ++fo.tel.fb_cols_2core;
            }
        }
    }
    for (u32 r = 0; r < init_rows.size(); ++r) {
        if (!r_alive[r]) continue;
        CycRow cr;
        cr.rel_id = init_rows[r].rel_id;
        cr.entries.reserve(init_rows[r].entries.size());
        for (const auto& e : init_rows[r].entries) {
            i32 nc = init_to_2c[e.col];
            assert(nc >= 0);
            cr.entries.push_back({static_cast<u32>(nc), e.val});
        }
        fo.rows_2core.push_back(std::move(cr));
        if (r < init_sm.size()) fo.rows_2core_sm.push_back(init_sm[r]);
        else fo.rows_2core_sm.push_back({0, 0, 0, 0});
    }

    fo.tel.rows_2core = fo.rows_2core.size();
    fo.tel.cols_2core = fo.cols_2core_ideals.size();
    if (fo.tel.rows_2core <= fo.tel.cols_2core + 8) {
        throw std::runtime_error("Insufficient 2-core surplus in run_stage2_sge_on_matrix");
    }

    // Safe Excess Pruning (preserving 100% of 2-core columns)
    const u32 n2c_rows = static_cast<u32>(fo.rows_2core.size());
    const u32 n2c_cols = static_cast<u32>(fo.cols_2core_ideals.size());
    std::vector<u32> w2c(n2c_cols, 0);
    for (const auto& row : fo.rows_2core) {
        for (const auto& e : row.entries) ++w2c[e.col];
    }
    std::vector<u32> order(n2c_rows);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](u32 a, u32 b) {
        return fo.rows_2core[a].entries.size() > fo.rows_2core[b].entries.size();
    });
    std::vector<uint8_t> keep_pruned(n2c_rows, 1);
    u64 cur_r = n2c_rows;
    const u64 target_excess = std::max<u64>(64, static_cast<u64>(std::llround(0.04 * n2c_cols)));
    for (u32 r : order) {
        if (cur_r <= n2c_cols + target_excess) break;
        if (cur_r <= n2c_cols + 32) break;
        bool safe = true;
        for (const auto& e : fo.rows_2core[r].entries) {
            if (w2c[e.col] < 3) { safe = false; break; }
        }
        if (!safe) continue;
        keep_pruned[r] = 0;
        --cur_r;
        for (const auto& e : fo.rows_2core[r].entries) --w2c[e.col];
    }

    std::vector<CycRow> pruned_rows;
    std::vector<std::array<u128, 4>> pruned_sm;
    pruned_rows.reserve(cur_r);
    pruned_sm.reserve(cur_r);
    u64 pruned_nnz = 0;
    for (u32 r = 0; r < n2c_rows; ++r) {
        if (!keep_pruned[r]) continue;
        pruned_rows.push_back(fo.rows_2core[r]);
        pruned_sm.push_back(fo.rows_2core_sm[r]);
        pruned_nnz += fo.rows_2core[r].entries.size();
    }
    fo.tel.rows_pruned = pruned_rows.size();
    fo.tel.cols_pruned = n2c_cols;
    fo.tel.pruned_avg_l0 = pruned_rows.empty() ? 0.0 : (static_cast<double>(pruned_nnz) / pruned_rows.size());

    // 3-Regime SGE Ablation on identical pruned 2-core
    auto res12 = run_sge_cyclotomic(pruned_rows, n2c_cols, n2c_cols, 12, w_target, bp, true);
    fo.tel.sge_12unit = res12.metrics;
    fo.tel.planted_kernel_pass = res12.planted_pass;
    if (!fo.tel.planted_kernel_pass) {
        throw std::runtime_error("Planted-Kernel SGE Invariance Test FAILED!");
    }
    if (run_ablation) {
        auto res36 = run_sge_cyclotomic(pruned_rows, n2c_cols, n2c_cols, 36, w_target, bp, false);
        fo.tel.sge_36unit = res36.metrics;
        fo.tel.sge_fr_unrestricted = run_sge_unrestricted_fr(pruned_rows, n2c_cols, n2c_cols, w_target, bp);
    } else {
        fo.tel.sge_36unit = fo.tel.sge_12unit;
        fo.tel.sge_fr_unrestricted = fo.tel.sge_12unit;
    }

    // Replay UP-SGE row_ops onto SM columns
    const Mont128& mr = bp.mont_r;
    for (const auto& op : res12.row_ops) {
        u128 mult_r = op.mult.eval_mod_r(bp.omega12, mr);
        for (int k = 0; k < 4; ++k) {
            u128 sub = mr.mul_std(mult_r, pruned_sm[op.piv_row][k]);
            pruned_sm[op.dst_row][k] = mr.sub_raw(pruned_sm[op.dst_row][k], sub);
        }
    }
    fo.sge_history = std::move(res12.history);
    for (size_t i = 0; i < fo.sge_history.size(); ++i) {
        fo.sge_history[i].sm_vals = pruned_sm[res12.history_piv_row[i]];
    }
    fo.core_col_to_2core = std::move(res12.core_col_to_in);
    fo.col2core_to_core = std::move(res12.in_col_to_core);

    // Export 12-Bucket Dual-Eisenstein TG-CSR
    fo.tgcsr.nrows = static_cast<u32>(res12.post_rows.size());
    fo.tgcsr.ncols = static_cast<u32>(fo.core_col_to_2core.size());
    fo.tgcsr.row_ptr.resize(static_cast<size_t>(fo.tgcsr.nrows) * 12 + 1, 0);
    fo.tgcsr.col_idx.reserve(fo.tel.sge_12unit.total_l1_slots);
    fo.tgcsr.sm_cols.resize(fo.tgcsr.nrows);
    for (u32 r = 0; r < fo.tgcsr.nrows; ++r) {
        fo.tgcsr.sm_cols[r] = pruned_sm[res12.post_row_orig_id[r]];
        std::vector<u32> bkts[12];
        for (const auto& e : res12.post_rows[r].entries) {
            auto mults = e.val.to_tgcsr_buckets();
            for (int b = 0; b < 12; ++b) {
                for (i64 m = 0; m < mults[b]; ++m) bkts[b].push_back(e.col);
            }
        }
        for (int b = 0; b < 12; ++b) {
            fo.tgcsr.row_ptr[static_cast<size_t>(r) * 12 + b] = static_cast<u32>(fo.tgcsr.col_idx.size());
            for (u32 col : bkts[b]) fo.tgcsr.col_idx.push_back(col);
        }
    }
    fo.tgcsr.row_ptr[static_cast<size_t>(fo.tgcsr.nrows) * 12] = static_cast<u32>(fo.tgcsr.col_idx.size());
    fo.tel.total_elapsed_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
    return fo;
}

// ============================================================================
// Synthetic Zipf-1/(p ln p) C_12-Folded STNFS Matrix Generator (Benchmark Only)
// ============================================================================
SyntheticBenchmarkInput generate_zipf_c12_benchmark_matrix(
    const BNParams& bp,
    u64 n_rows,
    u64 n_fb_g,
    u64 n_fb_f,
    u64 n_lp_g,
    u64 n_lp_f,
    u64 seed,
    u64 B_g_actual,
    u64 L_g_actual,
    u64 B_f_actual,
    u64 L_f_actual
) {
    SyntheticBenchmarkInput out;
    std::mt19937_64 rng(seed);
    const Mont128& mr = bp.mont_r;

    const u64 n_cols = n_fb_g + n_lp_g + n_fb_f + n_lp_f;
    out.B_g = (B_g_actual > 0) ? B_g_actual : std::max<u64>(64, n_fb_g * 20);
    out.B_f = (B_f_actual > 0) ? B_f_actual : std::max<u64>(64, n_fb_f * 20);
    const double lg_hi = (L_g_actual > out.B_g) ? static_cast<double>(L_g_actual) : static_cast<double>(out.B_g) * 16.0;
    const double lf_hi = (L_f_actual > out.B_f) ? static_cast<double>(L_f_actual) : static_cast<double>(out.B_f) * 16.0;
    out.ideals.reserve(n_cols);

    // Build Zipf-1/(p ln p) sampling tables for FB_g, LP_g, FB_f, LP_f
    auto make_cdf = [](u64 count, double p_lo, double p_hi) -> std::pair<std::vector<double>, std::vector<u64>> {
        std::vector<double> cdf(count, 0.0);
        std::vector<u64> norms(count, 0);
        double acc = 0.0;
        for (u64 i = 0; i < count; ++i) {
            double frac = (count > 1) ? (static_cast<double>(i) / static_cast<double>(count - 1)) : 0.0;
            double p = p_lo + frac * (p_hi - p_lo);
            norms[i] = std::max<u64>(11, static_cast<u64>(std::llround(p)));
            double w = 1.0 / (p * std::max(1.5, std::log(p)));
            acc += w;
            cdf[i] = acc;
        }
        for (double& v : cdf) v /= acc;
        return {cdf, norms};
    };

    auto [cdf_fbg, norm_fbg] = make_cdf(n_fb_g, 13.0, static_cast<double>(out.B_g));
    auto [cdf_lpg, norm_lpg] = make_cdf(n_lp_g, static_cast<double>(out.B_g + 1), lg_hi);
    auto [cdf_fbf, norm_fbf] = make_cdf(n_fb_f, 13.0, static_cast<double>(out.B_f));
    auto [cdf_lpf, norm_lpf] = make_cdf(n_lp_f, static_cast<double>(out.B_f + 1), lf_hi);

    for (u64 i = 0; i < n_fb_g; ++i) out.ideals.push_back(IdealKey{norm_fbg[i], i, 0, 0, 0, 0, 1});
    for (u64 i = 0; i < n_lp_g; ++i) out.ideals.push_back(IdealKey{norm_lpg[i], i, 1, 0, 0, 0, 1});
    for (u64 i = 0; i < n_fb_f; ++i) out.ideals.push_back(IdealKey{norm_fbf[i], i, 0, 0, 0, 1, 1});
    for (u64 i = 0; i < n_lp_f; ++i) out.ideals.push_back(IdealKey{norm_lpf[i], i, 1, 0, 0, 1, 1});

    const u32 off_fbg = 0;
    const u32 off_lpg = static_cast<u32>(n_fb_g);
    const u32 off_fbf = static_cast<u32>(n_fb_g + n_lp_g);
    const u32 off_lpf = static_cast<u32>(n_fb_g + n_lp_g + n_fb_f);

    // Plant exact right kernel matching bp.sm_ambient_dim():
    //   - Special48 (4 SM cols): dim=3 (1 DLP + 2 pure-f gauge)
    //   - Conj24    (2 SM cols): dim=2 (1 DLP + 1 pure-f gauge)
    const int sm_dim = bp.sm_ambient_dim();
    auto rand_nz = [&]() -> u128 {
        u128 v = ((static_cast<u128>(rng()) << 64) | rng()) % bp.r;
        return (v == 0) ? 1 : v;
    };
    out.planted_dlp_vlogs.resize(n_cols);
    std::vector<u128> v_g1(n_cols, 0), v_g2(n_cols, 0);
    for (u64 c = 0; c < n_cols; ++c) {
        out.planted_dlp_vlogs[c] = rand_nz();
        if (out.ideals[c].side == 1) {
            v_g1[c] = rand_nz();
            if (sm_dim >= 4) v_g2[c] = rand_nz();
        }
    }
    const u128 s0 = rand_nz(), s1 = rand_nz();
    const u128 inv_s0 = mr.inv_prime_std(s0);
    const u128 inv_s1 = mr.inv_prime_std(s1);
    const u128 a10 = rand_nz(), a11 = rand_nz();
    const u128 a20 = rand_nz(), a21 = rand_nz();
    if (sm_dim >= 4) {
        out.planted_dlp_sm = {s0, s1, 0, 0};
    } else {
        out.planted_dlp_sm = {s0, 0, 0, 0};
    }

    auto sample_idx = [&](const std::vector<double>& cdf) -> u32 {
        double u = static_cast<double>(rng() >> 11) * (1.0 / 9007199254740992.0);
        auto it = std::lower_bound(cdf.begin(), cdf.end(), u);
        size_t idx = static_cast<size_t>(it - cdf.begin());
        if (idx >= cdf.size()) idx = cdf.size() - 1;
        return static_cast<u32>(idx);
    };

    const auto& ut = cyc_units();
    out.rows.reserve(n_rows);
    out.sm_cols.reserve(n_rows);

    for (u64 r = 0; r < n_rows; ++r) {
        std::vector<std::pair<u32, CycVal>> raw;
        raw.reserve(24);
        // Synthetic STNFS row composition (~5-7 FB_g, ~6-9 FB_f, ~0-2 LP_g, ~0-2 LP_f)
        int k_fbg = 5 + static_cast<int>(rng() % 3);
        int k_fbf = 6 + static_cast<int>(rng() % 4);
        // When the LP pool is wide (>5x FB, as in real 2LP sieving), bias toward 1-2 LPs/side
        int k_lpg = 0;
        if (n_lp_g > 0) {
            u64 u = rng() % 100;
            if (n_lp_g > n_fb_g * 5) k_lpg = (u < 5) ? 0 : ((u < 35) ? 1 : 2);
            else                     k_lpg = (u < 30) ? 0 : ((u < 70) ? 1 : 2);
        }
        int k_lpf = 0;
        if (n_lp_f > 0) {
            u64 u = rng() % 100;
            if (n_lp_f > n_fb_f * 5) k_lpf = (u < 5) ? 0 : ((u < 35) ? 1 : 2);
            else                     k_lpf = (u < 20) ? 0 : ((u < 70) ? 1 : 2);
        }

        auto push_term = [&](u32 col) {
            CycVal u12 = ut.units[rng() % 12];
            raw.push_back({col, u12});
        };
        for (int i = 0; i < k_fbg; ++i) push_term(off_fbg + sample_idx(cdf_fbg));
        for (int i = 0; i < k_lpg; ++i) push_term(off_lpg + sample_idx(cdf_lpg));
        for (int i = 0; i < k_fbf; ++i) push_term(off_fbf + sample_idx(cdf_fbf));
        for (int i = 0; i < k_lpf; ++i) push_term(off_lpf + sample_idx(cdf_lpf));

        std::sort(raw.begin(), raw.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        CycRow cr;
        cr.rel_id = static_cast<u32>(r);
        for (const auto& kv : raw) {
            if (!cr.entries.empty() && cr.entries.back().col == kv.first) {
                cr.entries.back().val += kv.second;
            } else {
                cr.entries.push_back({kv.first, kv.second});
            }
        }
        cr.entries.erase(
            std::remove_if(cr.entries.begin(), cr.entries.end(),
                           [](const CycEntry& e) { return e.val.is_zero(); }),
            cr.entries.end()
        );

        // Compute exact SM row satisfying the planted kernel vectors
        u128 d0 = 0, d1 = 0, d2 = 0;
        for (const auto& e : cr.entries) {
            u128 ev = e.val.eval_mod_r(bp.omega12, mr);
            d0 = mr.add_raw(d0, mr.mul_std(ev, out.planted_dlp_vlogs[e.col]));
            if (v_g1[e.col] != 0) d1 = mr.add_raw(d1, mr.mul_std(ev, v_g1[e.col]));
            if (sm_dim >= 4 && v_g2[e.col] != 0) d2 = mr.add_raw(d2, mr.mul_std(ev, v_g2[e.col]));
        }
        if (sm_dim >= 4) {
            u128 sm0 = rand_nz();
            u128 sm1 = mr.mul_std(mr.neg_raw(mr.add_raw(d0, mr.mul_std(sm0, s0))), inv_s1);
            u128 sm2 = mr.neg_raw(mr.add_raw(d1, mr.add_raw(mr.mul_std(sm0, a10), mr.mul_std(sm1, a11))));
            u128 sm3 = mr.neg_raw(mr.add_raw(d2, mr.add_raw(mr.mul_std(sm0, a20), mr.mul_std(sm1, a21))));
            out.sm_cols.push_back({sm0, sm1, sm2, sm3});
        } else {
            // Conj24 (2 SM cols): sm0*s0 + d0 = 0, sm1 + sm0*a10 + d1 = 0
            u128 sm0 = mr.mul_std(mr.neg_raw(d0), inv_s0);
            u128 sm1 = mr.neg_raw(mr.add_raw(d1, mr.mul_std(sm0, a10)));
            out.sm_cols.push_back({sm0, sm1, 0, 0});
        }

        out.rows.push_back(std::move(cr));
    }
    return out;
}

} // namespace bn80
