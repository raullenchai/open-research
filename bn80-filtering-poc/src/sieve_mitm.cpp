#include "sieve_mitm.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <thread>
#include <unordered_map>
#include <unordered_set>

namespace bn80 {

// ============================================================================
// Ball6D Construction with 1-Add-Per-Node BFS Spanning Tree
// ============================================================================
void Ball6D::build(int r_sq, bool half_space) {
    pts.clear();
    parent.clear();
    step_dim.clear();
    step_sgn.clear();

    // Always put origin at index 0 (virtual origin for half_space)
    pts.push_back({0, 0, 0, 0, 0, 0});
    parent.push_back(0);
    step_dim.push_back(0);
    step_sgn.push_back(0);

    // Pack 6 int8 coordinates into u64 for O(1) parent lookup
    auto pack = [](const std::array<int8_t, 6>& p) -> u64 {
        u64 k = 0;
        for (int i = 0; i < 6; ++i) {
            k |= (static_cast<u64>(static_cast<uint8_t>(p[i])) << (i * 8));
        }
        return k;
    };

    // Group points by squared norm so every parent is strictly earlier
    std::vector<std::vector<std::array<int8_t, 6>>> by_r2(static_cast<size_t>(r_sq + 1));
    int r_max = static_cast<int>(std::floor(std::sqrt(static_cast<double>(r_sq))));

    std::array<int8_t, 6> cur{};
    auto dfs = [&](auto& self, int d, int rem_r2, int first_nz) -> void {
        if (d == 6) {
            int used = r_sq - rem_r2;
            if (used == 0) return;
            if (half_space && first_nz <= 0) return;
            by_r2[static_cast<size_t>(used)].push_back(cur);
            return;
        }
        int lim = std::min(r_max, static_cast<int>(std::floor(std::sqrt(static_cast<double>(rem_r2)))));
        for (int v = -lim; v <= lim; ++v) {
            int fnz = (first_nz != 0) ? first_nz : ((v > 0) ? 1 : (v < 0 ? -1 : 0));
            if (half_space && fnz < 0) continue;
            cur[d] = static_cast<int8_t>(v);
            self(self, d + 1, rem_r2 - v * v, fnz);
        }
        cur[d] = 0;
    };
    dfs(dfs, 0, r_sq, 0);

    std::unordered_map<u64, u32> idx_map;
    idx_map.reserve(4096);
    idx_map[pack(pts[0])] = 0;

    for (int s = 1; s <= r_sq; ++s) {
        for (const auto& p : by_r2[static_cast<size_t>(s)]) {
            // Find any neighbor strictly closer to origin (reducing |p[d]| by 1)
            // Prefer reducing the LAST non-zero coordinate so half_space sign is ALWAYS preserved!
            int chosen_d = -1;
            int8_t sgn = 0;
            u32 par_idx = 0;
            for (int d = 5; d >= 0; --d) {
                if (p[d] != 0) {
                    auto q = p;
                    int8_t step = (p[d] > 0) ? 1 : -1;
                    q[d] = static_cast<int8_t>(p[d] - step);
                    auto it = idx_map.find(pack(q));
                    if (it != idx_map.end()) {
                        chosen_d = d;
                        sgn = step;
                        par_idx = it->second;
                        break;
                    }
                }
            }
            if (chosen_d == -1) {
                throw std::runtime_error("Ball6D spanning tree construction failed!");
            }
            u32 my_idx = static_cast<u32>(pts.size());
            pts.push_back(p);
            parent.push_back(par_idx);
            step_dim.push_back(static_cast<uint8_t>(chosen_d));
            step_sgn.push_back(sgn);
            idx_map[pack(p)] = my_idx;
        }
    }
}

// ============================================================================
// Fast Lemire / Radix-2^64 Divisibility Precomputation for f-side Trial Division
// ============================================================================
struct FastDivPrime {
    u32 p = 0;
    u32 p64 = 0;   // 2^64 mod p
    u32 p128 = 0;  // 2^128 mod p
    u32 p192 = 0;  // 2^192 mod p
    u32 p256 = 0;  // 2^256 mod p
    u64 inv64 = 0; // p^{-1} mod 2^64
    u64 lim64 = 0; // UINT64_MAX / p

    static FastDivPrime make(u32 prime) {
        FastDivPrime fd;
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

    // Division-free divisibility test on Int320 (exact for all odd primes < 2^28)
    inline bool divides_int320(const Int320& x) const {
        if ((x.w[5] | x.w[6] | x.w[7]) != 0) return x.mod_u64(p) == 0;
        if ((x.w[1] | x.w[2] | x.w[3] | x.w[4]) == 0) {
            return (x.w[0] * inv64) <= lim64;
        }
        u128 s = static_cast<u128>(x.w[0])
               + static_cast<u128>(x.w[1]) * p64
               + static_cast<u128>(x.w[2]) * p128
               + static_cast<u128>(x.w[3]) * p192
               + static_cast<u128>(x.w[4]) * p256;
        // s < 2^94; fold high 30 bits once
        u128 s2 = static_cast<u128>(static_cast<u64>(s))
                + static_cast<u128>(static_cast<u64>(s >> 64)) * p64;
        // s2 < 2^65; fold 1-bit carry if any
        u64 lo = static_cast<u64>(s2);
        u64 hi = static_cast<u64>(s2 >> 64);
        if (hi) {
            u64 add = hi * p64;
            u64 sum = lo + add;
            if (sum < lo) sum += p64;
            lo = sum;
        }
        return (lo * inv64) <= lim64;
    }
};

// ============================================================================
// Project g-side ideal onto 12D basis vectors mod ell
// ============================================================================
static inline void project_g_ideal_to_basis(
    const std::array<Vec12i64, 12>& basis,
    const GSideIdeal& id,
    u32 step_in[6],
    u32 step_out[6]
) {
    const u64 ell = id.ell;
    const u64 w = id.w, e = id.e, rX = id.rX;
    u64 v[6];
    v[0] = 1;
    v[1] = e;
    v[2] = (e * e) % ell;
    v[3] = w;
    v[4] = (w * e) % ell;
    v[5] = (w * v[2]) % ell;
    u64 vr[6];
    for (int i = 0; i < 6; ++i) vr[i] = (v[i] * rX) % ell;

    auto eval_vec = [&](const Vec12i64& b) -> u32 {
        i128 acc = 0;
        for (int i = 0; i < 6; ++i) {
            acc += static_cast<i128>(b[i]) * static_cast<i128>(v[i]);
            acc += static_cast<i128>(b[6 + i]) * static_cast<i128>(vr[i]);
        }
        i128 rem = acc % static_cast<i128>(ell);
        if (rem < 0) rem += static_cast<i128>(ell);
        return static_cast<u32>(rem);
    };
    for (int d = 0; d < 6; ++d) {
        step_in[d] = eval_vec(basis[d]);
        step_out[d] = eval_vec(basis[6 + d]);
    }
}

// ============================================================================
// Exactness Unit Test Helper (Direct-Array MITM Score Buffer)
// ============================================================================
std::vector<uint8_t> mitm_score_box_exact_test(
    const std::array<Vec12i64, 12>& basis,
    const Ball6D& ball_in,
    const Ball6D& ball_out,
    const std::vector<GSideIdeal>& ideals,
    u32 max_ell
) {
    const size_t n_in = ball_in.pts.size();
    const size_t n_out = ball_out.pts.size();
    std::vector<uint8_t> scores(n_out * n_in, 0);

    std::vector<u32> head(static_cast<size_t>(max_ell) + 8, 0xFFFFFFFFU);
    std::vector<u32> nxt(n_out, 0xFFFFFFFFU);
    std::vector<u32> saved_tgt(n_out, 0);
    std::vector<u32> au(n_in, 0);
    std::vector<u32> bo(n_out, 0);

    for (const auto& id : ideals) {
        u32 step_in[6], step_out[6];
        project_g_ideal_to_basis(basis, id, step_in, step_out);
        ball_out.eval_mod(step_out, id.ell, bo.data());
        ball_in.eval_mod(step_in, id.ell, au.data());

        for (size_t v = 1; v < n_out; ++v) {
            u32 tgt = (bo[v] == 0) ? 0 : (id.ell - bo[v]);
            saved_tgt[v] = tgt;
            nxt[v] = head[tgt];
            head[tgt] = static_cast<u32>(v);
        }
        for (size_t u = 0; u < n_in; ++u) {
            u32 h = head[au[u]];
            while (h != 0xFFFFFFFFU) {
                size_t cell = static_cast<size_t>(h) * n_in + u;
                int s = static_cast<int>(scores[cell]) + static_cast<int>(id.logp);
                scores[cell] = static_cast<uint8_t>(s > 255 ? 255 : s);
                h = nxt[h];
            }
        }
        for (size_t v = 1; v < n_out; ++v) {
            head[saved_tgt[v]] = 0xFFFFFFFFU;
        }
    }
    return scores;
}

// ============================================================================
// Worker Context for Branchless Direct-Array MITM Bucket Sieve + 2LP Cofactor
// ============================================================================
struct SieveHit {
    u32 cell;   // local_v * n_in + u
    u32 packed; // (ell << 8) | logp
};

struct WorkerScratch {
    std::vector<u32> head;       // direct-indexed flat array [max_ell + 8]
    std::vector<u32> nxt;        // linked list [max_outer_batch]
    std::vector<u32> saved_tgt;  // reset list [max_outer_batch]
    std::vector<u32> au;         // inner eval [n_in]
    std::vector<u32> bo;         // outer eval [n_out]
    std::vector<uint8_t> buf;    // 1 MB L2-resident byte sieve buffer
    std::vector<i32> surv_slot;  // maps cell -> survivor index (-1 if not survivor)
    std::vector<std::vector<SieveHit>> buckets;
    std::vector<u32> surv_cells;
    std::vector<std::vector<u32>> surv_ells;
};

// Reconstruct exact (a0, a1) from basis and integer coordinates (z_in, z_out)
static inline void reconstruct_a0_a1(
    const std::array<Vec12i64, 12>& basis,
    const std::array<int8_t, 6>& zin,
    const std::array<int8_t, 6>& zout,
    K6i64& a0, K6i64& a1
) {
    a0 = {0, 0, 0, 0, 0, 0};
    a1 = {0, 0, 0, 0, 0, 0};
    for (int d = 0; d < 6; ++d) {
        if (zin[d] != 0) {
            i64 z = zin[d];
            const auto& b = basis[d];
            for (int i = 0; i < 6; ++i) {
                a0[i] += z * b[i];
                a1[i] += z * b[6 + i];
            }
        }
        if (zout[d] != 0) {
            i64 z = zout[d];
            const auto& b = basis[6 + d];
            for (int i = 0; i < 6; ++i) {
                a0[i] += z * b[i];
                a1[i] += z * b[6 + i];
            }
        }
    }
}

// Compute adaptive byte sieve threshold for a box by sampling 16 points
static uint8_t compute_box_threshold(
    const std::array<Vec12i64, 12>& basis,
    const Ball6D& ball_in,
    const Ball6D& ball_out,
    const u32* active_vs, size_t n_slice,
    size_t v_beg,
    const BNParams& bp,
    u64 L_g,
    u64 q_g_hint,
    double slack_bits
) {
    std::vector<double> bits;
    bits.reserve(16);
    const size_t n_in = ball_in.pts.size();
    for (size_t s = 0; s < 16; ++s) {
        size_t u = (n_in > 1) ? (1 + ((s * 997 + 13) % (n_in - 1))) : 0;
        size_t idx = (s * 613 + 7) % n_slice;
        size_t v = active_vs ? static_cast<size_t>(active_vs[idx]) : (v_beg + idx);
        K6i64 a0, a1;
        reconstruct_a0_a1(basis, ball_in.pts[u], ball_out.pts[v], a0, a1);
        Int320 ng = norm_g_for_bp(a0, a1, bp);
        if (ng.is_zero()) continue;
        if (q_g_hint > 1) ng.try_div_u64(q_g_hint);
        ng.strip_small(2); ng.strip_small(3); ng.strip_small(5); ng.strip_small(7);
        for (u64 rp : bp.ramified_g_primes) {
            while (ng.try_div_u64(rp)) {}
        }
        bits.push_back(static_cast<double>(ng.bit_length()));
    }
    if (bits.empty()) return 1;
    std::sort(bits.begin(), bits.end());
    double med_bits = bits[bits.size() / 2];
    double lg_bits = std::log2(static_cast<double>(L_g));
    // Allow 2 large primes (2 * lg_bits) + slack_bits for small primes, variance & f_K > 1 free factors
    double req_bits = med_bits - 2.0 * lg_bits - slack_bits;
    if (req_bits < 6.0) req_bits = 6.0;
    int thr = static_cast<int>(std::floor(req_bits * 3.0));
    if (thr < 1) thr = 1;
    if (thr > 240) thr = 240;
    return static_cast<uint8_t>(thr);
}

// Check g-side & f-side multi-LP smoothness for a single sieve survivor
static bool verify_survivor_2lp(
    const K6i64& a0, const K6i64& a1,
    u64 q_g_hint,
    u64 q_f_hint,
    int max_lp,
    const std::vector<u32>& hit_g_ells,
    const BNParams& bp,
    const FactorBase& fb,
    const std::vector<FastDivPrime>& f_fast_primes,
    u64& g_smooth_counter
) {
    // Stage A: g-side norm
    Int320 ng = norm_g_for_bp(a0, a1, bp);
    if (ng.is_zero()) return false;
    if (q_g_hint > 1) {
        if (!ng.try_div_u64(q_g_hint)) return false;
        while (ng.try_div_u64(q_g_hint)) {}
    }
    ng.strip_small(2); ng.strip_small(3); ng.strip_small(5); ng.strip_small(7);
    for (u64 rp : bp.ramified_g_primes) {
        if (ng.fits_u128() && ng.to_u128() == 1) break;
        while (ng.try_div_u64(rp)) {}
    }
    for (u32 p : fb.small_primes_256) {
        if (ng.fits_u128() && ng.to_u128() == 1) break;
        while (ng.try_div_u64(p)) {}
    }
    for (u32 ell : hit_g_ells) {
        if (ng.fits_u128() && ng.to_u128() == 1) break;
        while (ng.try_div_u64(ell)) {}
    }
    if (!ng.fits_u128()) return false;
    u128 cg = ng.to_u128();
    const u128 lg_sq = static_cast<u128>(fb.L_g) * fb.L_g;
    if (max_lp <= 2) {
        if (cg > lg_sq) return false;
    } else {
        int lg_bits = 64 - __builtin_clzll(fb.L_g);
        int max_cg_bits = std::min(64, max_lp * lg_bits);
        int cg_bits = (cg == 0) ? 0 : ((cg >> 64) ? (128 - __builtin_clzll(static_cast<u64>(cg >> 64)))
                                                  : (64 - __builtin_clzll(static_cast<u64>(cg))));
        if (cg_bits > max_cg_bits) return false;
    }
    // Early subfield rejection (orb < 12 => vlog == 0) before Pollard-rho & f-side!
    ProjKey pk_early;
    if (!compute_projective_c12_key(a0, a1, bp.eta_case_a, bp.s_p1, pk_early)) return false;

    std::vector<u64> g_facs;
    if (cg > 1) {
        u64 g_rho_lim = (cg > lg_sq) ? 1500ULL : 4000ULL;
        if (!factor_smooth_u128(cg, fb.L_g, g_facs, g_rho_lim)) return false;
        // Count distinct active large primes > B_g
        int g_lp_cnt = (q_g_hint > fb.B_g) ? 1 : 0;
        u64 prev = 0;
        std::sort(g_facs.begin(), g_facs.end());
        for (u64 f : g_facs) {
            if (f > fb.B_g && f != prev) {
                u64 m5 = f % 5, m7 = f % 7;
                if ((m5 == 1 || m5 == 4) && (m7 == 1 || m7 == 6)) {
                    ++g_lp_cnt;
                }
            }
            prev = f;
        }
        int g_lp_max = (q_g_hint > fb.B_g) ? (max_lp + 1) : max_lp;
        if (g_lp_cnt > g_lp_max) return false;
    }
    ++g_smooth_counter;

    // Stage B: f-side norm (evaluated ONLY on <0.2% g-smooth orb=12 survivors!)
    Int320 nf = norm_f_for_bp(a0, a1, bp);
    if (nf.is_zero()) return false;
    if (q_f_hint > 1) {
        if (!nf.try_div_u64(q_f_hint)) return false;
        while (nf.try_div_u64(q_f_hint)) {}
    }
    nf.strip_small(2); nf.strip_small(3); nf.strip_small(5); nf.strip_small(7);
    for (u32 p : fb.small_primes_256) {
        if (nf.fits_u128() && nf.to_u128() == 1) break;
        while (nf.try_div_u64(p)) {}
    }
    for (const auto& fd : f_fast_primes) {
        if (nf.fits_u128() && nf.to_u128() == 1) break;
        if (fd.p <= 256) continue;
        if (fd.divides_int320(nf)) {
            nf.div_rem_u64(fd.p);
            while (fd.divides_int320(nf)) nf.div_rem_u64(fd.p);
        }
    }
    if (!nf.fits_u128()) return false;
    u128 cf = nf.to_u128();
    const u128 lf_sq = static_cast<u128>(fb.L_f) * fb.L_f;
    if (max_lp <= 2) {
        if (cf > lf_sq) return false;
    } else {
        int lf_bits = 64 - __builtin_clzll(fb.L_f);
        int max_cf_bits = std::min(96, max_lp * lf_bits);
        int cf_bits = (cf == 0) ? 0 : ((cf >> 64) ? (128 - __builtin_clzll(static_cast<u64>(cf >> 64)))
                                                  : (64 - __builtin_clzll(static_cast<u64>(cf))));
        if (cf_bits > max_cf_bits) return false;
    }
    if (cf > 1) {
        std::vector<u64> f_facs;
        if (!factor_smooth_u128(cf, fb.L_f, f_facs, 5000)) return false;
        std::sort(f_facs.begin(), f_facs.end());
        int f_lp_cnt = (q_f_hint > fb.B_f) ? 1 : 0;
        u64 prev = 0;
        for (u64 f : f_facs) {
            if (f == prev) continue;
            prev = f;
            u64 m5 = f % 5, m7 = f % 7;
            bool s5 = (m5 == 1 || m5 == 4);
            bool s7 = (m7 == 1 || m7 == 6);
            if (s5 && s7) {
                if (f > fb.B_f) ++f_lp_cnt;
            } else if (!s5 && s7 && bp.poly_mode == PolyMode::Special48) {
                u128 f2 = static_cast<u128>(f) * f;
                if (f2 > fb.L_f) return false;
                if (f2 > fb.B_f) ++f_lp_cnt;
            }
            // !s7 => f_K in {3, 6} => vlog == 0; Conj24 !s5 => no f_K=2 roots => vlog == 0!
        }
        int f_lp_max = (q_f_hint > fb.B_f) ? (max_lp + 1) : max_lp;
        if (f_lp_cnt > f_lp_max) return false;
    }
    return true;
}

// Sieve a single 12D basis over outer indices (either [v_beg, v_end) or active_vs[0..n_active))
static void sieve_basis_slice(
    const std::array<Vec12i64, 12>& basis,
    u64 q_g_hint,
    u64 q_f_hint,
    const SpecialQ* skip_g_ideal,
    double slack_bits,
    int max_lp,
    const Ball6D& ball_in,
    const Ball6D& ball_out,
    size_t v_beg, size_t v_end,
    const u32* active_vs, size_t n_active,
    const BNParams& bp,
    const FactorBase& fb,
    const std::vector<FastDivPrime>& f_fast_primes,
    WorkerScratch& sc,
    std::vector<RawRelation>& local_rels,
    u64& local_cands,
    u64& local_survs,
    u64& local_gsmooth
) {
    const size_t n_in = ball_in.pts.size();
    const size_t n_slice = active_vs ? n_active : (v_end - v_beg);
    if (n_slice == 0 || n_in == 0) return;

    size_t bo_limit = v_end;
    if (active_vs) {
        bo_limit = 0;
        for (size_t i = 0; i < n_slice; ++i) {
            if (static_cast<size_t>(active_vs[i]) + 1 > bo_limit) {
                bo_limit = static_cast<size_t>(active_vs[i]) + 1;
            }
        }
    }

    const uint8_t thresh = compute_box_threshold(
        basis, ball_in, ball_out, active_vs, n_slice, v_beg, bp, fb.L_g, q_g_hint, slack_bits
    );

    // Choose L2-resident chunk size: chunk_out * n_in <= 1,048,576 bytes
    size_t chunk_out = std::max<size_t>(1, 1048576 / n_in);
    size_t num_chunks = (n_slice + chunk_out - 1) / chunk_out;
    if (sc.buckets.size() < num_chunks) sc.buckets.resize(num_chunks);
    for (size_t c = 0; c < num_chunks; ++c) sc.buckets[c].clear();

    // Precompute ideal projections & scatter hits into chunk buckets
    for (const auto& id : fb.g_unfolded) {
        if (skip_g_ideal != nullptr && id.ell == skip_g_ideal->q &&
            id.w == skip_g_ideal->w && id.e == skip_g_ideal->e && id.rX == skip_g_ideal->rX) {
            continue; // Already enforced by special-q_g lattice!
        }
        u32 step_in[6], step_out[6];
        project_g_ideal_to_basis(basis, id, step_in, step_out);
        ball_out.eval_mod(step_out, id.ell, sc.bo.data(), bo_limit);
        ball_in.eval_mod(step_in, id.ell, sc.au.data());

        // Link outer slice into direct-indexed flat array head[ell]
        for (size_t lv = 0; lv < n_slice; ++lv) {
            size_t v = active_vs ? static_cast<size_t>(active_vs[lv]) : (v_beg + lv);
            u32 b = sc.bo[v];
            u32 tgt = (b == 0) ? 0 : (id.ell - b);
            sc.saved_tgt[lv] = tgt;
            sc.nxt[lv] = sc.head[tgt];
            sc.head[tgt] = static_cast<u32>(lv);
        }

        const u32 packed = (id.ell << 8) | static_cast<u32>(id.logp);
        for (size_t u = 0; u < n_in; ++u) {
            u32 h = sc.head[sc.au[u]];
            while (h != 0xFFFFFFFFU) {
                size_t cid = h / chunk_out;
                size_t local_v = h - cid * chunk_out;
                u32 cell = static_cast<u32>(local_v * n_in + u);
                sc.buckets[cid].push_back({cell, packed});
                h = sc.nxt[h];
            }
        }

        // Sparse O(n_slice) reset of touched entries only!
        for (size_t lv = 0; lv < n_slice; ++lv) {
            sc.head[sc.saved_tgt[lv]] = 0xFFFFFFFFU;
        }
    }

    local_cands += static_cast<u64>(n_in) * static_cast<u64>(n_slice);

    // Process each L2-resident chunk
    const u64 q_out_hint = (q_g_hint > 1) ? q_g_hint : q_f_hint;
    for (size_t cid = 0; cid < num_chunks; ++cid) {
        size_t c_lv0 = cid * chunk_out;
        size_t c_lv1 = std::min(n_slice, c_lv0 + chunk_out);
        size_t c_cells = (c_lv1 - c_lv0) * n_in;

        if (sc.buf.size() < c_cells) sc.buf.resize(c_cells);
        std::memset(sc.buf.data(), 0, c_cells);

        const auto& bkt = sc.buckets[cid];
        for (const auto& h : bkt) {
            int s = static_cast<int>(sc.buf[h.cell]) + static_cast<int>(h.packed & 0xFFU);
            sc.buf[h.cell] = static_cast<uint8_t>(s > 255 ? 255 : s);
        }

        sc.surv_cells.clear();
        for (size_t cell = 0; cell < c_cells; ++cell) {
            if (sc.buf[cell] >= thresh) {
                sc.surv_cells.push_back(static_cast<u32>(cell));
            }
        }
        if (sc.surv_cells.empty()) continue;
        local_survs += sc.surv_cells.size();

        if (sc.surv_slot.size() < c_cells) sc.surv_slot.assign(c_cells, -1);
        sc.surv_ells.resize(sc.surv_cells.size());
        for (size_t si = 0; si < sc.surv_cells.size(); ++si) {
            sc.surv_slot[sc.surv_cells[si]] = static_cast<i32>(si);
            sc.surv_ells[si].clear();
        }
        for (const auto& h : bkt) {
            i32 si = sc.surv_slot[h.cell];
            if (si >= 0) sc.surv_ells[static_cast<size_t>(si)].push_back(h.packed >> 8);
        }

        for (size_t si = 0; si < sc.surv_cells.size(); ++si) {
            u32 cell = sc.surv_cells[si];
            sc.surv_slot[cell] = -1; // reset sparse entry
            size_t local_v = cell / n_in;
            size_t u = cell - local_v * n_in;
            size_t lv = c_lv0 + local_v;
            size_t v = active_vs ? static_cast<size_t>(active_vs[lv]) : (v_beg + lv);
            K6i64 a0, a1;
            reconstruct_a0_a1(basis, ball_in.pts[u], ball_out.pts[v], a0, a1);
            if ((a0[0] | a0[1] | a0[2] | a0[3] | a0[4] | a0[5]) == 0 ||
                (a1[0] | a1[1] | a1[2] | a1[3] | a1[4] | a1[5]) == 0) {
                continue;
            }
            if (verify_survivor_2lp(a0, a1, q_g_hint, q_f_hint, max_lp, sc.surv_ells[si], bp, fb, f_fast_primes, local_gsmooth)) {
                local_rels.push_back({a0, a1, q_out_hint});
            }
        }
    }
}

// ============================================================================
// JSONL Serialization & Deserialization
// ============================================================================
static std::string format_relation_jsonl(const RawRelation& r) {
    std::ostringstream oss;
    oss << "{\"a0\":[" << r.a0[0] << "," << r.a0[1] << "," << r.a0[2] << ","
        << r.a0[3] << "," << r.a0[4] << "," << r.a0[5] << "],\"a1\":["
        << r.a1[0] << "," << r.a1[1] << "," << r.a1[2] << ","
        << r.a1[3] << "," << r.a1[4] << "," << r.a1[5] << "],\"q\":" << r.q_hint << "}\n";
    return oss.str();
}

std::vector<RawRelation> load_relations_jsonl(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open relations file: " + path);
    std::vector<RawRelation> rels;
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        // Fast parse of 13 signed/unsigned integers after keys "a0", "a1", "q"
        auto p0 = line.find('[');
        if (p0 == std::string::npos) continue;
        RawRelation r;
        const char* cur = line.c_str() + p0 + 1;
        char* endp = nullptr;
        for (int i = 0; i < 6; ++i) {
            r.a0[i] = std::strtoll(cur, &endp, 10);
            cur = endp;
            while (*cur == ',' || *cur == ' ') ++cur;
        }
        auto p1 = line.find('[', static_cast<size_t>(cur - line.c_str()));
        if (p1 == std::string::npos) continue;
        cur = line.c_str() + p1 + 1;
        for (int i = 0; i < 6; ++i) {
            r.a1[i] = std::strtoll(cur, &endp, 10);
            cur = endp;
            while (*cur == ',' || *cur == ' ') ++cur;
        }
        auto pq = line.find("\"q\":", static_cast<size_t>(cur - line.c_str()));
        if (pq != std::string::npos) {
            r.q_hint = std::strtoull(line.c_str() + pq + 4, &endp, 10);
        }
        rels.push_back(r);
    }
    return rels;
}

// ============================================================================
// Main Multi-Threaded Stage 1 Siever (sq-f and q1 modes, sharded & resumable)
// ============================================================================
SieveStats run_stage1_sieve(
    const BNParams& bp,
    const FactorBase& fb,
    const SieveConfig& cfg,
    std::vector<RawRelation>& out_rels
) {
    auto t0 = std::chrono::steady_clock::now();
    SieveStats st;
    out_rels.clear();

    const int nthreads = (cfg.threads > 0)
        ? cfg.threads
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));

    // Precompute fast Lemire divisors for f_split_primes
    std::vector<FastDivPrime> f_fast_primes;
    f_fast_primes.reserve(fb.f_split_primes.size());
    for (u32 p : fb.f_split_primes) f_fast_primes.push_back(FastDivPrime::make(p));

    // Concurrent deduplication set (Q_HASH projective C_12 key) + optional JSONL output
    std::unordered_set<ProjKey, ProjKeyHash> seen_keys;
    seen_keys.reserve(static_cast<size_t>(cfg.target_unique_rels * 1.4));
    std::mutex rel_mtx;

    // Resume from existing JSONL + checkpoint if present
    u64 resume_q_idx = cfg.q_start;
    if (!cfg.out_rels_path.empty()) {
        std::ifstream existing(cfg.out_rels_path);
        if (existing.good()) {
            existing.close();
            auto prev = load_relations_jsonl(cfg.out_rels_path);
            for (const auto& r : prev) {
                ProjKey pk;
                if (compute_projective_c12_key(r.a0, r.a1, bp.eta_case_a, bp.s_p1, pk)) {
                    if (seen_keys.insert(pk).second) {
                        out_rels.push_back(r);
                    }
                }
            }
            st.unique_relations = out_rels.size();
            if (!cfg.ckpt_path.empty()) {
                std::ifstream ck(cfg.ckpt_path);
                u64 saved_q = 0;
                if (ck >> saved_q && saved_q > resume_q_idx) resume_q_idx = saved_q;
            }
            if (!cfg.quiet && !out_rels.empty()) {
                std::cout << "  [Stage 1 Resume] Loaded " << out_rels.size()
                          << " unique relations, resuming at q_idx=" << resume_q_idx << "\n";
            }
        }
    }

    std::ofstream ofs_rels;
    if (!cfg.out_rels_path.empty()) {
        ofs_rels.open(cfg.out_rels_path, std::ios::app);
        if (!ofs_rels) throw std::runtime_error("Cannot open output relations file: " + cfg.out_rels_path);
    }

    std::atomic<bool> stop_flag{false};
    if (cfg.q_end == 0 && out_rels.size() >= cfg.target_unique_rels) {
        stop_flag.store(true);
    }

    auto commit_batch = [&](const std::vector<RawRelation>& batch, u64 q_watermark) {
        std::lock_guard<std::mutex> lk(rel_mtx);
        for (const auto& r : batch) {
            ++st.raw_smooth_relations;
            ProjKey pk;
            if (!compute_projective_c12_key(r.a0, r.a1, bp.eta_case_a, bp.s_p1, pk)) {
                ++st.rejected_subfield;
                continue;
            }
            if (!seen_keys.insert(pk).second) {
                ++st.rejected_dupes;
                continue;
            }
            out_rels.push_back(r);
            if (ofs_rels.is_open()) ofs_rels << format_relation_jsonl(r);
        }
        if (ofs_rels.is_open()) ofs_rels.flush();
        st.unique_relations = out_rels.size();
        if (!cfg.ckpt_path.empty() && q_watermark > 0) {
            std::ofstream ck(cfg.ckpt_path);
            ck << q_watermark << "\n";
        }
        if (cfg.q_end == 0 && st.unique_relations >= cfg.target_unique_rels) {
            stop_flag.store(true);
        }
    };

    const u32 max_g_ell = fb.g_unfolded.empty() ? 256 : fb.g_unfolded.back().ell;
    const double auto_conj_skew = std::max(
        4.0, 0.5 * std::sqrt(static_cast<double>(std::abs(bp.g_c0)) / static_cast<double>(std::abs(bp.g_c1)))
    );
    const double skew_val = (cfg.skew > 0.0)
        ? cfg.skew
        : ((bp.poly_mode == PolyMode::Conj24) ? auto_conj_skew : 0.75);
    const double slack_bits = (cfg.sieve_slack > 0.0)
        ? cfg.sieve_slack
        : ((bp.poly_mode == PolyMode::Conj24) ? 8.0 : 10.0);
    // Embedding12D: |a0| / (|a1|*sqrt(|tau|)) ~ w1_scale / w0_scale = skew_val
    const double w0_scale = 1.0 / std::sqrt(skew_val);
    const double w1_scale = std::sqrt(skew_val);

    auto last_log = std::chrono::steady_clock::now();
    auto maybe_log_progress = [&](u64 boxes_done, u64 cands_done, u64 gsmooth_done) {
        if (cfg.quiet) return;
        auto now = std::chrono::steady_clock::now();
        double since = std::chrono::duration<double>(now - last_log).count();
        if (since >= 5.0) {
            last_log = now;
            double dt = std::chrono::duration<double>(now - t0).count();
            double rps = (dt > 0.0) ? (static_cast<double>(st.unique_relations) / dt) : 0.0;
            double gcs = (dt > 0.0) ? (static_cast<double>(cands_done) / 1e9 / dt) : 0.0;
            std::cout << "    [Stage 1] " << std::fixed << std::setprecision(1) << dt << "s | "
                      << st.unique_relations << "/" << cfg.target_unique_rels << " unique ("
                      << std::setprecision(2) << rps << " rel/s) | "
                      << boxes_done << " boxes | " << std::setprecision(3) << gcs
                      << " Gc/s | g_smooth=" << gsmooth_done << std::endl;
        }
    };

    if (cfg.mode == "sq-f" || cfg.mode == "sq-g") {
        const bool is_sq_g = (cfg.mode == "sq-g");
        const int r_in = (cfg.r6_in_sq > 0) ? cfg.r6_in_sq : cfg.r6_sq;
        const int r_out = (cfg.r6_out_sq > 0) ? cfg.r6_out_sq : cfg.r6_sq;
        Ball6D ball_in, ball_out;
        ball_in.build(r_in, false);
        ball_out.build(r_out, true);

        size_t pool_target = (cfg.q_end > 0)
            ? static_cast<size_t>(cfg.q_end)
            : std::max<size_t>(8192, static_cast<size_t>(cfg.target_unique_rels * 4));
        std::vector<SpecialQ> sq_pool;
        if (!cfg.q_list_path.empty()) {
            std::ifstream qfs(cfg.q_list_path);
            if (!qfs) throw std::runtime_error("Cannot open --q-list file: " + cfg.q_list_path);
            u64 qq = 0, ww = 0, ee = 0, rr = 0;
            while (qfs >> qq >> ww >> ee >> rr) {
                sq_pool.push_back({qq, ww, ee, rr});
            }
            if (!cfg.quiet) {
                std::cout << "  [Stage 1] Loaded " << sq_pool.size()
                          << " targeted special-q ideals from " << cfg.q_list_path << "\n";
            }
        } else if (is_sq_g) {
            u64 q_min = (cfg.q_min_override > 0)
                ? cfg.q_min_override
                : ((bp.poly_mode == PolyMode::Conj24) ? 181ULL : std::max<u64>(181, fb.B_g / 2));
            sq_pool = FactorBase::generate_g_special_qs(bp, q_min, fb.L_g, pool_target);
            if (sq_pool.empty()) {
                sq_pool = FactorBase::generate_g_special_qs(bp, 181, fb.L_g, pool_target);
            }
        } else {
            u64 q_min = (cfg.q_min_override > 0)
                ? cfg.q_min_override
                : ((bp.poly_mode == PolyMode::Conj24) ? 181ULL : std::max<u64>(181, fb.B_f / 2));
            sq_pool = FactorBase::generate_f_special_qs(bp, q_min, fb.L_f, pool_target);
            if (sq_pool.empty()) {
                sq_pool = FactorBase::generate_f_special_qs(bp, 181, fb.L_f, pool_target);
            }
        }

        const u64 q_limit = (cfg.q_end > 0)
            ? std::min<u64>(cfg.q_end, sq_pool.size())
            : static_cast<u64>(sq_pool.size());

        std::atomic<u64> next_q{resume_q_idx};
        std::atomic<u64> tot_boxes{0}, tot_cands{0}, tot_survs{0}, tot_gsmooth{0};

        auto worker = [&]() {
            WorkerScratch sc;
            sc.head.assign(static_cast<size_t>(max_g_ell) + 8, 0xFFFFFFFFU);
            sc.nxt.resize(ball_out.pts.size());
            sc.saved_tgt.resize(ball_out.pts.size());
            sc.au.resize(ball_in.pts.size());
            sc.bo.resize(ball_out.pts.size());

            std::vector<RawRelation> local_rels;
            while (!stop_flag.load(std::memory_order_relaxed)) {
                u64 qi = next_q.fetch_add(1);
                if (qi >= q_limit) break;
                const auto& sq = sq_pool[static_cast<size_t>(qi)];
                auto basis = build_special_q_lattice_12d(sq.q, sq.w, sq.e, sq.rX, w0_scale, w1_scale);

                local_rels.clear();
                u64 lc = 0, ls = 0, lgs = 0;
                sieve_basis_slice(
                    basis,
                    is_sq_g ? sq.q : 1,
                    is_sq_g ? 1 : sq.q,
                    is_sq_g ? &sq : nullptr,
                    slack_bits,
                    cfg.max_lp,
                    ball_in, ball_out, 1, ball_out.pts.size(),
                    nullptr, 0,
                    bp, fb, f_fast_primes, sc, local_rels, lc, ls, lgs
                );
                u64 bd = tot_boxes.fetch_add(1) + 1;
                u64 cd = tot_cands.fetch_add(lc) + lc;
                tot_survs.fetch_add(ls);
                u64 gd = tot_gsmooth.fetch_add(lgs) + lgs;
                commit_batch(local_rels, qi + 1);
                {
                    std::lock_guard<std::mutex> lk(rel_mtx);
                    maybe_log_progress(bd, cd, gd);
                }
            }
        };

        std::vector<std::thread> pool;
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();

        st.boxes_done = tot_boxes.load();
        st.candidates_total = tot_cands.load();
        st.g_sieve_survivors = tot_survs.load();
        st.g_smooth_count = tot_gsmooth.load();
    } else {
        // q=1 progressive-shell mode: streams through outer 6D shells on unimodular O_{K_6}^2
        auto basis = build_q1_lattice_12d(w0_scale, w1_scale);
        int r_in = (cfg.r6_in_sq > 0) ? cfg.r6_in_sq : std::min(cfg.q1_r_in_sq, 24);
        int r_out = (cfg.r6_out_sq > 0) ? cfg.r6_out_sq : std::min(cfg.q1_r_out_sq, 28);

        Ball6D ball_in, ball_out;
        ball_in.build(r_in, false);
        ball_out.build(r_out, true);

        // Deduplicate outer ball modulo {+/- 1} x C_6 (exact orthogonal isometry of K_{6,35}^+!)
        // Eliminates ~6x redundant Galois-conjugate work with zero loss of unique C_12 orbits.
        std::vector<u32> canon_outer;
        canon_outer.reserve(ball_out.pts.size() / 5 + 64);
        {
            std::unordered_set<ProjKey, ProjKeyHash> seen_a1;
            seen_a1.reserve(ball_out.pts.size() / 4 + 64);
            auto red_q = [](i64 x) -> u64 {
                i64 r = x % static_cast<i64>(Q_HASH);
                return static_cast<u64>(r < 0 ? r + static_cast<i64>(Q_HASH) : r);
            };
            const std::array<int8_t, 6> zero_in{};
            for (size_t v = 1; v < ball_out.pts.size(); ++v) {
                K6i64 a0_tmp, a1_tmp;
                reconstruct_a0_a1(basis, zero_in, ball_out.pts[v], a0_tmp, a1_tmp);
                const K6i64& out_elt = ((a1_tmp[0] | a1_tmp[1] | a1_tmp[2] | a1_tmp[3] | a1_tmp[4] | a1_tmp[5]) != 0)
                    ? a1_tmp : a0_tmp;
                K6u64 cur;
                for (int i = 0; i < 6; ++i) cur[i] = red_q(out_elt[i]);
                K6u64 best = cur;
                for (int j = 0; j < 6; ++j) {
                    if (cur < best) best = cur;
                    K6u64 neg;
                    for (int i = 0; i < 6; ++i) neg[i] = (cur[i] == 0) ? 0 : (Q_HASH - cur[i]);
                    if (neg < best) best = neg;
                    cur = gamma12_k6_mod_u64(cur, bp.eta_case_a, Q_HASH);
                }
                ProjKey pk{best};
                if (seen_a1.insert(pk).second) {
                    canon_outer.push_back(static_cast<u32>(v));
                }
            }
        }

        const size_t n_outer_tot = canon_outer.size();
        const size_t target_batches = static_cast<size_t>(nthreads) * 3;
        const size_t batch_out = std::max<size_t>(
            64, std::min<size_t>(2048, (n_outer_tot + target_batches - 1) / target_batches)
        );
        const u64 num_batches = (n_outer_tot + batch_out - 1) / batch_out;

        std::atomic<u64> next_b{0};
        std::atomic<u64> tot_boxes{0}, tot_cands{0}, tot_survs{0}, tot_gsmooth{0};

        auto worker = [&]() {
            WorkerScratch sc;
            sc.head.assign(static_cast<size_t>(max_g_ell) + 8, 0xFFFFFFFFU);
            sc.nxt.resize(batch_out);
            sc.saved_tgt.resize(batch_out);
            sc.au.resize(ball_in.pts.size());
            sc.bo.resize(ball_out.pts.size());

            std::vector<RawRelation> local_rels;
            while (!stop_flag.load(std::memory_order_relaxed)) {
                u64 bi = next_b.fetch_add(1);
                if (bi >= num_batches) break;
                size_t off = static_cast<size_t>(bi) * batch_out;
                size_t cnt = std::min(batch_out, n_outer_tot - off);
                local_rels.clear();
                u64 lc = 0, ls = 0, lgs = 0;
                sieve_basis_slice(
                    basis, 1, 1, nullptr, slack_bits, cfg.max_lp, ball_in, ball_out, 0, 0,
                    canon_outer.data() + off, cnt,
                    bp, fb, f_fast_primes, sc, local_rels, lc, ls, lgs
                );
                u64 bd = tot_boxes.fetch_add(1) + 1;
                u64 cd = tot_cands.fetch_add(lc) + lc;
                tot_survs.fetch_add(ls);
                u64 gd = tot_gsmooth.fetch_add(lgs) + lgs;
                commit_batch(local_rels, bi + 1);
                {
                    std::lock_guard<std::mutex> lk(rel_mtx);
                    maybe_log_progress(bd, cd, gd);
                }
            }
        };

        std::vector<std::thread> pool;
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();

        st.boxes_done = tot_boxes.load();
        st.candidates_total = tot_cands.load();
        st.g_sieve_survivors = tot_survs.load();
        st.g_smooth_count = tot_gsmooth.load();
    }

    auto t1 = std::chrono::steady_clock::now();
    st.elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
    return st;
}

} // namespace bn80
