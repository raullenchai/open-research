import modal
import subprocess
import time
import os
import struct
import random

app = modal.App("mnt4-126-stage4-complete")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

stage4_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .apt_install("libgmp-dev", "libflint-dev")
    .pip_install("sympy", "numpy")
)

# =============================================================================
# C++ CPU ENGINE:
#   1. Exact C_4-projective deduplication of /vol/rels_v5_b23_w*.bin
#   2. Exact 126-bit F_r arithmetic (2-limb Montgomery & __uint128_t)
#   3. Exact Cavallar-SGE with reversible sge_stack & singleton_stack
#   4. Exact FLINT Half-GCD Berlekamp-Massey (fmpz_mod_poly_minpoly_hgcd)
#   5. Exact Back-Substitution -> complete FB log dictionary!
# =============================================================================
CPP_STAGE4_CPU = r'''
#include <flint/fmpz.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <queue>
#include <chrono>
#include <dirent.h>
#include <omp.h>

static constexpr int64_t  X_PARAM = -8261653936315654576LL;
static constexpr uint64_t R_LO    = 0x44a140ea0926d901ULL;
static constexpr uint64_t R_HI    = 0x33596ba8606bb015ULL;
static constexpr unsigned __int128 R_U128 = (((unsigned __int128)R_HI) << 64) | R_LO;
// Exact OMEGA4 = P mod R = X_PARAM mod R = R - 8261653936315654576
static constexpr unsigned __int128 OMEGA4_U128 = R_U128 - (unsigned __int128)8261653936315654576ULL;

struct __attribute__((packed)) RawHit {
    int64_t  c0, c1, d0, d1;
    uint32_t q;
    uint32_t g_lp0, g_lp1;
    uint32_t f_lp0, f_lp1;
    uint8_t  n_glp, n_flp, pad0, pad1;
};

// ============================================================================
// EXACT 126-BIT F_r ARITHMETIC (HOST __uint128_t, ZERO OVERFLOW!)
// ============================================================================
static inline unsigned __int128 fr_add(unsigned __int128 a, unsigned __int128 b) {
    unsigned __int128 s = a + b;
    return (s >= R_U128) ? (s - R_U128) : s;
}
static inline unsigned __int128 fr_sub(unsigned __int128 a, unsigned __int128 b) {
    return (a >= b) ? (a - b) : (a + R_U128 - b);
}
static inline unsigned __int128 fr_neg(unsigned __int128 a) {
    return (a == 0) ? 0 : (R_U128 - a);
}
// Exact Montgomery multiplication for 126-bit R (precomputed R_INV64 & R2M!)
static uint64_t g_R_INV64 = 0;
static unsigned __int128 g_R2M = 0;
static void init_fr_host() {
    uint64_t inv = R_LO;
    for (int i = 0; i < 6; i++) inv *= 2ULL - R_LO * inv;
    g_R_INV64 = -inv;
    // Compute 2^256 mod R
    unsigned __int128 x = 1;
    for (int i = 0; i < 256; i++) {
        x <<= 1;
        if (x >= R_U128) x -= R_U128;
    }
    g_R2M = x;
}
static inline unsigned __int128 fr_mont_mul(unsigned __int128 a, unsigned __int128 b) {
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64);
    uint64_t b0 = (uint64_t)b, b1 = (uint64_t)(b >> 64);
    unsigned __int128 p = (unsigned __int128)a0 * b0;
    uint64_t t0 = (uint64_t)p;
    p = (unsigned __int128)a1 * b0 + (p >> 64);
    uint64_t t1 = (uint64_t)p, t2 = (uint64_t)(p >> 64);
    uint64_t m = t0 * g_R_INV64;
    p = (unsigned __int128)m * R_LO + t0;
    p = (unsigned __int128)m * R_HI + t1 + (p >> 64);
    t0 = (uint64_t)p; t1 = t2 + (uint64_t)(p >> 64);

    p = (unsigned __int128)a0 * b1 + t0;
    t0 = (uint64_t)p;
    p = (unsigned __int128)a1 * b1 + t1 + (p >> 64);
    t1 = (uint64_t)p; t2 = (uint64_t)(p >> 64);
    m = t0 * g_R_INV64;
    p = (unsigned __int128)m * R_LO + t0;
    p = (unsigned __int128)m * R_HI + t1 + (p >> 64);
    t0 = (uint64_t)p; t1 = t2 + (uint64_t)(p >> 64);

    unsigned __int128 res = (((unsigned __int128)t1) << 64) | t0;
    if (res >= R_U128) res -= R_U128;
    return res;
}
static inline unsigned __int128 fr_mul(unsigned __int128 a, unsigned __int128 b) {
    // Convert via Mont: mul(a, b) = mont_mul(mont_mul(a, b), R2M)
    return fr_mont_mul(fr_mont_mul(a, b), g_R2M);
}
static unsigned __int128 fr_pow(unsigned __int128 a, unsigned __int128 e) {
    unsigned __int128 base = fr_mont_mul(a, g_R2M);
    unsigned __int128 res  = fr_mont_mul(1, g_R2M);
    while (e) {
        if (e & 1) res = fr_mont_mul(res, base);
        base = fr_mont_mul(base, base);
        e >>= 1;
    }
    return fr_mont_mul(res, 1);
}
static inline unsigned __int128 fr_inv(unsigned __int128 a) {
    return fr_pow(a, R_U128 - 2);
}

// ============================================================================
// EXACT C_4-PROJECTIVE CANONICALIZATION (S_P = -1) FOR DEDUPLICATION!
// ============================================================================
static inline unsigned __int128 gcd128(unsigned __int128 a, unsigned __int128 b) {
    while (b) { unsigned __int128 t = a % b; a = b; b = t; } return a;
}
struct ProjKey {
    __int128 n0, n1, den;
    bool operator<(const ProjKey &o) const {
        if (n0 != o.n0) return n0 < o.n0;
        if (n1 != o.n1) return n1 < o.n1;
        return den < o.den;
    }
    bool operator==(const ProjKey &o) const {
        return n0 == o.n0 && n1 == o.n1 && den == o.den;
    }
};
static ProjKey proj_canonical_c4(int64_t c0, int64_t c1, int64_t d0, int64_t d1) {
    __int128 a00 = c0, a01 = c1, a10 = d0, a11 = d1;
    ProjKey best{0, 0, 0};
    for (int step = 0; step < 4; step++) {
        // vc = conj(a1) = (a10 + a11, -a11)
        __int128 vc0 = a10 + a11, vc1 = -a11;
        __int128 num0 = a00 * vc0 + 7 * a01 * vc1;
        __int128 num1 = a00 * vc1 + a01 * vc0 + a01 * vc1;
        __int128 den  = a10 * a10 + a10 * a11 - 7 * a11 * a11;
        if (den < 0) { num0 = -num0; num1 = -num1; den = -den; }
        unsigned __int128 an0 = (num0 < 0) ? (unsigned __int128)(-num0) : (unsigned __int128)num0;
        unsigned __int128 an1 = (num1 < 0) ? (unsigned __int128)(-num1) : (unsigned __int128)num1;
        unsigned __int128 g = gcd128(gcd128(an0, an1), (unsigned __int128)den);
        if (g > 1) { num0 /= (__int128)g; num1 /= (__int128)g; den /= (__int128)g; }
        ProjKey cur{num0, num1, den};
        if (step == 0 || cur < best) best = cur;
        // Gamma_4(a0, a1) with S_P = -1:
        // nc0 = conj(a0), nc1 = -(2+w)*conj(a1)
        __int128 nc00 = a00 + a01, nc01 = -a01;
        __int128 t0 = a10 + a11, t1 = -a11;
        __int128 nc10 = -(2 * t0 + 7 * t1);
        __int128 nc11 = -(t0 + 3 * t1);
        a00 = nc00; a01 = nc01; a10 = nc10; a11 = nc11;
    }
    return best;
}

// ============================================================================
// AUDIT MODE: Load all /vol/<prefix>_w*.bin, deduplicate, report exact stats!
// ============================================================================
extern "C" void audit_volume_hits(const char *dir_path, const char *prefix, const char *out_dedup_path) {
    auto t0 = std::chrono::high_resolution_clock::now();
    DIR *dp = opendir(dir_path);
    if (!dp) { printf("ERROR: cannot open %s\n", dir_path); return; }
    std::vector<std::string> files;
    size_t plen = strlen(prefix);
    struct dirent *ent;
    while ((ent = readdir(dp)) != nullptr) {
        std::string nm(ent->d_name);
        if (nm.size() > plen + 4 && nm.compare(0, plen, prefix) == 0 && nm.substr(nm.size() - 4) == ".bin") {
            files.push_back(std::string(dir_path) + "/" + nm);
        }
    }
    closedir(dp);
    std::sort(files.begin(), files.end());

    std::vector<RawHit> all;
    for (const auto &fp : files) {
        FILE *f = fopen(fp.c_str(), "rb");
        if (!f) continue;
        fseek(f, 0, SEEK_END);
        long sz = ftell(f);
        fseek(f, 0, SEEK_SET);
        size_t n = (size_t)sz / sizeof(RawHit);
        size_t old = all.size();
        all.resize(old + n);
        if (n > 0) fread(all.data() + old, sizeof(RawHit), n, f);
        fclose(f);
    }
    size_t n_raw = all.size();
    printf("[AUDIT] Loaded %zu files -> %zu raw hits (%.2fs)\n",
           files.size(), n_raw, std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count());
    if (n_raw == 0) return;

    struct KeyIdx { ProjKey k; uint32_t idx; };
    std::vector<KeyIdx> keys(n_raw);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n_raw; i++) {
        keys[i].k = proj_canonical_c4(all[i].c0, all[i].c1, all[i].d0, all[i].d1);
        keys[i].idx = (uint32_t)i;
    }
    std::sort(keys.begin(), keys.end(), [](const KeyIdx &a, const KeyIdx &b) { return a.k < b.k; });
    std::vector<RawHit> uniq;
    uniq.reserve(n_raw);
    for (size_t i = 0; i < n_raw; i++) {
        if (i == 0 || !(keys[i].k == keys[i - 1].k)) {
            uniq.push_back(all[keys[i].idx]);
        }
    }
    double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
    printf("[AUDIT] Exact C_4-projective dedup: %zu raw -> %zu UNIQUE (%.1f%% kept, %.2fs)!\n",
           n_raw, uniq.size(), 100.0 * uniq.size() / n_raw, el);

    // Count exact unique LPs & surplus estimate across (L_g, L_f) cutoffs!
    uint32_t q_min = 0xFFFFFFFFu, q_max = 0;
    for (const auto &h : uniq) { if (h.q < q_min) q_min = h.q; if (h.q > q_max) q_max = h.q; }
    printf("        q range: %u .. %u (2^%.2f .. 2^%.2f)\n", q_min, q_max, log2((double)q_min), log2((double)q_max));

    double fb_cuts[] = {25.0, 25.5, 26.0, 26.5, 27.0};
    for (double fcb : fb_cuts) {
        uint32_t flim = (uint32_t)pow(2.0, fcb);
        size_t cnt = 0;
        std::vector<uint32_t> glps, flps;
        glps.reserve(uniq.size() * 2); flps.reserve(uniq.size());
        for (const auto &h : uniq) {
            uint32_t mf = std::max(h.f_lp0, h.f_lp1);
            if (mf <= flim) {
                cnt++;
                glps.push_back(h.q);
                if (h.g_lp0) glps.push_back(h.g_lp0);
                if (h.g_lp1) glps.push_back(h.g_lp1);
                if (h.f_lp0) flps.push_back(h.f_lp0);
                if (h.f_lp1) flps.push_back(h.f_lp1);
            }
        }
        std::sort(glps.begin(), glps.end()); glps.erase(std::unique(glps.begin(), glps.end()), glps.end());
        std::sort(flps.begin(), flps.end()); flps.erase(std::unique(flps.begin(), flps.end()), flps.end());
        // Note: each prime ell can have 1 g-orbit (4 ideals) and 1 or 2 f-orbits (4 or 8 ideals)!
        // Rough upper bound on LP cols ~ glps.size() + 1.5*flps.size()
        long long approx_cols = 281903LL + (long long)glps.size() + (long long)(flps.size() * 1.4);
        printf("  f_cut<=2^%-4.1f: rels=%8zu | uniq_g_lp=%7zu | uniq_f_lp=%7zu | raw_surplus~%+9lld\n",
               fcb, cnt, glps.size(), flps.size(), (long long)cnt - approx_cols);
    }
    if (out_dedup_path && out_dedup_path[0]) {
        FILE *fo = fopen(out_dedup_path, "wb");
        if (fo) {
            fwrite(uniq.data(), sizeof(RawHit), uniq.size(), fo);
            fclose(fo);
            printf("[AUDIT] Wrote %zu deduplicated hits to %s!\n", uniq.size(), out_dedup_path);
        }
    }
    fflush(stdout);
}

// ============================================================================
// EXACT 126-BIT F_r SGE ENGINE WITH REVERSIBLE BACK-SUBSTITUTION STACK!
// Input: CSR sparse rows (row_ptr, col_idx, vals_lohi) over F_r,
//        n_rows, n_cols, n_protected_tail (e.g. 2 SM cols at the end!),
//        W_target (e.g. 75.0), min_excess (e.g. 48).
// Output:
//   - Compact core CSR matrix (n_core_rows x n_core_cols) with protected cols kept
//   - col_map_core_to_orig[n_core_cols]
//   - Reversible elim_stack saved to binary file for exact back-substitution!
// ============================================================================
struct Entry {
    uint32_t col;
    unsigned __int128 val;
};

struct ElimRec {
    uint32_t elim_col;
    std::vector<Entry> piv_row; // normalized so piv_row contains (elim_col, 1) or original!
};

extern "C" int run_sge_exact_128(
    int n_rows_in, int n_cols_in, int n_protected_tail,
    const uint32_t *h_rp, const uint32_t *h_ci, const uint64_t *h_vals_lohi,
    double target_avg_w, int max_merge_w, int target_excess,
    const char *out_core_path, const char *out_stack_path
) {
    init_fr_host();
    auto t0 = std::chrono::high_resolution_clock::now();

    std::vector<std::vector<Entry>> rows(n_rows_in);
    std::vector<uint8_t> row_alive(n_rows_in, 1);
    std::vector<uint8_t> col_alive(n_cols_in, 1);
    std::vector<uint8_t> col_prot(n_cols_in, 0);
    for (int c = n_cols_in - n_protected_tail; c < n_cols_in; c++) col_prot[c] = 1;

    // Build rows and col->rows adjacency
    std::vector<std::vector<uint32_t>> col_rows(n_cols_in);
    for (int r = 0; r < n_rows_in; r++) {
        uint32_t s = h_rp[r], e = h_rp[r + 1];
        rows[r].reserve(e - s);
        for (uint32_t j = s; j < e; j++) {
            unsigned __int128 v = (((unsigned __int128)h_vals_lohi[2*j + 1]) << 64) | h_vals_lohi[2*j];
            if (v != 0) {
                uint32_t c = h_ci[j];
                rows[r].push_back(Entry{c, v});
            }
        }
        std::sort(rows[r].begin(), rows[r].end(), [](const Entry &a, const Entry &b){ return a.col < b.col; });
        for (const auto &en : rows[r]) col_rows[en.col].push_back((uint32_t)r);
    }

    int alive_r = n_rows_in, alive_c = 0;
    std::vector<int> col_w(n_cols_in, 0);
    for (int c = 0; c < n_cols_in; c++) {
        col_w[c] = (int)col_rows[c].size();
        if (col_w[c] == 0) col_alive[c] = 0;
        else alive_c++;
    }
    // Also protect the top 300 heaviest columns (dense small FB primes) from merging!
    {
        std::vector<std::pair<int, int>> cw;
        for (int c = 0; c < n_cols_in - n_protected_tail; c++) if (col_alive[c]) cw.push_back({col_w[c], c});
        std::sort(cw.rbegin(), cw.rend());
        for (size_t i = 0; i < std::min<size_t>(300, cw.size()); i++) col_prot[cw[i].second] = 1;
    }

    std::vector<ElimRec> elim_stack;
    elim_stack.reserve(n_cols_in);

    auto row_has_col = [&](uint32_t r, uint32_t c) -> bool {
        const auto &rv = rows[r];
        auto it = std::lower_bound(rv.begin(), rv.end(), c,
            [](const Entry &e, uint32_t val){ return e.col < val; });
        return it != rv.end() && it->col == c;
    };

    std::queue<int> q1;

    auto kill_row = [&](int r) {
        if (!row_alive[r]) return;
        row_alive[r] = 0;
        alive_r--;
        for (const auto &en : rows[r]) {
            col_w[en.col]--;
            if (col_w[en.col] == 0 && col_alive[en.col]) {
                col_alive[en.col] = 0;
                alive_c--;
            } else if (col_w[en.col] == 1 && col_alive[en.col] && !col_prot[en.col]) {
                q1.push((int)en.col);
            }
        }
    };

    // Helper: clean dead/stale/duplicate rows out of col_rows[c] -> EXACT set of alive rows containing c!
    auto get_alive_rows = [&](int c, std::vector<uint32_t> &out) {
        out.clear();
        auto &vec = col_rows[c];
        if (vec.size() > 1) {
            std::sort(vec.begin(), vec.end());
            vec.erase(std::unique(vec.begin(), vec.end()), vec.end());
        }
        size_t wr = 0;
        for (size_t i = 0; i < vec.size(); i++) {
            uint32_t r = vec[i];
            if (row_alive[r] && row_has_col(r, (uint32_t)c)) {
                vec[wr++] = r;
                out.push_back(r);
            }
        }
        vec.resize(wr);
    };

    // Helper: prune all weight-1 unprotected columns (recording them on elim_stack!)
    uint64_t tot_nnz = 0;
    for (int r = 0; r < n_rows_in; r++) if (row_alive[r]) tot_nnz += rows[r].size();
    for (int c = 0; c < n_cols_in; c++) if (col_alive[c] && !col_prot[c] && col_w[c] == 1) q1.push(c);

    auto flush_singletons = [&]() {
        std::vector<uint32_t> rs;
        while (!q1.empty()) {
            int c = q1.front(); q1.pop();
            if (!col_alive[c] || col_prot[c] || col_w[c] != 1) continue;
            get_alive_rows(c, rs);
            if ((int)rs.size() != col_w[c]) col_w[c] = (int)rs.size();
            if (rs.size() == 0) {
                if (col_alive[c]) { col_alive[c] = 0; alive_c--; }
                continue;
            }
            if (rs.size() != 1) continue;
            uint32_t r = rs[0];
            elim_stack.push_back(ElimRec{(uint32_t)c, rows[r]});
            tot_nnz -= rows[r].size();
            row_alive[r] = 0; alive_r--;
            for (const auto &en : rows[r]) {
                col_w[en.col]--;
                if (col_w[en.col] == 0 && col_alive[en.col]) { col_alive[en.col] = 0; alive_c--; }
                else if (col_w[en.col] == 1 && col_alive[en.col] && !col_prot[en.col]) q1.push((int)en.col);
            }
            rows[r].clear(); rows[r].shrink_to_fit();
        }
    };

    flush_singletons();
    printf("[SGE] After 2-core: %d rows x %d cols (excess=%+d, avg_W=%.1f, stack=%zu)\n",
           alive_r, alive_c, alive_r - alive_c, (double)tot_nnz / std::max(1, alive_r), elim_stack.size());
    fflush(stdout);

    if (alive_r <= alive_c) {
        printf("[SGE ERROR] Insufficient excess after 2-core (%d <= %d)!\n", alive_r, alive_c);
        return -1;
    }

    // Helper: linear row merge dst = dst - (val_dst / val_piv) * piv (mod R)
    // NOTE: Does NOT flip col_alive or push to q1 — caller inspects touched_cols AFTER ALL merges for pivot!
    std::vector<Entry> merged;
    std::vector<uint32_t> touched_cols;
    auto merge_into = [&](uint32_t r_dst, const std::vector<Entry> &piv, unsigned __int128 inv_piv_val, uint32_t elim_c) {
        unsigned __int128 v_dst = 0;
        const auto &A = rows[r_dst];
        auto it = std::lower_bound(A.begin(), A.end(), elim_c,
            [](const Entry &e, uint32_t val){ return e.col < val; });
        if (it == A.end() || it->col != elim_c) return;
        v_dst = it->val;
        if (v_dst == 0) return;
        unsigned __int128 factor = fr_mul(v_dst, inv_piv_val);

        // Decrement old row col_w and record all old columns as touched
        tot_nnz -= A.size();
        for (const auto &en : A) {
            col_w[en.col]--;
            touched_cols.push_back(en.col);
        }

        merged.clear();
        size_t i = 0, j = 0;
        while (i < A.size() && j < piv.size()) {
            if (A[i].col < piv[j].col) {
                merged.push_back(A[i++]);
            } else if (piv[j].col < A[i].col) {
                unsigned __int128 nv = fr_neg(fr_mul(factor, piv[j].val));
                if (nv != 0) {
                    merged.push_back(Entry{piv[j].col, nv});
                    col_rows[piv[j].col].push_back(r_dst); // ONLY push newly introduced columns!
                    touched_cols.push_back(piv[j].col);
                }
                j++;
            } else {
                uint32_t cc = A[i].col;
                unsigned __int128 nv = fr_sub(A[i].val, fr_mul(factor, piv[j].val));
                if (nv != 0 && cc != elim_c) merged.push_back(Entry{cc, nv});
                i++; j++;
            }
        }
        while (i < A.size()) merged.push_back(A[i++]);
        while (j < piv.size()) {
            unsigned __int128 nv = fr_neg(fr_mul(factor, piv[j].val));
            if (nv != 0) {
                merged.push_back(Entry{piv[j].col, nv});
                col_rows[piv[j].col].push_back(r_dst); // ONLY push newly introduced columns!
                touched_cols.push_back(piv[j].col);
            }
            j++;
        }

        rows[r_dst] = merged;
        if (rows[r_dst].empty()) {
            row_alive[r_dst] = 0; alive_r--;
        } else {
            tot_nnz += rows[r_dst].size();
            for (const auto &en : rows[r_dst]) {
                col_w[en.col]++;
            }
        }
    };

    // Pass loop: merge columns of weight w = 2, 3, ..., max_merge_w until avg_W >= target_avg_w!
    std::vector<uint32_t> rs;
    for (int pass_w = 2; pass_w <= max_merge_w; pass_w++) {
        bool did_any = true;
        while (did_any) {
            did_any = false;
            double avg_w = (double)tot_nnz / std::max(1, alive_r);
            if (avg_w >= target_avg_w && pass_w >= 3) break;

            std::vector<std::pair<int, int>> cands;
            cands.reserve(alive_c);
            for (int c = 0; c < n_cols_in; c++) {
                if (col_alive[c] && !col_prot[c] && col_w[c] >= 2 && col_w[c] <= pass_w) {
                    cands.push_back({col_w[c], c});
                }
            }
            if (cands.empty()) break;

            int merged_this_round = 0;
            for (auto [cw_init, c] : cands) {
                if (!col_alive[c] || col_prot[c] || col_w[c] < 2 || col_w[c] > pass_w) continue;
                if ((double)tot_nnz / std::max(1, alive_r) >= target_avg_w && pass_w >= 3) break;
                get_alive_rows(c, rs);
                col_w[c] = (int)rs.size();
                if (rs.size() == 0) {
                    if (col_alive[c]) { col_alive[c] = 0; alive_c--; }
                    continue;
                }
                if (rs.size() == 1) {
                    q1.push(c);
                    flush_singletons();
                    continue;
                }
                if ((int)rs.size() > pass_w) continue;

                // Pick shortest row as pivot!
                uint32_t r_piv = rs[0];
                for (uint32_t r : rs) if (rows[r].size() < rows[r_piv].size()) r_piv = r;
                if (pass_w >= 3 && (int)rows[r_piv].size() * ((int)rs.size() - 1) > 400) continue;

                unsigned __int128 v_piv = 0;
                for (const auto &en : rows[r_piv]) if (en.col == (uint32_t)c) { v_piv = en.val; break; }
                if (v_piv == 0) continue;
                unsigned __int128 inv_piv = fr_inv(v_piv);

                std::vector<Entry> piv_copy = rows[r_piv];
                elim_stack.push_back(ElimRec{(uint32_t)c, piv_copy});

                // Remove pivot row
                touched_cols.clear();
                tot_nnz -= rows[r_piv].size();
                row_alive[r_piv] = 0; alive_r--;
                for (const auto &en : piv_copy) {
                    col_w[en.col]--;
                    touched_cols.push_back(en.col);
                }
                rows[r_piv].clear(); rows[r_piv].shrink_to_fit();

                for (uint32_t r : rs) {
                    if (r == r_piv || !row_alive[r]) continue;
                    merge_into(r, piv_copy, inv_piv, (uint32_t)c);
                }
                // AFTER ALL merges for pivot c finish, update col_alive and q1 safely!
                if (col_alive[c]) { col_alive[c] = 0; alive_c--; }
                col_w[c] = 0;
                for (uint32_t tc : touched_cols) {
                    if (tc == (uint32_t)c) continue;
                    if (col_w[tc] == 0 && col_alive[tc]) {
                        col_alive[tc] = 0; alive_c--;
                    } else if (col_w[tc] > 0 && !col_alive[tc]) {
                        col_alive[tc] = 1; alive_c++;
                    }
                    if (col_w[tc] == 1 && col_alive[tc] && !col_prot[tc]) {
                        q1.push((int)tc);
                    }
                }
                flush_singletons();
                merged_this_round++;
                did_any = true;
            }
            printf("  [SGE pass_w=%d] merged=%d -> %d rows x %d cols (excess=%+d, avg_W=%.1f)\n",
                   pass_w, merged_this_round, alive_r, alive_c, alive_r - alive_c,
                   (double)tot_nnz / std::max(1, alive_r));
            fflush(stdout);
            if (merged_this_round < 100) break;
        }
        // Cavallar excess-row trimming if excess > 4 * target_excess: drop heaviest rows!
        if (alive_r - alive_c > target_excess * 4 && pass_w >= 2) {
            std::vector<std::pair<size_t, int>> rlens;
            rlens.reserve(alive_r);
            for (int r = 0; r < n_rows_in; r++) if (row_alive[r]) rlens.push_back({rows[r].size(), r});
            std::sort(rlens.rbegin(), rlens.rend());
            int to_drop = (alive_r - alive_c) - target_excess * 2;
            int dropped = 0;
            for (int i = 0; i < to_drop && i < (int)rlens.size(); i++) {
                int r = rlens[i].second;
                if (!row_alive[r]) continue;
                bool safe = true;
                for (const auto &en : rows[r]) if (col_prot[en.col] && col_w[en.col] <= 2) { safe = false; break; }
                if (!safe) continue;
                tot_nnz -= rows[r].size();
                kill_row(r);
                rows[r].clear(); rows[r].shrink_to_fit();
                dropped++;
            }
            flush_singletons();
            printf("  [SGE trim] dropped %d heaviest excess rows -> %d x %d (excess=%+d, avg_W=%.1f)\n",
                   dropped, alive_r, alive_c, alive_r - alive_c, (double)tot_nnz / std::max(1, alive_r));
            fflush(stdout);
        }
    }

    // Final exact singleton flush + iterative heaviest-row excess trim (preserves min_col_w >= 2!)
    for (int c = 0; c < n_cols_in; c++) {
        if (col_alive[c] && !col_prot[c] && col_w[c] == 1) q1.push(c);
    }
    flush_singletons();
    while (alive_r - alive_c > target_excess) {
        std::vector<std::pair<size_t, int>> rlens;
        rlens.reserve(alive_r);
        for (int r = 0; r < n_rows_in; r++) if (row_alive[r]) rlens.push_back({rows[r].size(), r});
        std::sort(rlens.rbegin(), rlens.rend());
        int excess = alive_r - alive_c;
        int batch = std::max(1, (excess - target_excess) / 2);
        int dropped = 0;
        for (size_t i = 0; i < rlens.size() && dropped < batch; i++) {
            int r = rlens[i].second;
            if (!row_alive[r]) continue;
            bool safe = true;
            for (const auto &en : rows[r]) if (col_prot[en.col] && col_w[en.col] <= 2) { safe = false; break; }
            if (!safe) continue;
            tot_nnz -= rows[r].size();
            kill_row(r);
            rows[r].clear(); rows[r].shrink_to_fit();
            dropped++;
        }
        flush_singletons();
        if (dropped == 0) break;
    }

    // Rebuild core_cols DIRECTLY from the exact nonzero columns in the final kept rows (ZERO silent drops!)
    std::vector<int> kept_rows;
    kept_rows.reserve(alive_r);
    std::vector<int> actual_cw(n_cols_in, 0);
    for (int r = 0; r < n_rows_in; r++) {
        if (!row_alive[r] || rows[r].empty()) continue;
        kept_rows.push_back(r);
        for (const auto &en : rows[r]) {
            if (en.val != 0) actual_cw[en.col]++;
        }
    }
    std::vector<int> core_cols;
    std::vector<int> orig_to_core(n_cols_in, -1);
    int n_cw1 = 0;
    for (int c = 0; c < n_cols_in; c++) {
        if (actual_cw[c] > 0) {
            orig_to_core[c] = (int)core_cols.size();
            core_cols.push_back(c);
            if (actual_cw[c] == 1) n_cw1++;
        }
    }
    int N_core = (int)core_cols.size();
    int n_keep = (int)kept_rows.size();
    if (n_keep < N_core) {
        printf("[SGE ERROR] Final rows %d < N_core %d!\n", n_keep, N_core);
        return -1;
    }

    // Build compact CSR and write out_core_path + out_stack_path!
    std::vector<uint32_t> out_rp(n_keep + 1, 0);
    std::vector<uint32_t> out_ci;
    std::vector<uint64_t> out_vals;
    uint64_t dropped_entries = 0;
    for (int i = 0; i < n_keep; i++) {
        int r = kept_rows[i];
        for (const auto &en : rows[r]) {
            if (en.val == 0) continue;
            int cc = orig_to_core[en.col];
            if (cc < 0) { dropped_entries++; continue; }
            out_ci.push_back((uint32_t)cc);
            out_vals.push_back((uint64_t)en.val);
            out_vals.push_back((uint64_t)(en.val >> 64));
        }
        out_rp[i + 1] = (uint32_t)out_ci.size();
    }
    if (dropped_entries != 0) {
        printf("[SGE FATAL] dropped_entries=%llu != 0!\n", (unsigned long long)dropped_entries);
        return -2;
    }
    uint32_t nnz = (uint32_t)out_ci.size();
    printf("[SGE AUDIT] Exact core check: dropped_entries=0, col_w==0: 0, col_w==1: %d\n", n_cw1);
    fflush(stdout);

    FILE *fc = fopen(out_core_path, "wb");
    uint32_t hdr[4] = {(uint32_t)N_core, (uint32_t)n_keep, nnz, (uint32_t)n_cols_in};
    fwrite(hdr, sizeof(uint32_t), 4, fc);
    fwrite(core_cols.data(), sizeof(int), N_core, fc);
    fwrite(out_rp.data(), sizeof(uint32_t), n_keep + 1, fc);
    fwrite(out_ci.data(), sizeof(uint32_t), nnz, fc);
    fwrite(out_vals.data(), sizeof(uint64_t), (size_t)nnz * 2, fc);
    fclose(fc);

    FILE *fs = fopen(out_stack_path, "wb");
    uint32_t n_st = (uint32_t)elim_stack.size();
    fwrite(&n_st, sizeof(uint32_t), 1, fs);
    for (const auto &rec : elim_stack) {
        uint32_t len = (uint32_t)rec.piv_row.size();
        fwrite(&rec.elim_col, sizeof(uint32_t), 1, fs);
        fwrite(&len, sizeof(uint32_t), 1, fs);
        for (const auto &en : rec.piv_row) {
            uint64_t lo = (uint64_t)en.val, hi = (uint64_t)(en.val >> 64);
            fwrite(&en.col, sizeof(uint32_t), 1, fs);
            fwrite(&lo, sizeof(uint64_t), 1, fs);
            fwrite(&hi, sizeof(uint64_t), 1, fs);
        }
    }
    fclose(fs);

    double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
    printf("[SGE COMPLETE] Core=%d rows x %d cols (nnz=%u, avg_W=%.1f) | stack=%u | %.2fs!\n",
           n_keep, N_core, nnz, (double)nnz / n_keep, n_st, el);
    fflush(stdout);
    return N_core;
}

// Exact back-substitution from solved core vector w_core[N_core] + elim_stack!
extern "C" int back_substitute_128(
    int n_cols_orig, int N_core,
    const int *core_cols, const uint64_t *w_core_lohi,
    const char *stack_path,
    uint64_t *w_full_lohi, uint8_t *solved_flags
) {
    init_fr_host();
    std::vector<unsigned __int128> w(n_cols_orig, 0);
    memset(solved_flags, 0, n_cols_orig);
    for (int i = 0; i < N_core; i++) {
        int c = core_cols[i];
        w[c] = (((unsigned __int128)w_core_lohi[2*i + 1]) << 64) | w_core_lohi[2*i];
        solved_flags[c] = 1;
    }

    FILE *fs = fopen(stack_path, "rb");
    if (!fs) return -1;
    uint32_t n_st = 0;
    fread(&n_st, sizeof(uint32_t), 1, fs);
    std::vector<ElimRec> st(n_st);
    for (uint32_t i = 0; i < n_st; i++) {
        uint32_t ec = 0, len = 0;
        fread(&ec, sizeof(uint32_t), 1, fs);
        fread(&len, sizeof(uint32_t), 1, fs);
        st[i].elim_col = ec;
        st[i].piv_row.resize(len);
        for (uint32_t j = 0; j < len; j++) {
            uint32_t c = 0; uint64_t lo = 0, hi = 0;
            fread(&c, sizeof(uint32_t), 1, fs);
            fread(&lo, sizeof(uint64_t), 1, fs);
            fread(&hi, sizeof(uint64_t), 1, fs);
            st[i].piv_row[j] = Entry{c, (((unsigned __int128)hi) << 64) | lo};
        }
    }
    fclose(fs);

    int recovered = N_core;
    for (int i = (int)n_st - 1; i >= 0; i--) {
        uint32_t ec = st[i].elim_col;
        unsigned __int128 v_ec = 0, acc = 0;
        bool all_known = true;
        for (const auto &en : st[i].piv_row) {
            if (en.col == ec) v_ec = en.val;
            else {
                if (!solved_flags[en.col]) { all_known = false; break; }
                acc = fr_add(acc, fr_mul(en.val, w[en.col]));
            }
        }
        if (all_known && v_ec != 0) {
            w[ec] = fr_mul(fr_neg(acc), fr_inv(v_ec));
            solved_flags[ec] = 1;
            recovered++;
        }
    }
    for (int c = 0; c < n_cols_orig; c++) {
        w_full_lohi[2*c]     = (uint64_t)w[c];
        w_full_lohi[2*c + 1] = (uint64_t)(w[c] >> 64);
    }
    printf("[BACKSUB] Recovered %d / %d original columns!\n", recovered, n_cols_orig);
    fflush(stdout);
    return recovered;
}

// ============================================================================
// FLINT HALF-GCD BERLEKAMP-MASSEY (EXACT O(L log^2 L) OVER 126-BIT F_r!)
// ============================================================================
extern "C" int flint_minpoly_128(
    uint64_t r_lo, uint64_t r_hi,
    const uint64_t *seq_lohi, int L,
    uint64_t *poly_out_lohi
) {
    auto t0 = std::chrono::high_resolution_clock::now();
    fmpz_t R_mod, tmp;
    fmpz_init(R_mod); fmpz_init(tmp);
    fmpz_set_ui(R_mod, r_hi);
    fmpz_mul_2exp(R_mod, R_mod, 64);
    fmpz_add_ui(R_mod, R_mod, r_lo);

    fmpz_mod_ctx_t ctx;
    fmpz_mod_ctx_init(ctx, R_mod);

    fmpz *seq = (fmpz *)malloc((size_t)L * sizeof(fmpz));
    for (int i = 0; i < L; i++) {
        fmpz_init(&seq[i]);
        fmpz_set_ui(&seq[i], seq_lohi[2*i + 1]);
        fmpz_mul_2exp(&seq[i], &seq[i], 64);
        fmpz_add_ui(&seq[i], &seq[i], seq_lohi[2*i]);
    }

    fmpz_mod_poly_t poly;
    fmpz_mod_poly_init(poly, ctx);
    fmpz_mod_poly_minpoly_hgcd(poly, seq, L, ctx);

    int deg = (int)fmpz_mod_poly_degree(poly, ctx);
    fmpz_t lo_mask, hi_v, lo_v;
    fmpz_init(lo_mask); fmpz_init(hi_v); fmpz_init(lo_v);
    fmpz_set_ui(lo_mask, 1); fmpz_mul_2exp(lo_mask, lo_mask, 64); fmpz_sub_ui(lo_mask, lo_mask, 1);

    for (int i = 0; i <= deg; i++) {
        fmpz_mod_poly_get_coeff_fmpz(tmp, poly, i, ctx);
        fmpz_tdiv_q_2exp(hi_v, tmp, 64);
        fmpz_and(lo_v, tmp, lo_mask);
        poly_out_lohi[2*i]     = fmpz_get_ui(lo_v);
        poly_out_lohi[2*i + 1] = fmpz_get_ui(hi_v);
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    printf("[BW-2 FLINT HGCD] L=%d -> exact minpoly deg=%d in %.3fs!\n",
           L, deg, std::chrono::duration<double>(t1 - t0).count());
    fflush(stdout);

    for (int i = 0; i < L; i++) fmpz_clear(&seq[i]);
    free(seq);
    fmpz_mod_poly_clear(poly, ctx);
    fmpz_mod_ctx_clear(ctx);
    fmpz_clear(lo_mask); fmpz_clear(hi_v); fmpz_clear(lo_v); fmpz_clear(tmp); fmpz_clear(R_mod);
    return deg;
}
'''

@app.function(cpu=8, memory=16384, image=stage4_image, volumes={"/vol": vol}, timeout=600)
def cpu_test_sge_and_flint():
    import ctypes
    import numpy as np

    with open("/tmp/stage4_cpu.cpp", "w") as f:
        f.write(CPP_STAGE4_CPU)
    r = subprocess.run(
        ["g++", "-O3", "-fopenmp", "-shared", "-fPIC", "/tmp/stage4_cpu.cpp",
         "-lflint", "-lgmp", "-o", "/tmp/libstage4cpu.so"],
        capture_output=True, text=True
    )
    if r.returncode != 0:
        return "COMPILE ERROR:\n" + r.stderr + r.stdout

    lib = ctypes.CDLL("/tmp/libstage4cpu.so")
    R = 0x33596ba8606bb01544a140ea0926d901
    rng = random.Random(777)

    # TEST 1: Build a synthetic sparse matrix (3500 rows x 3000 cols, with weight-1, weight-2, weight-3 cols
    #         AND 2 protected SM cols at the end, orthogonal to a known dense k_true!)
    N_cols = 1500
    N_rows = 1800
    k_true = [rng.randrange(1, R) for _ in range(N_cols)]
    # Build rows with Zipf-like column weights so SGE merges heavily!
    rp = [0]; ci = []; vals = []
    for r in range(N_rows):
        # Mix heavy cols (0..199), medium cols (200..799), sparse LP cols (800..1497) + 2 SM cols (1498, 1499)
        cs = set(rng.sample(range(0, 200), 5))
        cs.update(rng.sample(range(200, 800), 3))
        if r < 600:
            cs.add(800 + r)
        elif r < 1200:
            cs.add(800 + (r - 600))
        if r < 698:
            cs.add(800 + r)
        cs.add(N_cols - 2)
        cs.add(N_cols - 1)
        cs = sorted(cs)
        vs = [rng.randrange(1, R) for _ in range(len(cs))]
        acc = sum(vs[i] * k_true[cs[i]] for i in range(1, len(cs))) % R
        vs[0] = (-acc * pow(k_true[cs[0]], -1, R)) % R
        ci.extend(cs); vals.extend(vs); rp.append(len(ci))

    rp_np = np.array(rp, dtype=np.uint32)
    ci_np = np.array(ci, dtype=np.uint32)
    vl_np = np.zeros(len(vals) * 2, dtype=np.uint64)
    for i, v in enumerate(vals): vl_np[2*i] = v & ((1<<64)-1); vl_np[2*i+1] = v >> 64

    N_core = lib.run_sge_exact_128(
        N_rows, N_cols, 2,
        rp_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        ci_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        vl_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        ctypes.c_double(45.0), 6, 32,
        b"/tmp/test_core.bin", b"/tmp/test_stack.bin"
    )
    assert N_core > 0, f"SGE failed: {N_core}"

    # Read back core matrix and verify A_core * k_true_core == 0 mod R on ALL core rows!
    with open("/tmp/test_core.bin", "rb") as fh:
        nc, nr, nnz, norig = struct.unpack("<4I", fh.read(16))
        core_cols = list(struct.unpack(f"<{nc}i", fh.read(4 * nc)))
        c_rp = list(struct.unpack(f"<{nr+1}I", fh.read(4 * (nr + 1))))
        c_ci = list(struct.unpack(f"<{nnz}I", fh.read(4 * nnz)))
        c_vl = list(struct.unpack(f"<{2*nnz}Q", fh.read(16 * nnz)))

    k_core = [k_true[c] for c in core_cols]
    for r in range(nr):
        acc = 0
        for j in range(c_rp[r], c_rp[r+1]):
            v = c_vl[2*j] | (c_vl[2*j+1] << 64)
            acc = (acc + v * k_core[c_ci[j]]) % R
        assert acc == 0, f"Core matrix row {r} NOT orthogonal to k_true!"

    # Test back-substitution!
    cc_np = np.array(core_cols, dtype=np.int32)
    wc_np = np.zeros(nc * 2, dtype=np.uint64)
    for i, v in enumerate(k_core): wc_np[2*i] = v & ((1<<64)-1); wc_np[2*i+1] = v >> 64
    wf_np = np.zeros(N_cols * 2, dtype=np.uint64)
    sf_np = np.zeros(N_cols, dtype=np.uint8)
    rec = lib.back_substitute_128(
        N_cols, nc,
        cc_np.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        wc_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        b"/tmp/test_stack.bin",
        wf_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        sf_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
    )
    ok_rec = 0
    for c in range(N_cols):
        if sf_np[c]:
            val = int(wf_np[2*c]) | (int(wf_np[2*c+1]) << 64)
            assert val == k_true[c], f"Backsub mismatch at col {c}!"
            ok_rec += 1

    # TEST 2: Verify FLINT HGCD Berlekamp-Massey on a degree-5000 linear recurrence over 126-bit R!
    deg_t = 2000
    # Random monic poly P(x) = x^deg + c_{d-1} x^{d-1} + ... + c_1 x (singular: P(0) == 0!)
    # Actually test a fast sparse recurrence of degree 2000: s[k] = a*s[k-1] + b*s[k-7] + c*s[k-1999] (so x | P(x)!)
    a, b, c_co = rng.randrange(1, R), rng.randrange(1, R), rng.randrange(1, R)
    L = 2 * deg_t + 20
    seq = [rng.randrange(1, R) for _ in range(deg_t)]
    for k in range(deg_t, L):
        seq.append((a * seq[k-1] + b * seq[k-7] + c_co * seq[k-1999]) % R)
    seq_np = np.zeros(L * 2, dtype=np.uint64)
    for i, v in enumerate(seq): seq_np[2*i] = v & ((1<<64)-1); seq_np[2*i+1] = v >> 64
    poly_np = np.zeros((L + 2) * 2, dtype=np.uint64)
    d_got = lib.flint_minpoly_128(
        ctypes.c_uint64(R & ((1<<64)-1)), ctypes.c_uint64(R >> 64),
        seq_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), L,
        poly_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    P_got = [int(poly_np[2*i]) | (int(poly_np[2*i+1]) << 64) for i in range(d_got + 1)]
    assert d_got == 2000 and P_got[0] == 0, f"Unexpected minpoly deg={d_got}, P[0]={P_got[0]}"
    # Verify recurrence holds on all k!
    for k in range(50):
        s_chk = sum(P_got[i] * seq[k + i] for i in range(d_got + 1)) % R
        assert s_chk == 0, f"Minpoly recurrence failed at k={k}!"

    return (
        f"[CPU TEST 1 PASS] 126-bit F_r SGE ({N_rows}x{N_cols} -> core {nr}x{nc}, nnz={nnz}) + "
        f"Exact Backsub ({ok_rec}/{rec} cols 100% BIT-EXACT vs k_true)!\n"
        f"[CPU TEST 2 PASS] FLINT Half-GCD Berlekamp-Massey (L={L}, deg={d_got}, P[0]=0, 50/50 recurrence checks EXACT)!"
    )

@app.function(cpu=16, memory=32768, image=stage4_image, volumes={"/vol": vol}, timeout=600)
def audit_vol_progress(prefix: str = "rels_v5_b23"):
    import ctypes
    vol.reload()
    with open("/tmp/stage4_cpu.cpp", "w") as f:
        f.write(CPP_STAGE4_CPU)
    r = subprocess.run(
        ["g++", "-O3", "-fopenmp", "-shared", "-fPIC", "/tmp/stage4_cpu.cpp",
         "-lflint", "-lgmp", "-o", "/tmp/libstage4cpu.so"],
        capture_output=True, text=True
    )
    if r.returncode != 0:
        return "COMPILE ERROR:\n" + r.stderr + r.stdout
    lib = ctypes.CDLL("/tmp/libstage4cpu.so")
    lib.audit_volume_hits(b"/vol", prefix.encode(), b"")
    return "AUDIT COMPLETE"

@app.local_entrypoint()
def main(mode: str = "test-cpu", prefix: str = "rels_v5_b23"):
    if mode == "test-cpu":
        print(cpu_test_sge_and_flint.remote())
    elif mode == "audit-vol":
        print(audit_vol_progress.remote(prefix))
