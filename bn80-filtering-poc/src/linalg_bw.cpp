#include "linalg_bw.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstring>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <thread>
#include <vector>

namespace bn80 {

// ============================================================================
// Square Projected Operator B = D * P * M (N x N) wrapping TG-CSR + k_sm cols
// ============================================================================
struct ProjectedOperator {
    const TgCsrMatrix* A = nullptr;
    const BNParams* bp = nullptr;
    std::vector<int> sm_indices; // indices in [0..3], size k_sm (2 or 4)
    u32 N = 0;                   // A->ncols + k_sm
    u32 R = 0;                   // A->nrows

    // Excess rows (r >= N) fold into 2 random target rows in [0..N-1] with random weights in Mont form
    struct FoldEdge {
        u32 src_row;
        u32 dst0;
        u32 dst1;
        u128 w0_m;
        u128 w1_m;
    };
    std::vector<FoldEdge> folds;
    std::vector<u128> diag_m; // random non-zero diagonal D in Mont form, size N
    bool fast_omega_mul = false;
    int nthreads = 1;

    // Scratch buffer for full rectangular y_rect = M * X (size R * max_n)
    mutable std::vector<u128> y_rect;

    void init(const TgCsrMatrix& mat, const BNParams& params, const std::vector<int>& sm_idx, u64 seed, int thr) {
        A = &mat;
        bp = &params;
        sm_indices = sm_idx;
        R = mat.nrows;
        N = mat.ncols + static_cast<u32>(sm_idx.size());
        if (R < N) {
            throw std::runtime_error("ProjectedOperator requires nrows >= ncols + k_sm!");
        }
        nthreads = std::max(1, thr);
        fast_omega_mul = (bit_length_u128(bp->r) + bit_length_u128(bp->omega12) < 126);

        const Mont128& mr = bp->mont_r;
        std::mt19937_64 rng(seed);
        auto rand_nz = [&]() -> u128 {
            u128 v = ((static_cast<u128>(rng()) << 64) | rng()) % bp->r;
            if (v == 0) v = 1;
            return mr.to_mont(v);
        };

        diag_m.resize(N);
        for (u32 i = 0; i < N; ++i) diag_m[i] = rand_nz();

        folds.clear();
        if (R > N) {
            folds.reserve(R - N);
            for (u32 r = N; r < R; ++r) {
                u32 d0 = static_cast<u32>(rng() % N);
                u32 d1 = static_cast<u32>(rng() % N);
                folds.push_back({r, d0, d1, rand_nz(), rand_nz()});
            }
        }
    }

    // Apply rectangular M * X -> Y_rect (X: N x blk, Y_rect: R x blk, standard [0, r) values)
    void apply_M(const u128* X, u128* Y_out, int blk) const {
        const Mont128& mr = bp->mont_r;
        const u128 r_mod = bp->r;
        const u128 w12 = bp->omega12;
        const u32 ncols = A->ncols;
        const u32* row_ptr = A->row_ptr.data();
        const u32* col_idx = A->col_idx.data();
        const size_t k_sm = sm_indices.size();

        auto worker = [&](u32 r_beg, u32 r_end) {
            u128 B[12][16];
            u128 S[6][16];
            for (u32 row = r_beg; row < r_end; ++row) {
                for (int b = 0; b < 12; ++b) {
                    for (int j = 0; j < blk; ++j) B[b][j] = 0;
                    const u32 p0 = row_ptr[static_cast<size_t>(row) * 12 + b];
                    const u32 p1 = row_ptr[static_cast<size_t>(row) * 12 + b + 1];
                    for (u32 p = p0; p < p1; ++p) {
                        const u128* xv = &X[static_cast<size_t>(col_idx[p]) * blk];
                        for (int j = 0; j < blk; ++j) B[b][j] += xv[j];
                    }
                    for (int j = 0; j < blk; ++j) B[b][j] %= r_mod;
                }
                for (int b = 0; b < 6; ++b) {
                    for (int j = 0; j < blk; ++j) {
                        S[b][j] = mr.sub_raw(B[b][j], B[b + 6][j]);
                    }
                }
                u128* yv = &Y_out[static_cast<size_t>(row) * blk];
                for (int j = 0; j < blk; ++j) {
                    u128 a0 = mr.sub_raw(S[0][j], S[4][j]);
                    u128 a1 = mr.sub_raw(S[1][j], S[5][j]);
                    u128 a2 = mr.add_raw(S[2][j], S[4][j]);
                    u128 a3 = mr.add_raw(S[3][j], S[5][j]);
                    u128 acc;
                    if (fast_omega_mul) {
                        acc = (a3 * w12 + a2) % r_mod;
                        acc = (acc * w12 + a1) % r_mod;
                        acc = (acc * w12 + a0) % r_mod;
                    } else {
                        u128 wm = mr.to_mont(w12);
                        acc = mr.to_mont(a3);
                        acc = mr.add_raw(mr.mul_mont(acc, wm), mr.to_mont(a2));
                        acc = mr.add_raw(mr.mul_mont(acc, wm), mr.to_mont(a1));
                        acc = mr.add_raw(mr.mul_mont(acc, wm), mr.to_mont(a0));
                        acc = mr.from_mont(acc);
                    }
                    // Add dense SM columns
                    for (size_t s = 0; s < k_sm; ++s) {
                        u128 smv = A->sm_cols[row][static_cast<size_t>(sm_indices[s])];
                        if (smv != 0) {
                            u128 xs = X[static_cast<size_t>(ncols + s) * blk + j];
                            if (xs != 0) acc = mr.add_raw(acc, mr.mul_std(smv, xs));
                        }
                    }
                    yv[j] = acc;
                }
            }
        };

        if (nthreads <= 1 || R < 512) {
            worker(0, R);
        } else {
            std::vector<std::thread> pool;
            u32 chunk = (R + static_cast<u32>(nthreads) - 1) / static_cast<u32>(nthreads);
            for (int t = 0; t < nthreads; ++t) {
                u32 b = static_cast<u32>(t) * chunk;
                u32 e = std::min(R, b + chunk);
                if (b < e) pool.emplace_back(worker, b, e);
            }
            for (auto& th : pool) th.join();
        }
    }

    // Apply square B * X = D * P * M * X -> Y (X: N x blk, Y: N x blk, standard [0, r))
    void apply_B(const u128* X, u128* Y, int blk) const {
        if (y_rect.size() < static_cast<size_t>(R) * blk) {
            y_rect.resize(static_cast<size_t>(R) * blk);
        }
        apply_M(X, y_rect.data(), blk);

        const Mont128& mr = bp->mont_r;
        std::memcpy(Y, y_rect.data(), static_cast<size_t>(N) * blk * sizeof(u128));

        // Fold excess rows [N..R-1] into [0..N-1]
        for (const auto& f : folds) {
            const u128* sr = &y_rect[static_cast<size_t>(f.src_row) * blk];
            u128* d0 = &Y[static_cast<size_t>(f.dst0) * blk];
            u128* d1 = &Y[static_cast<size_t>(f.dst1) * blk];
            for (int j = 0; j < blk; ++j) {
                if (sr[j] != 0) {
                    u128 sm = mr.to_mont(sr[j]);
                    d0[j] = mr.add_raw(d0[j], mr.from_mont(mr.mul_mont(sm, f.w0_m)));
                    d1[j] = mr.add_raw(d1[j], mr.from_mont(mr.mul_mont(sm, f.w1_m)));
                }
            }
        }

        // Left-multiply by random diagonal D
        for (u32 i = 0; i < N; ++i) {
            u128 dm = diag_m[i];
            u128* yv = &Y[static_cast<size_t>(i) * blk];
            for (int j = 0; j < blk; ++j) {
                if (yv[j] != 0) {
                    yv[j] = mr.from_mont(mr.mul_mont(mr.to_mont(yv[j]), dm));
                }
            }
        }
    }

    // Verify exact rectangular M * v == 0 (mod r)
    bool verify_M_zero(const std::vector<u128>& v) const {
        std::vector<u128> y(R, 0);
        apply_M(v.data(), y.data(), 1);
        for (u32 i = 0; i < R; ++i) {
            if (y[i] != 0) return false;
        }
        return true;
    }
};

// ============================================================================
// Exact Beckermann-Labahn Matrix Order-Basis (Block Berlekamp-Massey) mod r
// Finds minimal-degree G(lam) of size n x (m+n) with [A(lam)*G(lam)]_{lam^k} = 0
// for all deg(G_j) <= k < L. All arithmetic in Mont128!
// ============================================================================
struct PolyCol {
    int delta = 0;
    // U[t][r] (size <= delta, r in 0..m-1), G[t][c] (size <= delta+1, c in 0..n-1)
    std::vector<std::array<u128, 16>> U;
    std::vector<std::array<u128, 8>>  G;
};

static std::vector<PolyCol> solve_matrix_berlekamp_massey(
    const std::vector<std::vector<u128>>& seq_m, // seq_m[k][r*n + c] in Mont128
    int m, int n, const Mont128& mr, int nthreads
) {
    const int L = static_cast<int>(seq_m.size());
    const int K = m + n;

    std::vector<PolyCol> cols(static_cast<size_t>(K));
    for (int j = 0; j < m; ++j) {
        cols[j].delta = 1;
        cols[j].U.resize(1);
        cols[j].U[0].fill(0);
        cols[j].U[0][j] = mr.r_mod;
    }
    for (int c = 0; c < n; ++c) {
        cols[m + c].delta = 0;
        cols[m + c].G.resize(1);
        cols[m + c].G[0].fill(0);
        cols[m + c].G[0][c] = mr.r_mod;
    }

    // Discrepancy matrix Delta[r][j] (m x K) in Mont128
    std::array<std::array<u128, 24>, 16> Delta{};

    auto compute_col_delta = [&](int j, int k) {
        const auto& col = cols[j];
        const int g_lim = std::min(k, static_cast<int>(col.G.size()) - 1);
        for (int r = 0; r < m; ++r) {
            u128 acc = (k < static_cast<int>(col.U.size())) ? col.U[k][r] : 0;
            u128 sum = 0;
            for (int t = 0; t <= g_lim; ++t) {
                const u128* a_row = &seq_m[static_cast<size_t>(k - t)][static_cast<size_t>(r * n)];
                const auto& gt = col.G[t];
                for (int c = 0; c < n; ++c) {
                    if (gt[c] != 0 && a_row[c] != 0) {
                        sum = mr.add_raw(sum, mr.mul_mont(a_row[c], gt[c]));
                    }
                }
            }
            Delta[r][j] = mr.sub_raw(acc, sum);
        }
    };

    for (int k = 0; k < L; ++k) {
        if (nthreads > 1 && k >= 128) {
            int used_t = std::min(nthreads, K);
            std::vector<std::thread> pool;
            int chunk = (K + used_t - 1) / used_t;
            for (int t = 0; t < used_t; ++t) {
                int j0 = t * chunk;
                int j1 = std::min(K, j0 + chunk);
                if (j0 < j1) {
                    pool.emplace_back([&, j0, j1, k]() {
                        for (int j = j0; j < j1; ++j) compute_col_delta(j, k);
                    });
                }
            }
            for (auto& th : pool) th.join();
        } else {
            for (int j = 0; j < K; ++j) compute_col_delta(j, k);
        }

        // Row-by-row order-basis update
        for (int r = 0; r < m; ++r) {
            int piv = -1;
            int min_d = 1000000000;
            for (int j = 0; j < K; ++j) {
                if (Delta[r][j] != 0 && cols[j].delta < min_d) {
                    min_d = cols[j].delta;
                    piv = j;
                }
            }
            if (piv == -1) continue;

            u128 inv_p = mr.inv_prime_mont(Delta[r][piv]);
            const auto& piv_col = cols[piv];

            for (int j = 0; j < K; ++j) {
                if (j == piv || Delta[r][j] == 0) continue;
                u128 alpha = mr.mul_mont(Delta[r][j], inv_p);

                // Update Delta[r2][j] -= alpha * Delta[r2][piv] for r2 >= r
                for (int r2 = r; r2 < m; ++r2) {
                    if (Delta[r2][piv] != 0) {
                        Delta[r2][j] = mr.sub_raw(Delta[r2][j], mr.mul_mont(alpha, Delta[r2][piv]));
                    }
                }
                // Update U[j] -= alpha * U[piv]
                if (!piv_col.U.empty()) {
                    if (cols[j].U.size() < piv_col.U.size()) {
                        size_t old = cols[j].U.size();
                        cols[j].U.resize(piv_col.U.size());
                        for (size_t t = old; t < cols[j].U.size(); ++t) cols[j].U[t].fill(0);
                    }
                    for (size_t t = 0; t < piv_col.U.size(); ++t) {
                        for (int rr = 0; rr < m; ++rr) {
                            if (piv_col.U[t][rr] != 0) {
                                cols[j].U[t][rr] = mr.sub_raw(cols[j].U[t][rr], mr.mul_mont(alpha, piv_col.U[t][rr]));
                            }
                        }
                    }
                }
                // Update G[j] -= alpha * G[piv]
                if (!piv_col.G.empty()) {
                    if (cols[j].G.size() < piv_col.G.size()) {
                        size_t old = cols[j].G.size();
                        cols[j].G.resize(piv_col.G.size());
                        for (size_t t = old; t < cols[j].G.size(); ++t) cols[j].G[t].fill(0);
                    }
                    for (size_t t = 0; t < piv_col.G.size(); ++t) {
                        for (int cc = 0; cc < n; ++cc) {
                            if (piv_col.G[t][cc] != 0) {
                                cols[j].G[t][cc] = mr.sub_raw(cols[j].G[t][cc], mr.mul_mont(alpha, piv_col.G[t][cc]));
                            }
                        }
                    }
                }
            }

            // Multiply pivot column by lambda (shift degrees up by 1)
            if (!cols[piv].U.empty()) {
                std::array<u128, 16> z{};
                cols[piv].U.insert(cols[piv].U.begin(), z);
            }
            if (!cols[piv].G.empty()) {
                std::array<u128, 8> z{};
                cols[piv].G.insert(cols[piv].G.begin(), z);
            }
            cols[piv].delta += 1;
            for (int r2 = r; r2 < m; ++r2) Delta[r2][piv] = 0;
        }
    }
    return cols;
}

// ============================================================================
// RREF Basis Maintenance for Extracted Kernel Vectors mod r
// ============================================================================
static void add_to_kernel_basis(
    std::vector<std::vector<u128>>& basis,
    std::vector<u32>& pivot_cols,
    std::vector<u128> cand,
    const Mont128& mr
) {
    const u32 N = static_cast<u32>(cand.size());
    for (size_t bi = 0; bi < basis.size(); ++bi) {
        u32 pc = pivot_cols[bi];
        if (cand[pc] == 0) continue;
        u128 f_m = mr.to_mont(cand[pc]);
        for (u32 i = 0; i < N; ++i) {
            if (basis[bi][i] != 0) {
                u128 sub = mr.from_mont(mr.mul_mont(f_m, mr.to_mont(basis[bi][i])));
                cand[i] = mr.sub_raw(cand[i], sub);
            }
        }
    }
    int new_piv = -1;
    for (u32 i = 0; i < N; ++i) {
        if (cand[i] != 0) { new_piv = static_cast<int>(i); break; }
    }
    if (new_piv == -1) return;
    u128 inv_m = mr.inv_prime_mont(mr.to_mont(cand[static_cast<u32>(new_piv)]));
    for (u32 i = 0; i < N; ++i) {
        if (cand[i] != 0) cand[i] = mr.from_mont(mr.mul_mont(mr.to_mont(cand[i]), inv_m));
    }
    // Back-reduce existing basis vectors at new_piv
    for (size_t bi = 0; bi < basis.size(); ++bi) {
        if (basis[bi][static_cast<u32>(new_piv)] == 0) continue;
        u128 f_m = mr.to_mont(basis[bi][static_cast<u32>(new_piv)]);
        for (u32 i = 0; i < N; ++i) {
            if (cand[i] != 0) {
                u128 sub = mr.from_mont(mr.mul_mont(f_m, mr.to_mont(cand[i])));
                basis[bi][i] = mr.sub_raw(basis[bi][i], sub);
            }
        }
    }
    basis.push_back(std::move(cand));
    pivot_cols.push_back(static_cast<u32>(new_piv));
}

// ============================================================================
// Single Block Wiedemann Pass Returning Exact Right Kernel Basis of M
// ============================================================================
static std::vector<std::vector<u128>> block_wiedemann_nullspace(
    const TgCsrMatrix& mat,
    const BNParams& bp,
    const std::vector<int>& sm_idx,
    int expected_dim,
    int threads,
    u64 base_seed
) {
    const Mont128& mr = bp.mont_r;
    const u32 N = mat.ncols + static_cast<u32>(sm_idx.size());

    // Choose block dimensions (m=8, n=4 for N<=15000; m=16, n=8 for larger)
    const int m = (N > 15000) ? 16 : 8;
    const int n = (N > 15000) ? 8 : 4;
    const int L = static_cast<int>((N + m - 1) / m + (N + n - 1) / n + 24);

    std::vector<std::vector<u128>> basis;
    std::vector<u32> piv_cols;

    for (int attempt = 0; attempt < 3 && static_cast<int>(basis.size()) < expected_dim; ++attempt) {
        u64 seed = base_seed + static_cast<u64>(attempt) * 0x9e3779b97f4a7c15ULL;
        ProjectedOperator op;
        op.init(mat, bp, sm_idx, seed, threads);

        std::mt19937_64 rng(seed ^ 0x123456789abcdef0ULL);
        auto rand_std = [&]() -> u128 {
            return ((static_cast<u128>(rng()) << 64) | rng()) % bp.r;
        };

        // Random left projection X_proj (m x N) stored in Mont form, and initial block Z (N x n)
        std::vector<u128> X_proj_m(static_cast<size_t>(m) * N);
        for (size_t i = 0; i < X_proj_m.size(); ++i) X_proj_m[i] = mr.to_mont(rand_std());

        std::vector<u128> Z(static_cast<size_t>(N) * n);
        for (size_t i = 0; i < Z.size(); ++i) Z[i] = rand_std();

        // Step 1: Generate Krylov sequence a_k = X_proj * B^{k+1} * Z for k = 0 .. L - 1
        std::vector<u128> W(static_cast<size_t>(N) * n);
        std::vector<u128> W_nxt(static_cast<size_t>(N) * n);
        op.apply_B(Z.data(), W.data(), n); // W = Y_0 = B * Z

        std::vector<std::vector<u128>> seq_m(static_cast<size_t>(L), std::vector<u128>(static_cast<size_t>(m * n), 0));
        for (int k = 0; k < L; ++k) {
            // Project a_k = X_proj * W (m x n) in Mont form
            for (int r = 0; r < m; ++r) {
                const u128* xr = &X_proj_m[static_cast<size_t>(r) * N];
                u128 acc[8] = {0, 0, 0, 0, 0, 0, 0, 0};
                for (u32 i = 0; i < N; ++i) {
                    u128 xi = xr[i];
                    const u128* wi = &W[static_cast<size_t>(i) * n];
                    for (int c = 0; c < n; ++c) {
                        if (wi[c] != 0) {
                            acc[c] = mr.add_raw(acc[c], mr.mul_mont(xi, mr.to_mont(wi[c])));
                        }
                    }
                }
                for (int c = 0; c < n; ++c) seq_m[k][static_cast<size_t>(r * n + c)] = acc[c];
            }
            if (k + 1 < L) {
                op.apply_B(W.data(), W_nxt.data(), n);
                W.swap(W_nxt);
            }
        }

        // Step 2: Solve exact Matrix Berlekamp-Massey (Beckermann-Labahn order basis)
        auto pcols = solve_matrix_berlekamp_massey(seq_m, m, n, mr, threads);

        // Pick the n lowest-degree columns as right matrix generators
        std::vector<int> col_ord(static_cast<size_t>(m + n));
        std::iota(col_ord.begin(), col_ord.end(), 0);
        std::sort(col_ord.begin(), col_ord.end(), [&](int a, int b) {
            return pcols[a].delta < pcols[b].delta;
        });

        // Reverse each selected column to forward coefficients f[j][c] = G[delta - j][c], strip trailing zeros
        struct GenPoly {
            int deg = 0;
            int shift_t = 0;
            std::vector<std::array<u128, 8>> f_m; // in Mont form, length deg + 1
        };
        std::vector<GenPoly> gens;
        int max_eval_deg = 0;
        for (int gi = 0; gi < n; ++gi) {
            const auto& pc = pcols[col_ord[gi]];
            if (pc.G.empty() || pc.delta >= L - 4) continue;
            GenPoly gp;
            int d = pc.delta;
            std::vector<std::array<u128, 8>> rev(static_cast<size_t>(d + 1));
            for (int j = 0; j <= d; ++j) {
                int src = d - j;
                if (src < static_cast<int>(pc.G.size())) rev[j] = pc.G[src];
                else rev[j].fill(0);
            }
            // Strip leading (lowest-j) zero vectors f[0], f[1], ...
            int t = 0;
            while (t <= d) {
                bool all_z = true;
                for (int c = 0; c < n; ++c) if (rev[t][c] != 0) { all_z = false; break; }
                if (!all_z) break;
                ++t;
            }
            if (t > d) continue;
            gp.shift_t = t;
            gp.deg = d - t;
            gp.f_m.assign(rev.begin() + t, rev.end());
            max_eval_deg = std::max(max_eval_deg, gp.deg);
            gens.push_back(std::move(gp));
        }

        if (gens.empty()) continue;

        // Step 3: Evaluate u_g = sum_{j=0}^{deg_g} B^j * Z * f_g[j] in ONE single pass!
        const int ng = static_cast<int>(gens.size());
        std::vector<std::vector<u128>> U_vecs(static_cast<size_t>(ng), std::vector<u128>(N, 0));
        W = Z;
        for (int j = 0; j <= max_eval_deg; ++j) {
            for (int g = 0; g < ng; ++g) {
                if (j > gens[g].deg) continue;
                const auto& fj = gens[g].f_m[j];
                bool any_nz = false;
                for (int c = 0; c < n; ++c) if (fj[c] != 0) { any_nz = true; break; }
                if (!any_nz) continue;
                u128* ug = U_vecs[g].data();
                for (u32 i = 0; i < N; ++i) {
                    const u128* wi = &W[static_cast<size_t>(i) * n];
                    u128 sum = 0;
                    for (int c = 0; c < n; ++c) {
                        if (fj[c] != 0 && wi[c] != 0) {
                            sum = mr.add_raw(sum, mr.from_mont(mr.mul_mont(mr.to_mont(wi[c]), fj[c])));
                        }
                    }
                    ug[i] = mr.add_raw(ug[i], sum);
                }
            }
            if (j < max_eval_deg) {
                op.apply_B(W.data(), W_nxt.data(), n);
                W.swap(W_nxt);
            }
        }

        // Extract exact kernel vectors by applying B until B * v == 0 (at most shift_t + 2 times)
        std::vector<u128> cur(N), nxt(N);
        for (int g = 0; g < ng; ++g) {
            cur = U_vecs[g];
            bool nz = false;
            for (u128 x : cur) if (x != 0) { nz = true; break; }
            if (!nz) continue;
            for (int s = 0; s <= gens[g].shift_t + 2; ++s) {
                op.apply_B(cur.data(), nxt.data(), 1);
                bool nxt_zero = true;
                for (u128 x : nxt) if (x != 0) { nxt_zero = false; break; }
                if (nxt_zero) {
                    // Verify directly on FULL rectangular M!
                    if (op.verify_M_zero(cur)) {
                        add_to_kernel_basis(basis, piv_cols, cur, mr);
                    }
                    break;
                }
                cur.swap(nxt);
            }
        }
    }
    return basis;
}

// ============================================================================
// Full Unreduced 2-Core Residual Check: ||A_2core * v_full + SM * x_sm||_inf == 0 mod r
// ============================================================================
static u64 count_2core_residual_errors(
    const FilterOutput& fo,
    const BNParams& bp,
    const std::vector<u128>& v_full,
    const std::array<u128, 4>& x_sm
) {
    const Mont128& mr = bp.mont_r;
    u64 errs = 0;
    for (size_t r = 0; r < fo.rows_2core.size(); ++r) {
        u128 acc = 0;
        for (const auto& e : fo.rows_2core[r].entries) {
            u128 ev = e.val.eval_mod_r(bp.omega12, mr);
            if (ev != 0 && v_full[e.col] != 0) {
                acc = mr.add_raw(acc, mr.mul_std(ev, v_full[e.col]));
            }
        }
        for (int k = 0; k < 4; ++k) {
            if (x_sm[k] != 0 && fo.rows_2core_sm[r][k] != 0) {
                acc = mr.add_raw(acc, mr.mul_std(fo.rows_2core_sm[r][k], x_sm[k]));
            }
        }
        if (acc != 0) ++errs;
    }
    return errs;
}

// ============================================================================
// Main Stage 3 Driver: Dual 4-SM & 2-SM Audit + Back-Substitution
// ============================================================================
LinalgResult run_stage3_linalg_bw(
    const BNParams& bp,
    const FilterOutput& fo,
    int threads,
    bool quiet
) {
    auto t0 = std::chrono::steady_clock::now();
    LinalgResult res;
    const int nthreads = (threads > 0)
        ? threads
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    const Mont128& mr = bp.mont_r;
    const u32 n_core = fo.tgcsr.ncols;

    // ------------------------------------------------------------------------
    // Audit 1: Full Ambient-SM Augmented System
    //   Special48: 4-SM {0,1,2,3} => expected right nullspace dim == 3 (1 DLP + 2 pure-f gauge)
    //   Conj24:    2-SM {0,1}     => expected right nullspace dim == 2 (1 DLP + 1 pure-f gauge)
    // ------------------------------------------------------------------------
    const bool is_conj24 = (bp.poly_mode == PolyMode::Conj24);
    const std::vector<int> full_sm_idx = is_conj24 ? std::vector<int>{0, 1} : std::vector<int>{0, 1, 2, 3};
    const int expected_full_dim = is_conj24 ? 2 : 3;

    auto t_40 = std::chrono::steady_clock::now();
    auto basis_4 = block_wiedemann_nullspace(fo.tgcsr, bp, full_sm_idx, expected_full_dim, nthreads, 0xA11CE404ULL);
    auto t_41 = std::chrono::steady_clock::now();
    res.bw_4sm_sec = std::chrono::duration<double>(t_41 - t_40).count();
    res.dim_4sm = static_cast<int>(basis_4.size());

    // Back-substitute all full-SM basis vectors to full 2-core and separate 1 DLP + pure-f gauge!
    std::vector<std::vector<u128>> full_4(basis_4.size());
    std::vector<std::array<u128, 4>> sm_4(basis_4.size(), {0, 0, 0, 0});
    res.residual_4sm_pass = !basis_4.empty();

    for (size_t i = 0; i < basis_4.size(); ++i) {
        std::vector<u128> xc(basis_4[i].begin(), basis_4[i].begin() + n_core);
        for (size_t k = 0; k < full_sm_idx.size(); ++k) sm_4[i][k] = basis_4[i][n_core + k];
        full_4[i] = back_substitute_sge(fo, bp, xc, sm_4[i]);
        if (count_2core_residual_errors(fo, bp, full_4[i], sm_4[i]) != 0) {
            res.residual_4sm_pass = false;
        }
    }

    // Expose pure-f gauge vectors by eliminating one non-zero g-side coordinate across basis
    int first_g_col = -1;
    int dlp_idx = -1;
    for (size_t c = 0; c < fo.cols_2core_ideals.size() && dlp_idx == -1; ++c) {
        if (fo.cols_2core_ideals[c].side != 0) continue;
        for (size_t i = 0; i < full_4.size(); ++i) {
            if (full_4[i][c] != 0) {
                first_g_col = static_cast<int>(c);
                dlp_idx = static_cast<int>(i);
                break;
            }
        }
    }

    if (dlp_idx >= 0) {
        u128 inv_g = mr.inv_prime_std(full_4[dlp_idx][first_g_col]);
        for (size_t i = 0; i < full_4.size(); ++i) {
            if (static_cast<int>(i) == dlp_idx) continue;
            if (full_4[i][first_g_col] != 0) {
                u128 f = mr.mul_std(full_4[i][first_g_col], inv_g);
                for (size_t c = 0; c < full_4[i].size(); ++c) {
                    full_4[i][c] = mr.sub_raw(full_4[i][c], mr.mul_std(f, full_4[dlp_idx][c]));
                }
                for (int k = 0; k < 4; ++k) {
                    sm_4[i][k] = mr.sub_raw(sm_4[i][k], mr.mul_std(f, sm_4[dlp_idx][k]));
                }
            }
        }
        // Count g_nnz for every basis vector!
        for (size_t i = 0; i < full_4.size(); ++i) {
            u64 g_nnz = 0;
            for (size_t c = 0; c < fo.cols_2core_ideals.size(); ++c) {
                if (fo.cols_2core_ideals[c].side == 0 && full_4[i][c] != 0) ++g_nnz;
            }
            if (static_cast<int>(i) == dlp_idx) res.dlp_vec_g_nnz = g_nnz;
            else if (g_nnz == 0) ++res.pure_f_gauge_count;
        }
    }

    // ------------------------------------------------------------------------
    // Audit 2: Gauge-Fixed Unique-DLP Solve
    //   Special48: 2-SM pair (default [6, 18], fallback across 6 pairs)
    //   Conj24:    1-SM singleton (default [6], fallback [18])
    // ------------------------------------------------------------------------
    auto t_20 = std::chrono::steady_clock::now();
    std::vector<std::vector<int>> gauge_cands;
    if (is_conj24) {
        gauge_cands = {{0}, {1}};
    } else {
        gauge_cands = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    }

    bool found_2sm = false;
    for (size_t ci = 0; ci < gauge_cands.size(); ++ci) {
        const auto& gset = gauge_cands[ci];
        auto basis_2 = block_wiedemann_nullspace(
            fo.tgcsr, bp, gset, 1, nthreads, 0xB0B02026ULL + static_cast<u64>(ci * 17 + 1)
        );
        if (basis_2.empty()) continue;

        // Verify g_nnz > 0 (true DLP vector, not a degenerate pure-f gauge vector!)
        for (const auto& v2 : basis_2) {
            std::vector<u128> xc(v2.begin(), v2.begin() + n_core);
            std::array<u128, 4> xsm = {0, 0, 0, 0};
            for (size_t k = 0; k < gset.size(); ++k) xsm[gset[k]] = v2[n_core + k];
            auto vf = back_substitute_sge(fo, bp, xc, xsm);

            u64 g_nnz = 0;
            for (size_t c = 0; c < fo.cols_2core_ideals.size(); ++c) {
                if (fo.cols_2core_ideals[c].side == 0 && vf[c] != 0) ++g_nnz;
            }
            if (g_nnz > 0) {
                u64 errs = count_2core_residual_errors(fo, bp, vf, xsm);
                res.gauge_pair_idx = {gset[0], (gset.size() > 1 ? gset[1] : -1)};
                res.gauge_pivots = {
                    fo.tel.sm_pivots[gset[0]],
                    (gset.size() > 1 ? fo.tel.sm_pivots[gset[1]] : -1)
                };
                res.dim_2sm = static_cast<int>(basis_2.size());
                res.contradictions = errs;
                res.residual_2core_pass = (errs == 0);
                res.resolved_2core_cols = fo.cols_2core_ideals.size();
                res.vlogs_2core = std::move(vf);
                res.sm_weights = xsm;
                found_2sm = true;
                break;
            }
        }
        if (found_2sm) break;
    }

    auto t_21 = std::chrono::steady_clock::now();
    res.bw_2sm_sec = std::chrono::duration<double>(t_21 - t_20).count();
    res.total_elapsed_sec = std::chrono::duration<double>(t_21 - t0).count();

    if (!found_2sm || !res.residual_2core_pass) {
        throw std::runtime_error("Stage 3 Block Wiedemann failed to find valid gauge-fixed DLP kernel!");
    }
    (void)quiet;
    return res;
}

} // namespace bn80
