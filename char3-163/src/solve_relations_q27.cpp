#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <thread>
#include <atomic>
#include <mutex>
#include <random>
#include <chrono>
#include <algorithm>
#include <unordered_set>
#include "f3_12_q27.hpp"
#include "mod_n.hpp"

using namespace ModN;

// ============================================================================
// Fast deg <= 7 splitting test & Berlekamp trace factoring over F_{3^12}
// ============================================================================
struct Poly7 {
    uint32_t c[8];
    int deg; // -1 for zero
};

static inline void trim7(Poly7 &p) {
    while (p.deg >= 0 && p.c[p.deg] == 0) p.deg--;
}

static inline Poly7 mod_p7(const uint32_t *a, int da, const Poly7 &m) {
    uint32_t tmp[22];
    for (int i = 0; i <= da; ++i) tmp[i] = a[i];
    uint32_t inv_lc = (m.c[m.deg] == 1) ? 1u : F312::inv(m.c[m.deg]);
    for (int i = da; i >= m.deg; --i) {
        if (tmp[i] == 0) continue;
        uint32_t q = (inv_lc == 1) ? tmp[i] : F312::mul(tmp[i], inv_lc);
        int sh = i - m.deg;
        for (int j = 0; j < m.deg; ++j) {
            if (m.c[j]) tmp[sh + j] = F312::sub(tmp[sh + j], F312::mul(q, m.c[j]));
        }
        tmp[i] = 0;
    }
    Poly7 r; r.deg = std::min(da, m.deg - 1);
    for (int i = 0; i < 8; ++i) r.c[i] = (i <= r.deg) ? tmp[i] : 0;
    trim7(r);
    return r;
}

static inline Poly7 gcd_p7(Poly7 a, Poly7 b) {
    while (b.deg >= 0) {
        Poly7 r = mod_p7(a.c, a.deg, b);
        a = b; b = r;
    }
    if (a.deg >= 0 && a.c[a.deg] != 1) {
        uint32_t inv_lc = F312::inv(a.c[a.deg]);
        for (int i = 0; i <= a.deg; ++i) a.c[i] = F312::mul(a.c[i], inv_lc);
    }
    return a;
}

static inline Poly7 div_p7(Poly7 a, const Poly7 &m) {
    Poly7 q; q.deg = a.deg - m.deg;
    for (int i = 0; i < 8; ++i) q.c[i] = 0;
    uint32_t inv_lc = (m.c[m.deg] == 1) ? 1u : F312::inv(m.c[m.deg]);
    for (int i = a.deg; i >= m.deg; --i) {
        if (a.c[i] == 0) continue;
        uint32_t qc = (inv_lc == 1) ? a.c[i] : F312::mul(a.c[i], inv_lc);
        q.c[i - m.deg] = qc;
        int sh = i - m.deg;
        for (int j = 0; j <= m.deg; ++j) {
            if (m.c[j]) a.c[sh + j] = F312::sub(a.c[sh + j], F312::mul(qc, m.c[j]));
        }
    }
    trim7(q);
    return q;
}

static inline Poly7 cube_mod_p7(const Poly7 &p, const Poly7 &m) {
    if (p.deg < 0) return p;
    uint32_t tmp[22];
    int d3 = 3 * p.deg;
    for (int i = 0; i <= d3; ++i) tmp[i] = 0;
    for (int i = 0; i <= p.deg; ++i)
        if (p.c[i]) tmp[3 * i] = F312::FROB3[p.c[i]];
    return mod_p7(tmp, d3, m);
}

static inline bool splits_distinct_linear(const Poly7 &f) {
    if (f.deg <= 1) return true;
    Poly7 df; df.deg = f.deg - 1;
    for (int i = 0; i < 8; ++i) df.c[i] = 0;
    for (int i = 1; i <= f.deg; ++i) {
        int m3 = i % 3;
        if (m3 == 1) df.c[i - 1] = f.c[i];
        else if (m3 == 2) df.c[i - 1] = F312::neg(f.c[i]);
    }
    trim7(df);
    if (df.deg < 0) return false;
    if (gcd_p7(f, df).deg > 0) return false;

    Poly7 g; g.deg = 1;
    for (int i = 0; i < 8; ++i) g.c[i] = 0;
    g.c[1] = 1;
    for (int s = 0; s < 12; ++s) g = cube_mod_p7(g, f);
    return g.deg == 1 && g.c[0] == 0 && g.c[1] == 1;
}

static void split_all_linear(const Poly7 &f, std::vector<uint32_t> &roots_neg, std::mt19937_64 &rng) {
    if (f.deg <= 0) return;
    if (f.deg == 1) {
        roots_neg.push_back(f.c[0]);
        return;
    }
    for (int attempt = 0; attempt < 100; ++attempt) {
        uint32_t alpha = (uint32_t)(rng() % (F312::Q - 1)) + 1;
        uint32_t beta  = (uint32_t)(rng() % F312::Q);
        Poly7 cur; cur.deg = 1;
        for (int i = 0; i < 8; ++i) cur.c[i] = 0;
        cur.c[0] = beta; cur.c[1] = alpha;
        Poly7 tr = cur;
        for (int k = 1; k < 12; ++k) {
            cur = cube_mod_p7(cur, f);
            for (int i = 0; i < 7; ++i) tr.c[i] = F312::add(tr.c[i], cur.c[i]);
        }
        tr.deg = 6; trim7(tr);
        for (uint32_t shift = 0; shift < 3; ++shift) {
            Poly7 ts = tr;
            ts.c[0] = F312::add(ts.c[0], shift);
            if (ts.deg < 0 && ts.c[0]) ts.deg = 0;
            trim7(ts);
            Poly7 g = gcd_p7(f, ts);
            if (g.deg > 0 && g.deg < f.deg) {
                Poly7 q = div_p7(f, g);
                split_all_linear(g, roots_neg, rng);
                split_all_linear(q, roots_neg, rng);
                return;
            }
        }
    }
    fprintf(stderr, "FATAL: Berlekamp trace failed on deg %d!\n", f.deg);
    std::exit(1);
}

// ============================================================================
// Raw Relation & Multiplication-Free TG-CSR Matrix Representation (Q27!)
// ============================================================================
struct RawRel {
    // 8 buckets of uint16_t column indices (orb_id in 0..44335):
    // 0: lhs +1,  1: lhs -1,  2: lhs +w6,  3: lhs -w6
    // 4: rhs +27, 5: rhs -27, 6: rhs +27w, 7: rhs -27w
    std::array<std::vector<uint16_t>, 8> b;
    uint64_t hash;
};

static inline void add_term(RawRel &rel, int oi, uint8_t pw, bool is_rhs) {
    int base = is_rhs ? 4 : 0;
    uint8_t p = is_rhs ? ((pw + 3) % 6) : pw;
    uint16_t col = (uint16_t)oi;
    switch (p) {
        case 0: rel.b[base + 0].push_back(col); break;
        case 1: rel.b[base + 2].push_back(col); break;
        case 2: rel.b[base + 1].push_back(col); rel.b[base + 2].push_back(col); break;
        case 3: rel.b[base + 1].push_back(col); break;
        case 4: rel.b[base + 3].push_back(col); break;
        case 5: rel.b[base + 0].push_back(col); rel.b[base + 3].push_back(col); break;
    }
}

// Q27 relation: h0(Y) = Y + 2, h1(Y) = Y^6 + 2Y^5 + 2Y^4
//   fast_deg6 = true  => set d = c^27 * b (kills Y^7 term => deg <= 6 => 7x faster!)
//   fast_deg6 = false => general random (b, c, d) (deg <= 7, used for strict zero-leakage test!)
static bool try_make_relation(std::mt19937_64 &rng, RawRel &out, bool fast_deg6) {
    uint32_t b, c, d;
    if (fast_deg6) {
        b = (uint32_t)(rng() % (F312::Q - 1)) + 1;
        c = (uint32_t)(rng() % F312::Q);
        if (F312::IS_F27[c]) return false;
        d = F312::mul(F312::FROB27[c], b);
    } else {
        b = (uint32_t)(rng() % F312::Q);
        c = (uint32_t)(rng() % F312::Q);
        d = (uint32_t)(rng() % F312::Q);
        if (F312::sub(d, F312::mul(b, c)) == 0) return false;
    }

    static constexpr uint32_t h0[7] = {2, 1, 0, 0, 0, 0, 0};
    static constexpr uint32_t h1[7] = {0, 0, 0, 0, 2, 2, 1};
    uint32_t b27 = F312::FROB27[b], c27 = F312::FROB27[c], d27 = F312::FROB27[d];

    uint32_t ch_dh[7], ah_bh[7];
    for (int i = 0; i < 7; ++i) {
        ch_dh[i] = F312::add(F312::mul(c, h0[i]), F312::mul(d, h1[i]));
        ah_bh[i] = F312::add(h0[i], F312::mul(b, h1[i]));
    }
    uint32_t R[8] = {0,0,0,0,0,0,0,0};
    for (int i = 0; i < 7; ++i) {
        if (ch_dh[i]) {
            R[i]     = F312::add(R[i],     F312::mul(b27, ch_dh[i]));
            R[i + 1] = F312::add(R[i + 1], ch_dh[i]); // a27 == 1
        }
        if (ah_bh[i]) {
            R[i]     = F312::sub(R[i],     F312::mul(d27, ah_bh[i]));
            R[i + 1] = F312::sub(R[i + 1], F312::mul(c27, ah_bh[i]));
        }
    }
    Poly7 Rt; Rt.deg = 7;
    for (int i = 0; i < 8; ++i) Rt.c[i] = F312::FROB_INV27[R[i]];
    trim7(Rt);
    if (Rt.deg <= 0) return false;
    uint32_t inv_lc = F312::inv(Rt.c[Rt.deg]);
    for (int i = 0; i <= Rt.deg; ++i) Rt.c[i] = F312::mul(Rt.c[i], inv_lc);

    if (!splits_distinct_linear(Rt)) return false;

    std::vector<uint32_t> rhs_roots;
    rhs_roots.reserve(7);
    split_all_linear(Rt, rhs_roots, rng);

    for (int k = 0; k < 8; ++k) out.b[k].clear();
    // LHS: B = c*x + d (u = inf) + prod_{u in F_27} ((1 - u*c)*x + (b - u*d))
    if (c != 0) {
        uint32_t rn = F312::divf(d, c);
        int oi = F312::ORB_ID[rn];
        if (oi >= 0) add_term(out, oi, F312::ORB_POW[rn], false);
    }
    for (int ui = 0; ui < 27; ++ui) {
        uint32_t u = F312::F27_ELS[ui];
        uint32_t lc = F312::sub(1u, F312::mul(u, c));
        if (lc == 0) continue;
        uint32_t rn = F312::divf(F312::sub(b, F312::mul(u, d)), lc);
        int oi = F312::ORB_ID[rn];
        if (oi >= 0) add_term(out, oi, F312::ORB_POW[rn], false);
    }
    // RHS: -27 * sum(rhs_roots) (h1(x) = x^4(x^2+2x+2) in F_3[x] => log(h1(x)) === 0 mod n!)
    for (uint32_t rn : rhs_roots) {
        int oi = F312::ORB_ID[rn];
        if (oi >= 0) add_term(out, oi, F312::ORB_POW[rn], true);
    }

    // Galois-canonical hash: invariant under ALL 12 Frobenius conjugates tau^k!
    // Collect all LHS orb_ids (buckets 0..3) and RHS orb_ids (buckets 4..7), deduplicated per side via sorted multiset of raw orb_ids!
    std::vector<uint16_t> lhs_o, rhs_o;
    lhs_o.reserve(32); rhs_o.reserve(10);
    if (c != 0) {
        int oi = F312::ORB_ID[F312::divf(d, c)];
        if (oi >= 0) lhs_o.push_back((uint16_t)oi);
    }
    for (int ui = 0; ui < 27; ++ui) {
        uint32_t u = F312::F27_ELS[ui];
        uint32_t lc = F312::sub(1u, F312::mul(u, c));
        if (lc == 0) continue;
        int oi = F312::ORB_ID[F312::divf(F312::sub(b, F312::mul(u, d)), lc)];
        if (oi >= 0) lhs_o.push_back((uint16_t)oi);
    }
    for (uint32_t rn : rhs_roots) {
        int oi = F312::ORB_ID[rn];
        if (oi >= 0) rhs_o.push_back((uint16_t)oi);
    }
    std::sort(lhs_o.begin(), lhs_o.end());
    std::sort(rhs_o.begin(), rhs_o.end());
    uint64_t h = 0x9e3779b97f4a7c15ULL;
    for (uint16_t col : lhs_o) h ^= (uint64_t)col + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    h ^= 0xbf58476d1ce4e5b9ULL;
    for (uint16_t col : rhs_o) h ^= (uint64_t)col + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    for (int k = 0; k < 8; ++k) std::sort(out.b[k].begin(), out.b[k].end());
    out.hash = h;
    return true;
}

// Flattened L2-cache-resident TG-CSR matrix (N x N) with left random diagonal D!
struct TGCSRMatrix {
    int N;
    std::vector<uint16_t> idx;
    std::vector<uint32_t> off;
    std::vector<U320> diag_mont;

    void build(int n_cols, const std::vector<RawRel> &rels, int n_use, uint64_t seed) {
        N = n_cols;
        std::vector<RawRel> sq(rels.begin(), rels.begin() + N);
        std::vector<int> deg(N, 0);
        for (int r = 0; r < N; ++r)
            for (int k = 0; k < 8; ++k)
                for (uint16_t c : sq[r].b[k]) deg[c]++;
        int zero_cols = 0;
        for (int c = 0; c < N; ++c) if (deg[c] == 0) zero_cols++;
        printf("[Matrix] Initial %d rows: zero_deg_cols = %d\n", N, zero_cols);

        std::mt19937_64 rng(seed);
        for (int e = N; e < n_use; ++e) {
            int target = (e - N) % N;
            for (int k = 0; k < 8; ++k) {
                sq[target].b[k].insert(sq[target].b[k].end(), rels[e].b[k].begin(), rels[e].b[k].end());
            }
            for (int k = 0; k < 8; ++k)
                for (uint16_t c : rels[e].b[k]) deg[c]++;
        }
        zero_cols = 0;
        int min_deg = 1e9;
        for (int c = 0; c < N; ++c) {
            if (deg[c] == 0) zero_cols++;
            if (deg[c] < min_deg) min_deg = deg[c];
        }
        printf("[Matrix] After merging %d surplus rows: zero_deg_cols = %d, min_col_deg = %d\n",
               n_use - N, zero_cols, min_deg);
        if (zero_cols > 0) {
            fprintf(stderr, "FATAL: %d columns still have degree 0!\n", zero_cols);
            std::exit(1);
        }

        off.resize(8 * N + 1);
        uint32_t total = 0;
        for (int r = 0; r < N; ++r) {
            for (int k = 0; k < 8; ++k) {
                off[8 * r + k] = total;
                total += (uint32_t)sq[r].b[k].size();
            }
        }
        off[8 * N] = total;
        idx.resize(total);
        for (int r = 0; r < N; ++r) {
            for (int k = 0; k < 8; ++k) {
                uint32_t pos = off[8 * r + k];
                if (!sq[r].b[k].empty()) {
                    memcpy(&idx[pos], sq[r].b[k].data(), sq[r].b[k].size() * sizeof(uint16_t));
                }
            }
        }
        diag_mont.resize(N);
        for (int r = 0; r < N; ++r) {
            U320 v = {{ rng(), rng(), rng(), rng(), rng() & 3ULL }};
            while (is_zero(v) || ge_n(v)) v = {{ rng(), rng(), rng(), rng(), rng() & 3ULL }};
            diag_mont[r] = to_mont(v);
        }
        printf("[Matrix] Q27 TG-CSR built: N=%d, nnz=%u (%.2f MB), avg_row_wt=%.1f\n",
               N, total, (total * 2.0 + off.size() * 4.0) / (1024.0 * 1024.0), (double)total / N);
    }

    inline void spmv_range(int r0, int r1, const U320 *x, U320 *y) const {
        const uint16_t *id = idx.data();
        const uint32_t *of = off.data();
        for (int r = r0; r < r1; ++r) {
            const uint32_t *ro = of + 8 * r;
            U320 p0 = ZERO, m0 = ZERO, p1 = ZERO, m1 = ZERO;
            for (uint32_t j = ro[0], je = ro[1]; j < je; ++j) add_raw(p0, x[id[j]]);
            for (uint32_t j = ro[1], je = ro[2]; j < je; ++j) add_raw(m0, x[id[j]]);
            for (uint32_t j = ro[2], je = ro[3]; j < je; ++j) add_raw(p1, x[id[j]]);
            for (uint32_t j = ro[3], je = ro[4]; j < je; ++j) add_raw(m1, x[id[j]]);
            U320 rp0 = ZERO, rm0 = ZERO, rp1 = ZERO, rm1 = ZERO;
            for (uint32_t j = ro[4], je = ro[5]; j < je; ++j) add_raw(rp0, x[id[j]]);
            for (uint32_t j = ro[5], je = ro[6]; j < je; ++j) add_raw(rm0, x[id[j]]);
            for (uint32_t j = ro[6], je = ro[7]; j < je; ++j) add_raw(rp1, x[id[j]]);
            for (uint32_t j = ro[7], je = ro[8]; j < je; ++j) add_raw(rm1, x[id[j]]);

            add_raw(p0, mul_small_raw(rp0, 27));
            add_raw(m0, mul_small_raw(rm0, 27));
            add_raw(p1, mul_small_raw(rp1, 27));
            add_raw(m1, mul_small_raw(rm1, 27));

            U320 s0 = sub(reduce_mont_sum(p0), reduce_mont_sum(m0));
            U320 s1 = sub(mont_mul(p1, W6_MONT), mont_mul(m1, W6_MONT));
            U320 row_val = add(s0, s1);
            y[r] = mont_mul(row_val, diag_mont[r]);
        }
    }
};

static bool check_raw_rel(const RawRel &rel, const std::vector<U320> &v_mont) {
    U320 p0 = ZERO, m0 = ZERO, p1 = ZERO, m1 = ZERO;
    for (uint16_t c : rel.b[0]) add_raw(p0, v_mont[c]);
    for (uint16_t c : rel.b[1]) add_raw(m0, v_mont[c]);
    for (uint16_t c : rel.b[2]) add_raw(p1, v_mont[c]);
    for (uint16_t c : rel.b[3]) add_raw(m1, v_mont[c]);
    U320 rp0 = ZERO, rm0 = ZERO, rp1 = ZERO, rm1 = ZERO;
    for (uint16_t c : rel.b[4]) add_raw(rp0, v_mont[c]);
    for (uint16_t c : rel.b[5]) add_raw(rm0, v_mont[c]);
    for (uint16_t c : rel.b[6]) add_raw(rp1, v_mont[c]);
    for (uint16_t c : rel.b[7]) add_raw(rm1, v_mont[c]);
    add_raw(p0, mul_small_raw(rp0, 27));
    add_raw(m0, mul_small_raw(rm0, 27));
    add_raw(p1, mul_small_raw(rp1, 27));
    add_raw(m1, mul_small_raw(rm1, 27));
    U320 s0 = sub(reduce_mont_sum(p0), reduce_mont_sum(m0));
    U320 s1 = sub(mont_mul(p1, W6_MONT), mont_mul(m1, W6_MONT));
    return is_zero(add(s0, s1));
}

// ============================================================================
// Persistent Low-Latency Thread Pool (Spin-Barrier)
// ============================================================================
struct FastPool {
    int T;
    std::vector<std::thread> workers;
    std::atomic<uint64_t> epoch{0};
    std::atomic<int> done_cnt{0};
    std::atomic<bool> stop{false};
    void (*fn)(int tid, void *ctx) = nullptr;
    void *ctx_ptr = nullptr;

    FastPool(int n_threads) : T(n_threads) {
        for (int t = 1; t < T; ++t) {
            workers.emplace_back([this, t]() {
                uint64_t my_ep = 0;
                while (true) {
                    while (epoch.load(std::memory_order_acquire) == my_ep) {
                        if (stop.load(std::memory_order_relaxed)) return;
                        #if defined(__aarch64__)
                        asm volatile("yield");
                        #endif
                    }
                    my_ep++;
                    fn(t, ctx_ptr);
                    done_cnt.fetch_add(1, std::memory_order_release);
                }
            });
        }
    }
    void run(void (*f)(int, void *), void *c) {
        fn = f; ctx_ptr = c;
        done_cnt.store(0, std::memory_order_relaxed);
        epoch.fetch_add(1, std::memory_order_release);
        f(0, c);
        while (done_cnt.load(std::memory_order_acquire) < T - 1) {
            #if defined(__aarch64__)
            asm volatile("yield");
            #endif
        }
    }
    ~FastPool() {
        stop.store(true, std::memory_order_relaxed);
        epoch.fetch_add(1, std::memory_order_release);
        for (auto &w : workers) w.join();
    }
};

static std::vector<U320> berlekamp_massey_parallel(const std::vector<U320> &a, FastPool &pool) {
    int M = (int)a.size();
    std::vector<U320> C(M + 1, ZERO), B(M + 1, ZERO), T_buf(M + 1, ZERO);
    C[0] = MONT_ONE;
    B[0] = MONT_ONE;
    int L = 0, m = 1, degB = 0;
    U320 b = MONT_ONE;
    U320 b_inv = MONT_ONE;

    struct BMCtx {
        const U320 *a;
        U320 *C;
        const U320 *B;
        U320 *part_sum;
        U320 factor;
        int k, L, m, degB, T;
    };
    std::vector<U320> part_sum(pool.T, ZERO);
    BMCtx ctx{ a.data(), C.data(), B.data(), part_sum.data(), ZERO, 0, 0, 1, 0, pool.T };

    auto dot_fn = [](int tid, void *p) {
        BMCtx *c = (BMCtx *)p;
        int L = c->L;
        int i0 = 1 + (L * tid) / c->T;
        int i1 = 1 + (L * (tid + 1)) / c->T;
        U320 s = ZERO;
        for (int i = i0; i < i1; ++i) {
            add_raw(s, mont_mul(c->C[i], c->a[c->k - i]));
        }
        c->part_sum[tid] = reduce_mont_sum(s);
    };
    auto upd_fn = [](int tid, void *p) {
        BMCtx *c = (BMCtx *)p;
        int len = c->degB + 1;
        int i0 = (len * tid) / c->T;
        int i1 = (len * (tid + 1)) / c->T;
        U320 fac = c->factor;
        int sh = c->m;
        for (int i = i0; i < i1; ++i) {
            U320 prod = mont_mul(fac, c->B[i]);
            c->C[i + sh] = sub(c->C[i + sh], prod);
        }
    };

    auto t0 = std::chrono::steady_clock::now();
    for (int k = 0; k < M; ++k) {
        U320 d = a[k];
        if (L > 0) {
            if (L >= 512) {
                ctx.k = k; ctx.L = L;
                pool.run(dot_fn, &ctx);
                for (int t = 0; t < pool.T; ++t) d = add(d, part_sum[t]);
            } else {
                U320 s = ZERO;
                for (int i = 1; i <= L; ++i) add_raw(s, mont_mul(C[i], a[k - i]));
                d = add(d, reduce_mont_sum(s));
            }
        }
        if (is_zero(d)) {
            m++;
        } else {
            bool grow = (2 * L <= k);
            if (grow) memcpy(T_buf.data(), C.data(), (L + 1) * sizeof(U320));
            U320 factor = mont_mul(d, b_inv);
            if (degB >= 512) {
                ctx.factor = factor; ctx.m = m; ctx.degB = degB;
                pool.run(upd_fn, &ctx);
            } else {
                for (int i = 0; i <= degB; ++i) {
                    C[i + m] = sub(C[i + m], mont_mul(factor, B[i]));
                }
            }
            if (grow) {
                memcpy(B.data(), T_buf.data(), (L + 1) * sizeof(U320));
                degB = L;
                L = k + 1 - L;
                b = d;
                b_inv = mont_inv(b);
                m = 1;
            } else {
                m++;
            }
        }
        if ((k + 1) % 20000 == 0 || k + 1 == M) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("  [BM] k=%d/%d, L=%d (%.1f s)\n", k + 1, M, L, dt);
            fflush(stdout);
        }
    }
    C.resize(L + 1);
    return C;
}

int main(int argc, char **argv) {
    int n_threads = 8;
    const char *out_path = "table/vlogs_char3_163_q27.bin";
    if (argc >= 2) n_threads = atoi(argv[1]);

    auto t_start = std::chrono::steady_clock::now();
    F312::init();

    const int N = F312::N_ORBS; // 44,336
    const int N_USE = N + 2500; // 46,836 (fast deg-6 relations for training!)
    const int N_TEST = 1500;    // 1,500 GENERAL deg-7 relations for strict zero-leakage check!

    printf("\n=== Phase 1A: Collecting %d unique GENERAL Q27 deg-7 relations (%d threads) ===\n", N_USE, n_threads);
    fflush(stdout);
    auto t1 = std::chrono::steady_clock::now();
    std::vector<RawRel> all_rels;
    all_rels.reserve(N_USE + 500);
    std::unordered_set<uint64_t> seen;
    seen.reserve((N_USE + N_TEST) * 2);
    std::mutex mu;
    std::atomic<int> collected{0};
    std::atomic<uint64_t> total_trials{0};
    uint64_t dups_skipped = 0;

    std::vector<std::thread> cthreads;
    int col_threads = 10;
    for (int t = 0; t < col_threads; ++t) {
        cthreads.emplace_back([&, t]() {
            std::mt19937_64 rng(0x20261220CAFEBABEULL ^ ((uint64_t)t * 0x9e3779b97f4a7c15ULL));
            std::vector<RawRel> batch;
            batch.reserve(256);
            uint64_t local_trials = 0;
            RawRel rel;
            while (collected.load(std::memory_order_relaxed) < N_USE) {
                local_trials++;
                if (try_make_relation(rng, rel, false)) {
                    batch.push_back(rel);
                    if (batch.size() >= 128) {
                        std::lock_guard<std::mutex> lk(mu);
                        for (auto &r : batch) {
                            if ((int)all_rels.size() >= N_USE) break;
                            if (seen.insert(r.hash).second) all_rels.push_back(std::move(r)); else dups_skipped++;
                        }
                        int sz = (int)all_rels.size(); collected.store(sz, std::memory_order_relaxed); static int next_p = 5000; if (sz >= next_p) { next_p += 5000; double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count(); printf("  [1A] %d / %d (%.1f s)\n", sz, N_USE, el); fflush(stdout); }
                        batch.clear();
                    }
                }
            }
            total_trials.fetch_add(local_trials, std::memory_order_relaxed);
        });
    }
    for (auto &th : cthreads) th.join();
    double dt_col = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
    printf("[Phase 1A] Collected %zu Galois-unique deg-7 relations in %.2f s (%llu trials, dups_skipped=%llu, rate=%.5f)\n",
           all_rels.size(), dt_col, (unsigned long long)total_trials.load(), (unsigned long long)dups_skipped,
           (double)all_rels.size() / total_trials.load());

    printf("=== Phase 1B: Collecting %d GENERAL deg-7 held-out verification relations ===\n", N_TEST);
    fflush(stdout);
    auto t1b = std::chrono::steady_clock::now();
    std::vector<RawRel> test_rels;
    test_rels.reserve(N_TEST + 100);
    std::atomic<int> test_col{0};
    cthreads.clear();
    for (int t = 0; t < col_threads; ++t) {
        cthreads.emplace_back([&, t]() {
            std::mt19937_64 rng(0x77778888DEADBEEFULL ^ ((uint64_t)t * 0xbf58476d1ce4e5b9ULL));
            std::vector<RawRel> batch;
            batch.reserve(64);
            RawRel rel;
            while (test_col.load(std::memory_order_relaxed) < N_TEST) {
                if (try_make_relation(rng, rel, false)) {
                    batch.push_back(rel);
                    if (batch.size() >= 32) {
                        std::lock_guard<std::mutex> lk(mu);
                        for (auto &r : batch) {
                            if ((int)test_rels.size() >= N_TEST) break;
                            if (seen.insert(r.hash).second) test_rels.push_back(std::move(r));
                        }
                        test_col.store((int)test_rels.size(), std::memory_order_relaxed);
                        batch.clear();
                    }
                }
            }
        });
    }
    for (auto &th : cthreads) th.join();
    double dt_tcol = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1b).count();
    printf("[Phase 1B] Collected %zu general deg-7 held-out relations in %.2f s!\n", test_rels.size(), dt_tcol);
    fflush(stdout);

    FastPool pool(n_threads);

    // ------------------------------------------------------------------------
    // Phase 2: Build TG-CSR matrix & compute Wiedemann sequence
    // ------------------------------------------------------------------------
    printf("\n=== Phase 2: Building L2-resident Q27 TG-CSR & computing 2N=%d Krylov steps ===\n", 2 * N + 2);
    TGCSRMatrix mat;
    mat.build(N, all_rels, N_USE, 0x2727BEEFCAFEULL);
    all_rels.clear(); all_rels.shrink_to_fit();

    std::mt19937_64 rng(0x5555AAAA27275678ULL);
    std::vector<U320> u(N), v(N), x(N), y(N);
    for (int i = 0; i < N; ++i) {
        U320 ui = {{ rng(), rng(), rng(), rng(), rng() & 3ULL }};
        while (ge_n(ui)) ui.w[4] &= 3ULL;
        u[i] = to_mont(ui);
        U320 vi = {{ rng(), rng(), rng(), rng(), rng() & 3ULL }};
        while (ge_n(vi)) vi.w[4] &= 3ULL;
        v[i] = to_mont(vi);
    }

    struct SpMVCtx {
        const TGCSRMatrix *mat;
        const U320 *x;
        U320 *y;
        const U320 *u;
        U320 *part_dot;
        int N, T;
    };
    std::vector<U320> part_dot(n_threads, ZERO);
    SpMVCtx sctx{ &mat, x.data(), y.data(), u.data(), part_dot.data(), N, n_threads };
    auto spmv_dot_fn = [](int tid, void *p) {
        SpMVCtx *c = (SpMVCtx *)p;
        int r0 = (c->N * tid) / c->T;
        int r1 = (c->N * (tid + 1)) / c->T;
        U320 ds = ZERO;
        for (int i = r0; i < r1; ++i) add_raw(ds, mont_mul(c->u[i], c->x[i]));
        c->part_dot[tid] = reduce_mont_sum(ds);
        c->mat->spmv_range(r0, r1, c->x, c->y);
    };

    int K_STEPS = 2 * N + 2;
    std::vector<U320> seq(K_STEPS);
    x = v;
    auto t2 = std::chrono::steady_clock::now();
    for (int k = 0; k < K_STEPS; ++k) {
        sctx.x = x.data();
        sctx.y = y.data();
        pool.run(spmv_dot_fn, &sctx);
        U320 dot = ZERO;
        for (int t = 0; t < n_threads; ++t) dot = add(dot, part_dot[t]);
        seq[k] = dot;
        x.swap(y);
        if ((k + 1) % 5000 == 0 || k + 1 == K_STEPS) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
            double ms_per = 1000.0 * dt / (k + 1);
            double eta = ms_per * (K_STEPS - k - 1) / 1000.0;
            printf("  [Krylov] %d / %d (%.3f ms/SpMV, elapsed %.1f s, ETA %.1f s)\n",
                   k + 1, K_STEPS, ms_per, dt, eta);
            fflush(stdout);
        }
    }
    double dt_kry = std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
    printf("[Phase 2] Krylov sequence complete in %.2f s!\n", dt_kry);

    // ------------------------------------------------------------------------
    // Phase 3: Parallel Berlekamp-Massey
    // ------------------------------------------------------------------------
    printf("\n=== Phase 3: Parallel Berlekamp-Massey (M=%d) ===\n", K_STEPS);
    auto t3 = std::chrono::steady_clock::now();
    auto C = berlekamp_massey_parallel(seq, pool);
    double dt_bm = std::chrono::duration<double>(std::chrono::steady_clock::now() - t3).count();
    int d = (int)C.size() - 1;
    printf("[Phase 3] BM done in %.2f s | deg(P) = %d (N = %d) | P(0)==0? %d | P'(0)!=0? %d\n",
           dt_bm, d, N, (int)is_zero(C[d]), (int)!is_zero(C[d - 1]));

    int r_zero = 0;
    while (r_zero < d && is_zero(C[d - r_zero])) r_zero++;
    printf("  Root multiplicity of lambda=0 in P(lambda): r_zero = %d\n", r_zero);
    if (r_zero == 0) {
        fprintf(stderr, "FATAL: P(0) != 0! Matrix appears nonsingular.\n");
        return 1;
    }

    // ------------------------------------------------------------------------
    // Phase 4: Evaluate Kernel Vector w = Q(A) * v
    // ------------------------------------------------------------------------
    printf("\n=== Phase 4: Reconstructing 44,336-entry Q27 Virtual Log Vector (%d SpMVs) ===\n", d - r_zero);
    auto t4 = std::chrono::steady_clock::now();
    std::vector<U320> w(N, ZERO);
    x = v;

    struct EvalCtx {
        const TGCSRMatrix *mat;
        const U320 *x;
        U320 *y;
        U320 *w;
        U320 coeff;
        int N, T;
        bool do_spmv;
    };
    EvalCtx ectx{ &mat, x.data(), y.data(), w.data(), ZERO, N, n_threads, true };
    auto eval_fn = [](int tid, void *p) {
        EvalCtx *c = (EvalCtx *)p;
        int r0 = (c->N * tid) / c->T;
        int r1 = (c->N * (tid + 1)) / c->T;
        U320 cj = c->coeff;
        for (int i = r0; i < r1; ++i) {
            c->w[i] = add(c->w[i], mont_mul(cj, c->x[i]));
        }
        if (c->do_spmv) c->mat->spmv_range(r0, r1, c->x, c->y);
    };

    for (int j = r_zero; j <= d; ++j) {
        ectx.x = x.data();
        ectx.y = y.data();
        ectx.coeff = C[d - j];
        ectx.do_spmv = (j < d);
        pool.run(eval_fn, &ectx);
        if (j < d) x.swap(y);
        if ((j - r_zero + 1) % 10000 == 0 || j == d) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t4).count();
            printf("  [Eval] %d / %d (%.1f s)\n", j - r_zero + 1, d - r_zero + 1, dt);
            fflush(stdout);
        }
    }

    for (int s = 0; s < r_zero; ++s) {
        sctx.x = w.data(); sctx.y = y.data();
        pool.run(spmv_dot_fn, &sctx);
        bool all_z = true;
        for (int i = 0; i < N; ++i) if (!is_zero(y[i])) { all_z = false; break; }
        if (all_z) {
            printf("  Verified A * w == 0 EXACTLY (after %d extra shifts)!\n", s);
            break;
        }
        w.swap(y);
    }

    int nz = 0;
    for (int i = 0; i < N; ++i) if (!is_zero(w[i])) nz++;
    printf("[Phase 4] Kernel w has %d / %d nonzero entries!\n", nz, N);

    // ------------------------------------------------------------------------
    // Phase 5: ZERO-LEAKAGE VERIFICATION on 1,500 Held-Out GENERAL deg-7 Relations!
    // ------------------------------------------------------------------------
    int passed = 0;
    for (const auto &rel : test_rels) {
        if (check_raw_rel(rel, w)) passed++;
    }
    printf("\n=== Phase 5: ZERO-LEAKAGE VERIFICATION (General deg-7) ===\n");
    printf("  Held-out independent general smooth relations passed: %d / %zu (%.2f%%)!!\n",
           passed, test_rels.size(), 100.0 * passed / test_rels.size());
    if (passed != (int)test_rels.size() || nz < N - 10) {
        fprintf(stderr, "FATAL: Verification failed! Do NOT save bogus vlogs.\n");
        return 1;
    }

    U320 inv_w0 = mont_inv(w[0]);
    std::vector<U320> vlogs_std(N);
    for (int i = 0; i < N; ++i) {
        vlogs_std[i] = from_mont(mont_mul(w[i], inv_w0));
    }
    FILE *fp = fopen(out_path, "wb");
    if (!fp) { perror("fopen out_path"); return 1; }
    uint32_t magic = 0xC3163027u, cnt = (uint32_t)N;
    fwrite(&magic, sizeof(uint32_t), 1, fp);
    fwrite(&cnt, sizeof(uint32_t), 1, fp);
    fwrite(F312::PRIM, 1, 13, fp);
    fwrite(F312::I_POLY, 1, 164, fp);
    fwrite(vlogs_std.data(), sizeof(U320), N, fp);
    fclose(fp);

    double dt_tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    printf("\n[SUCCESS] Saved %d verified 259-bit Q27 virtual logs to %s in %.2f s TOTAL!!\n",
           N, out_path, dt_tot);
    print_hex("  vlog[0]", vlogs_std[0]);
    print_hex("  vlog[1]", vlogs_std[1]);
    return 0;
}
