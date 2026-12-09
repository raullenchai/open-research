import modal
import subprocess
import time
import json
import urllib.request

app = modal.App("mnt4-126-phase-b-split")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

split_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .apt_install("libgmp-dev", "libflint-dev")
    .pip_install("sympy", "numpy")
)

# Fast C++ OpenMP + GMP + FLINT skewed 4D-LLL initial splitter!
# Given target z = T * g_T^e in F_{p^4}^*, finds (e, c0, c1, d0, d1) such that:
#   (c0 + c1*w) + (d0 + d1*w)*X == a1 * (z0/z1 + X) (mod p)
# AND N_g(a0, a1) is 100% B_SMOOTH-smooth (e.g. B_SMOOTH = 2^40)!
CPP_SPLITTER = r'''
#include <gmp.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpz_factor.h>
#include <flint/ulong_extras.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <omp.h>

static inline void mpz_addmul_si_h(mpz_t rop, const mpz_t op1, long op2) {
    if (op2 > 0) mpz_addmul_ui(rop, op1, (unsigned long)op2);
    else if (op2 < 0) mpz_submul_ui(rop, op1, (unsigned long)(-op2));
}

static constexpr int64_t X_PARAM = -8261653936315654576LL;

struct Fp2 {
    mpz_t a, b;
    Fp2() { mpz_init(a); mpz_init(b); }
    ~Fp2() { mpz_clear(a); mpz_clear(b); }
    Fp2(const Fp2 &o) { mpz_init_set(a, o.a); mpz_init_set(b, o.b); }
    Fp2 &operator=(const Fp2 &o) { if (this != &o) { mpz_set(a, o.a); mpz_set(b, o.b); } return *this; }
};

struct Fp4 {
    Fp2 u0, u1;
};

static mpz_t G_P;
static Fp2 G_XTAU0;

static void fp2_add(Fp2 &r, const Fp2 &x, const Fp2 &y) {
    mpz_add(r.a, x.a, y.a); if (mpz_cmp(r.a, G_P) >= 0) mpz_sub(r.a, r.a, G_P);
    mpz_add(r.b, x.b, y.b); if (mpz_cmp(r.b, G_P) >= 0) mpz_sub(r.b, r.b, G_P);
}
static void fp2_mul(Fp2 &r, const Fp2 &x, const Fp2 &y) {
    mpz_t aa, bb, ab, ba, t;
    mpz_init(aa); mpz_init(bb); mpz_init(ab); mpz_init(ba); mpz_init(t);
    mpz_mul(aa, x.a, y.a);
    mpz_mul(bb, x.b, y.b);
    mpz_mul(ab, x.a, y.b);
    mpz_mul(ba, x.b, y.a);
    mpz_mul_ui(t, bb, 7); mpz_add(r.a, aa, t); mpz_mod(r.a, r.a, G_P);
    mpz_add(r.b, ab, ba); mpz_add(r.b, r.b, bb); mpz_mod(r.b, r.b, G_P);
    mpz_clear(aa); mpz_clear(bb); mpz_clear(ab); mpz_clear(ba); mpz_clear(t);
}
static bool fp2_inv(Fp2 &r, const Fp2 &x) {
    mpz_t a2, ab, b2, nrm, inv_n, c0, c1;
    mpz_init(a2); mpz_init(ab); mpz_init(b2); mpz_init(nrm); mpz_init(inv_n); mpz_init(c0); mpz_init(c1);
    mpz_mul(a2, x.a, x.a);
    mpz_mul(ab, x.a, x.b);
    mpz_mul(b2, x.b, x.b); mpz_mul_ui(b2, b2, 7);
    mpz_add(nrm, a2, ab); mpz_sub(nrm, nrm, b2); mpz_mod(nrm, nrm, G_P);
    bool ok = (mpz_invert(inv_n, nrm, G_P) != 0);
    if (ok) {
        mpz_add(c0, x.a, x.b); mpz_mod(c0, c0, G_P);
        mpz_neg(c1, x.b); mpz_mod(c1, c1, G_P);
        mpz_mul(r.a, c0, inv_n); mpz_mod(r.a, r.a, G_P);
        mpz_mul(r.b, c1, inv_n); mpz_mod(r.b, r.b, G_P);
    }
    mpz_clear(a2); mpz_clear(ab); mpz_clear(b2); mpz_clear(nrm); mpz_clear(inv_n); mpz_clear(c0); mpz_clear(c1);
    return ok;
}
static void fp4_mul(Fp4 &r, const Fp4 &x, const Fp4 &y) {
    Fp2 t0, t1, t2, t3, t4;
    fp2_mul(t0, x.u0, y.u0);
    fp2_mul(t1, x.u1, y.u1);
    fp2_mul(t2, t1, G_XTAU0);
    fp2_add(r.u0, t0, t2);
    fp2_mul(t3, x.u0, y.u1);
    fp2_mul(t4, x.u1, y.u0);
    fp2_add(r.u1, t3, t4);
}
static void fp4_pow(Fp4 &r, const Fp4 &base_in, uint64_t e) {
    Fp4 res, b = base_in;
    mpz_set_ui(res.u0.a, 1); mpz_set_ui(res.u0.b, 0);
    mpz_set_ui(res.u1.a, 0); mpz_set_ui(res.u1.b, 0);
    while (e) {
        Fp4 tmp;
        if (e & 1) { fp4_mul(tmp, res, b); res = tmp; }
        fp4_mul(tmp, b, b); b = tmp;
        e >>= 1;
    }
    r = res;
}

// Fast batch-64bit small prime table up to 32768!
struct PrimeChunk {
    uint64_t prod;
    uint32_t ps[12];
    int cnt;
};
static std::vector<PrimeChunk> g_prime_chunks;
static void init_small_primes() {
    const uint32_t LIM = 32768;
    std::vector<uint8_t> sv(LIM + 1, 1);
    sv[0] = sv[1] = 0;
    for (uint32_t i = 2; i * i <= LIM; i++) if (sv[i]) for (uint32_t j = i*i; j <= LIM; j += i) sv[j] = 0;
    PrimeChunk cur; cur.prod = 1; cur.cnt = 0;
    for (uint32_t i = 2; i <= LIM; i++) {
        if (!sv[i]) continue;
        if (cur.cnt == 12 || cur.prod > ((1ULL << 62) / i)) {
            g_prime_chunks.push_back(cur);
            cur.prod = 1; cur.cnt = 0;
        }
        cur.prod *= i;
        cur.ps[cur.cnt++] = i;
    }
    if (cur.cnt > 0) g_prime_chunks.push_back(cur);
}

static inline uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; }
    return a;
}

// Fast Pollard-Rho on GMP mpz_t
static bool rho_mpz_split(mpz_t fac_out, const mpz_t n, int max_steps, uint64_t c_start = 1, int n_curves = 1) {
    if (mpz_even_p(n)) { mpz_set_ui(fac_out, 2); return true; }
    mpz_t x, y, ys, q, diff, g;
    mpz_init(x); mpz_init(y); mpz_init(ys); mpz_init(q); mpz_init(diff); mpz_init(g);
    bool found = false;
    for (int ci = 0; ci < n_curves && !found; ci++) {
        uint64_t c = c_start + (uint64_t)ci;
        mpz_set_ui(x, 2); mpz_set_ui(y, 2); mpz_set_ui(g, 1);
        int steps = 0;
        for (int r = 1; steps < max_steps && mpz_cmp_ui(g, 1) == 0; r <<= 1) {
            mpz_set(y, x);
            for (int i = 0; i < r && steps < max_steps; i++, steps++) {
                mpz_mul(x, x, x); mpz_add_ui(x, x, c); mpz_mod(x, x, n);
            }
            int k = 0;
            while (k < r && steps < max_steps && mpz_cmp_ui(g, 1) == 0) {
                mpz_set(ys, x);
                int lim = std::min(r - k, 64);
                mpz_set_ui(q, 1);
                for (int i = 0; i < lim; i++, steps++) {
                    mpz_mul(x, x, x); mpz_add_ui(x, x, c); mpz_mod(x, x, n);
                    mpz_sub(diff, x, y); mpz_abs(diff, diff);
                    if (mpz_sgn(diff) != 0) { mpz_mul(q, q, diff); mpz_mod(q, q, n); }
                }
                mpz_gcd(g, q, n);
                k += lim;
                if (mpz_cmp(g, n) == 0) {
                    do {
                        mpz_mul(ys, ys, ys); mpz_add_ui(ys, ys, c); mpz_mod(ys, ys, n);
                        mpz_sub(diff, ys, y); mpz_abs(diff, diff);
                        mpz_gcd(g, diff, n);
                    } while (mpz_cmp_ui(g, 1) == 0);
                }
            }
        }
        if (mpz_cmp_ui(g, 1) > 0 && mpz_cmp(g, n) < 0) {
            mpz_set(fac_out, g);
            found = true;
        }
    }
    mpz_clear(x); mpz_clear(y); mpz_clear(ys); mpz_clear(q); mpz_clear(diff); mpz_clear(g);
    return found;
}

// Complete smoothness checker using 64-bit FLINT n_factor + Pollard-Rho + FLINT ECM!
static bool is_smooth_rec(const mpz_t n_in, int max_p_bits, flint_rand_t state, std::vector<uint64_t> &facs) {
    if (mpz_cmp_ui(n_in, 1) == 0) return true;
    int bits = (int)mpz_sizeinbase(n_in, 2);
    if (bits <= 62) {
        n_factor_t nf;
        n_factor_init(&nf);
        n_factor(&nf, (mp_limb_t)mpz_get_ui(n_in), 1);
        for (int i = 0; i < nf.num; i++) {
            uint64_t p = (uint64_t)nf.p[i];
            if (p > (1ULL << max_p_bits)) return false;
            for (int e = 0; e < nf.exp[i]; e++) facs.push_back(p);
        }
        return true;
    }
    if (mpz_probab_prime_p(n_in, 10) > 0) return false; // prime > 62 bits > max_p_bits!

    mpz_t f, q;
    mpz_init(f); mpz_init(q);
    bool split = false;
    // Stage 1: Quick Pollard-Rho (6000 steps, catches <= 2^25 in ~60 us)
    if (rho_mpz_split(f, n_in, 6000, 1, 1)) {
        split = true;
    } else {
        // Stage 2: FLINT ECM (progressive B1=1500 -> B1=10000, catches factors up to 2^48!)
        fmpz_t fn, ff;
        fmpz_init(fn); fmpz_init(ff);
        fmpz_set_mpz(fn, n_in);
        if (fmpz_factor_ecm(ff, 10, 1500, 15000, state, fn) != 0) {
            fmpz_get_mpz(f, ff);
            if (mpz_cmp_ui(f, 1) > 0 && mpz_cmp(f, n_in) < 0) split = true;
        }
        if (!split && bits <= max_p_bits * 3) {
            if (fmpz_factor_ecm(ff, 22, 10000, 100000, state, fn) != 0) {
                fmpz_get_mpz(f, ff);
                if (mpz_cmp_ui(f, 1) > 0 && mpz_cmp(f, n_in) < 0) split = true;
            }
        }
        fmpz_clear(fn); fmpz_clear(ff);
    }

    bool ok = false;
    if (split) {
        mpz_divexact(q, n_in, f);
        if (mpz_cmp(f, q) <= 0) {
            ok = is_smooth_rec(f, max_p_bits, state, facs) && is_smooth_rec(q, max_p_bits, state, facs);
        } else {
            ok = is_smooth_rec(q, max_p_bits, state, facs) && is_smooth_rec(f, max_p_bits, state, facs);
        }
    }
    mpz_clear(f); mpz_clear(q);
    return ok;
}

int main(int argc, char **argv) {
    // Args: p_hex g00 g01 g10 g11 t00 t01 t10 t11 max_p_bits e_start e_count
    if (argc < 13) { fprintf(stderr, "Usage error\n"); return 1; }
    mpz_init_set_str(G_P, argv[1], 16);
    Fp4 gT, tgt;
    mpz_set_str(gT.u0.a, argv[2], 16); mpz_set_str(gT.u0.b, argv[3], 16);
    mpz_set_str(gT.u1.a, argv[4], 16); mpz_set_str(gT.u1.b, argv[5], 16);
    mpz_set_str(tgt.u0.a, argv[6], 16); mpz_set_str(tgt.u0.b, argv[7], 16);
    mpz_set_str(tgt.u1.a, argv[8], 16); mpz_set_str(tgt.u1.b, argv[9], 16);
    int max_p_bits = atoi(argv[10]);
    uint64_t e_start = strtoull(argv[11], nullptr, 10);
    uint64_t e_count = strtoull(argv[12], nullptr, 10);

    // XTAU0 = x * (17 - 5w) mod P
    mpz_t xm; mpz_init(xm);
    mpz_set_si(xm, X_PARAM);
    mpz_mul_si(G_XTAU0.a, xm, 17); mpz_mod(G_XTAU0.a, G_XTAU0.a, G_P);
    mpz_mul_si(G_XTAU0.b, xm, -5); mpz_mod(G_XTAU0.b, G_XTAU0.b, G_P);
    mpz_clear(xm);

    init_small_primes();
    const double sq29 = sqrt(29.0);
    const double w1 = (1.0 + sq29) * 0.5, w2 = (1.0 - sq29) * 0.5;
    const int64_t SHIFT = 1LL << 20;
    const int64_t W1_I = (int64_t)llround(w1 * SHIFT);
    const int64_t W2_I = (int64_t)llround(w2 * SHIFT);
    const int64_t S1_I = (int64_t)llround(sqrt((double)llabs(X_PARAM) * (17.0 - 5.0 * w1)));
    const int64_t S2_I = (int64_t)llround(sqrt((double)llabs(X_PARAM) * (17.0 - 5.0 * w2)));

    std::atomic<bool> found_flag(false);
    std::atomic<uint64_t> tot_tested(0);
    auto t0 = std::chrono::high_resolution_clock::now();

    int n_threads = omp_get_max_threads();
    uint64_t chunk = (e_count + n_threads - 1) / n_threads;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t my_start = e_start + (uint64_t)tid * chunk;
        uint64_t my_end   = std::min(e_start + e_count, my_start + chunk);

        Fp4 ge, cur;
        fp4_pow(ge, gT, my_start);
        fp4_mul(cur, tgt, ge);

        fmpz_mat_t M, U;
        fmpz_mat_init(M, 4, 4);
        fmpz_mat_init(U, 4, 4);
        fmpz_lll_t fl;
        fmpz_lll_context_init_default(fl);
        flint_rand_t rstate;
        flint_randinit(rstate);
        flint_randseed(rstate, 1337ULL + (uint64_t)tid * 999983ULL, 42ULL + (uint64_t)tid);

        mpz_t B[4][4], c0, c1, d0, d1, a02_0, a02_1, a12_0, a12_1, t0v, t1v, g0, g1, ng, tmp1, tmp2, tmp3, x_mpz;
        for (int i=0;i<4;i++) for(int j=0;j<4;j++) mpz_init(B[i][j]);
        mpz_init(c0); mpz_init(c1); mpz_init(d0); mpz_init(d1);
        mpz_init(a02_0); mpz_init(a02_1); mpz_init(a12_0); mpz_init(a12_1);
        mpz_init(t0v); mpz_init(t1v); mpz_init(g0); mpz_init(g1); mpz_init(ng);
        mpz_init(tmp1); mpz_init(tmp2); mpz_init(tmp3); mpz_init_set_si(x_mpz, X_PARAM);

        mpz_t mu0, mu1, m7, m01, e0, e1, e2, e3;
        mpz_init(mu0); mpz_init(mu1); mpz_init(m7); mpz_init(m01);
        mpz_init(e0); mpz_init(e1); mpz_init(e2); mpz_init(e3);

        for (uint64_t e = my_start; e < my_end && !found_flag.load(std::memory_order_relaxed); e++) {
            Fp2 inv1, mu;
            if (fp2_inv(inv1, cur.u1)) {
                fp2_mul(mu, cur.u0, inv1);
                mpz_set(mu0, mu.a); mpz_set(mu1, mu.b);
                mpz_mul_ui(m7, mu1, 7); mpz_mod(m7, m7, G_P);
                mpz_add(m01, mu0, mu1); mpz_mod(m01, m01, G_P);

                // Basis rows: (P,0,0,0), (0,P,0,0), (mu0,mu1,1,0), (7*mu1%P,(mu0+mu1)%P,0,1)
                // Embed each row into M using exact integer weights (SHIFT, W1_I, W2_I, S1_I, S2_I)!
                mpz_t R0[4][4];
                for(int i=0;i<4;i++) for(int j=0;j<4;j++) mpz_init_set_ui(R0[i][j], 0);
                mpz_set(R0[0][0], G_P);
                mpz_set(R0[1][1], G_P);
                mpz_set(R0[2][0], mu0); mpz_set(R0[2][1], mu1); mpz_set_ui(R0[2][2], 1);
                mpz_set(R0[3][0], m7);  mpz_set(R0[3][1], m01); mpz_set_ui(R0[3][3], 1);

                fmpz_mat_one(U);
                for (int r = 0; r < 4; r++) {
                    // e0 = c0*SHIFT + c1*W1_I
                    mpz_mul_si(e0, R0[r][0], SHIFT); mpz_addmul_si_h(e0, R0[r][1], W1_I);
                    mpz_mul_si(e1, R0[r][0], SHIFT); mpz_addmul_si_h(e1, R0[r][1], W2_I);
                    mpz_mul_si(e2, R0[r][2], SHIFT); mpz_addmul_si_h(e2, R0[r][3], W1_I); mpz_mul_si(e2, e2, S1_I);
                    mpz_mul_si(e3, R0[r][2], SHIFT); mpz_addmul_si_h(e3, R0[r][3], W2_I); mpz_mul_si(e3, e3, S2_I);
                    fmpz_set_mpz(fmpz_mat_entry(M, r, 0), e0);
                    fmpz_set_mpz(fmpz_mat_entry(M, r, 1), e1);
                    fmpz_set_mpz(fmpz_mat_entry(M, r, 2), e2);
                    fmpz_set_mpz(fmpz_mat_entry(M, r, 3), e3);
                }
                fmpz_lll(M, U, fl);
                // Reconstruct reduced basis B = U * R0!
                for (int r = 0; r < 4; r++) {
                    for (int j = 0; j < 4; j++) {
                        mpz_set_ui(B[r][j], 0);
                        for (int k = 0; k < 4; k++) {
                            fmpz_get_mpz(tmp1, fmpz_mat_entry(U, r, k));
                            mpz_addmul(B[r][j], tmp1, R0[k][j]);
                        }
                    }
                }
                for(int i=0;i<4;i++) for(int j=0;j<4;j++) mpz_clear(R0[i][j]);

                // Test ~80 short linear combinations of B[0..3]!
                static const int COMBOS[][4] = {
                    {1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1},
                    {1,1,0,0},{1,-1,0,0},{1,0,1,0},{1,0,-1,0},{1,0,0,1},{1,0,0,-1},
                    {0,1,1,0},{0,1,-1,0},{0,1,0,1},{0,1,0,-1},{0,0,1,1},{0,0,1,-1},
                    {2,1,0,0},{2,-1,0,0},{1,2,0,0},{1,-2,0,0},{2,0,1,0},{2,0,-1,0},
                    {1,1,1,0},{1,1,-1,0},{1,-1,1,0},{1,-1,-1,0},{1,1,0,1},{1,1,0,-1},
                    {1,-1,0,1},{1,-1,0,-1},{1,0,1,1},{1,0,1,-1},{1,0,-1,1},{1,0,-1,-1},
                    {0,1,1,1},{0,1,1,-1},{0,1,-1,1},{0,1,-1,-1},
                    {1,1,1,1},{1,1,1,-1},{1,1,-1,1},{1,1,-1,-1},{1,-1,1,1},{1,-1,1,-1},{1,-1,-1,1},{1,-1,-1,-1},
                    {2,1,1,0},{2,1,-1,0},{2,-1,1,0},{2,-1,-1,0},{2,1,0,1},{2,1,0,-1},{2,-1,0,1},{2,-1,0,-1},
                    {1,2,1,0},{1,2,-1,0},{1,-2,1,0},{1,-2,-1,0},{3,1,0,0},{3,-1,0,0},{1,3,0,0},{1,-3,0,0}
                };
                int n_comb = (int)(sizeof(COMBOS) / sizeof(COMBOS[0]));
                for (int ci = 0; ci < n_comb && !found_flag.load(std::memory_order_relaxed); ci++) {
                    mpz_set_ui(c0,0); mpz_set_ui(c1,0); mpz_set_ui(d0,0); mpz_set_ui(d1,0);
                    for (int k = 0; k < 4; k++) {
                        int m = COMBOS[ci][k];
                        if (m == 0) continue;
                        mpz_addmul_si_h(c0, B[k][0], m);
                        mpz_addmul_si_h(c1, B[k][1], m);
                        mpz_addmul_si_h(d0, B[k][2], m);
                        mpz_addmul_si_h(d1, B[k][3], m);
                    }
                    if ((mpz_sgn(c0)==0 && mpz_sgn(c1)==0) || (mpz_sgn(d0)==0 && mpz_sgn(d1)==0)) continue;
                    // Compute exact N_g(a0, a1)
                    mpz_mul(tmp1, c0, c0); mpz_mul(tmp2, c1, c1); mpz_mul_ui(tmp3, tmp2, 7); mpz_add(a02_0, tmp1, tmp3);
                    mpz_mul(tmp1, c0, c1); mpz_mul_ui(tmp1, tmp1, 2); mpz_add(a02_1, tmp1, tmp2);
                    mpz_mul(tmp1, d0, d0); mpz_mul(tmp2, d1, d1); mpz_mul_ui(tmp3, tmp2, 7); mpz_add(a12_0, tmp1, tmp3);
                    mpz_mul(tmp1, d0, d1); mpz_mul_ui(tmp1, tmp1, 2); mpz_add(a12_1, tmp1, tmp2);
                    mpz_mul_si(t0v, a12_0, 17); mpz_addmul_si_h(t0v, a12_1, -35);
                    mpz_mul_si(t1v, a12_1, 12); mpz_addmul_si_h(t1v, a12_0, -5);
                    mpz_set(g0, a02_0); mpz_submul(g0, x_mpz, t0v);
                    mpz_set(g1, a02_1); mpz_submul(g1, x_mpz, t1v);
                    mpz_mul(tmp1, g0, g0); mpz_mul(tmp2, g0, g1); mpz_mul(tmp3, g1, g1);
                    mpz_add(ng, tmp1, tmp2); mpz_submul_ui(ng, tmp3, 7); mpz_abs(ng, ng);

                    // Fast batch-64bit trial division by small primes <= 32768 + free prime 56341039!
                    int raw_bits = (int)mpz_sizeinbase(ng, 2);
                    if (tid == 0 && e == my_start && ci == 0) {
                        printf("DIAG_SAMPLE raw_ng_bits=%d\n", raw_bits);
                        fflush(stdout);
                    }
                    while (mpz_divisible_ui_p(ng, 56341039)) mpz_divexact_ui(ng, ng, 56341039);
                    for (const auto &ch : g_prime_chunks) {
                        uint64_t rem = (uint64_t)mpz_fdiv_ui(ng, (unsigned long)ch.prod);
                        if (gcd64(rem, ch.prod) > 1) {
                            for (int pi = 0; pi < ch.cnt; pi++) {
                                uint32_t sp = ch.ps[pi];
                                if (rem % sp == 0) {
                                    do { mpz_divexact_ui(ng, ng, sp); } while (mpz_divisible_ui_p(ng, sp));
                                }
                            }
                        }
                    }
                    // Gate: keep candidates whose cofactor after <= 32768 trial division is <= 262 bits!
                    // (~0.4% of random candidates pass, while ~40% of 2^46-smooth numbers pass!)
                    uint64_t tc = ++tot_tested;
                    if ((int)mpz_sizeinbase(ng, 2) > 262) continue;

                    std::vector<uint64_t> large_facs;
                    if (is_smooth_rec(ng, max_p_bits, rstate, large_facs)) {
                        bool expected = false;
                        if (found_flag.compare_exchange_strong(expected, true)) {
                            double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
                            printf("FOUND_SPLIT e=%llu tested=%llu time=%.2fs\n", (unsigned long long)e, (unsigned long long)tc, el);
                            gmp_printf("C0=%Zd\nC1=%Zd\nD0=%Zd\nD1=%Zd\n", c0, c1, d0, d1);
                            printf("LARGE_FACS=");
                            std::sort(large_facs.begin(), large_facs.end());
                            for (size_t fi = 0; fi < large_facs.size(); fi++) {
                                printf("%s%llu", fi ? "," : "", (unsigned long long)large_facs[fi]);
                            }
                            printf("\n");
                            fflush(stdout);
                        }
                    }
                }
            }
            Fp4 nxt;
            fp4_mul(nxt, cur, gT);
            cur = nxt;
        }
        mpz_clear(mu0); mpz_clear(mu1); mpz_clear(m7); mpz_clear(m01);
        mpz_clear(e0); mpz_clear(e1); mpz_clear(e2); mpz_clear(e3);
        for(int i=0;i<4;i++) for(int j=0;j<4;j++) mpz_clear(B[i][j]);
        mpz_clear(c0); mpz_clear(c1); mpz_clear(d0); mpz_clear(d1);
        mpz_clear(a02_0); mpz_clear(a02_1); mpz_clear(a12_0); mpz_clear(a12_1);
        mpz_clear(t0v); mpz_clear(t1v); mpz_clear(g0); mpz_clear(g1); mpz_clear(ng);
        mpz_clear(tmp1); mpz_clear(tmp2); mpz_clear(tmp3); mpz_clear(x_mpz);
        fmpz_mat_clear(M); fmpz_mat_clear(U);
        flint_randclear(rstate);
    }
    if (!found_flag.load()) {
        printf("NOT_FOUND tested=%llu\n", (unsigned long long)tot_tested.load());
    }
    mpz_clear(G_P);
    return 0;
}
'''

@app.function(cpu=16, memory=16384, image=split_image, volumes={"/vol": vol}, timeout=600)
def find_live_initial_splits(round_id: int, qx_hex: str, qy_hex: str, max_p_bits: int = 40):
    import sympy as sp
    P = 0x33596ba8606bb014d1f9f66e65d97751
    A = 0x33596ba8606bb014d1f9f66e65d9774e
    B = 0x229a572ee5271aecdb2b04ac17a13bb9
    R = 0x33596ba8606bb01544a140ea0926d901
    GX = 0x04
    GY = 0x19e86a464e2088c96dec50506c955514
    X_PARAM = -8261653936315654576
    OMEGA4 = P % R

    # Exact F_{p^2}, F_{p^4}, Tate pairing
    def fp2_add(a, b): return ((a[0]+b[0])%P, (a[1]+b[1])%P)
    def fp2_sub(a, b): return ((a[0]-b[0])%P, (a[1]-b[1])%P)
    def fp2_neg(a): return ((-a[0])%P, (-a[1])%P)
    def fp2_mul(a, b): return ((a[0]*b[0]+7*a[1]*b[1])%P, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1])%P)
    def fp2_conj(a): return ((a[0]+a[1])%P, (-a[1])%P)
    def fp2_inv(a):
        n = (a[0]*a[0]+a[0]*a[1]-7*a[1]*a[1])%P; inv = pow(n,-1,P); c = fp2_conj(a)
        return ((c[0]*inv)%P, (c[1]*inv)%P)
    def fp2_pow(a, e):
        res = (1,0); b = (a[0]%P, a[1]%P)
        while e:
            if e & 1: res = fp2_mul(res, b)
            b = fp2_mul(b, b); e >>= 1
        return res
    XTAU0 = ((X_PARAM*17)%P, (X_PARAM*(-5))%P)
    EPS = (2, 1)
    def fp4_add(u, v): return (fp2_add(u[0], v[0]), fp2_add(u[1], v[1]))
    def fp4_sub(u, v): return (fp2_sub(u[0], v[0]), fp2_sub(u[1], v[1]))
    def fp4_mul(u, v):
        return (fp2_add(fp2_mul(u[0], v[0]), fp2_mul(fp2_mul(u[1], v[1]), XTAU0)),
                fp2_add(fp2_mul(u[0], v[1]), fp2_mul(u[1], v[0])))
    def fp4_inv(u):
        d = fp2_sub(fp2_mul(u[0], u[0]), fp2_mul(XTAU0, fp2_mul(u[1], u[1])))
        id_ = fp2_inv(d)
        return (fp2_mul(u[0], id_), fp2_mul(fp2_neg(u[1]), id_))
    def fp4_pow(u, e):
        res = ((1,0),(0,0)); b = u
        while e:
            if e & 1: res = fp4_mul(res, b)
            b = fp4_mul(b, b); e >>= 1
        return res
    def fp4_frob(u): return (fp2_conj(u[0]), fp2_neg(fp2_mul(EPS, fp2_conj(u[1]))))
    def fp2_sqrt(v):
        if v == (0,0): return (0,0)
        if fp2_pow(v, (P*P-1)//2) != (1,0): return None
        q = P*P-1; s = 0
        while (q & 1) == 0: q >>= 1; s += 1
        c = fp2_pow(XTAU0, q); t = fp2_pow(v, q); r_v = fp2_pow(v, (q+1)//2); m = s
        while t != (1,0):
            tt = t; i = 0
            while tt != (1,0): tt = fp2_mul(tt, tt); i += 1
            b = c
            for _ in range(m - i - 1): b = fp2_mul(b, b)
            r_v = fp2_mul(r_v, b); c = fp2_mul(b, b); t = fp2_mul(t, c); m = i
        return r_v
    inv_xtau = fp2_inv(XTAU0)
    R_X = R_Y = None
    for k in range(1, 200):
        x2 = (k, 1)
        rhs = fp2_add(fp2_add(fp2_mul(fp2_mul(x2, x2), x2), fp2_mul((A,0), x2)), (B,0))
        y2 = fp2_sqrt(fp2_mul(rhs, inv_xtau))
        if y2 is not None: R_X, R_Y = (x2, (0,0)), ((0,0), y2); break

    def tate_pairing(P_fp):
        Tx, Ty = P_fp; Px, Py = P_fp
        f_num = ((1,0),(0,0)); f_den = ((1,0),(0,0))
        for bit in bin(R)[3:]:
            lam = ((3*Tx*Tx+A)*pow(2*Ty,-1,P))%P
            t_line = fp4_sub(fp4_sub(R_Y, ((Ty,0),(0,0))), fp4_mul(((lam,0),(0,0)), fp4_sub(R_X, ((Tx,0),(0,0)))))
            Tx_n = (lam*lam-2*Tx)%P; Ty_n = (lam*(Tx-Tx_n)-Ty)%P
            v_line = fp4_sub(R_X, ((Tx_n,0),(0,0)))
            f_num = fp4_mul(fp4_mul(f_num, f_num), t_line); f_den = fp4_mul(fp4_mul(f_den, f_den), v_line)
            Tx, Ty = Tx_n, Ty_n
            if bit == "1":
                if Tx == Px and (Ty + Py) % P == 0:
                    f_num = fp4_mul(f_num, fp4_sub(R_X, ((Tx,0),(0,0))))
                    Tx, Ty = None, None
                else:
                    lam = ((Py-Ty)*pow(Px-Tx,-1,P))%P
                    c_line = fp4_sub(fp4_sub(R_Y, ((Ty,0),(0,0))), fp4_mul(((lam,0),(0,0)), fp4_sub(R_X, ((Tx,0),(0,0)))))
                    Tx_n = (lam*lam-Tx-Px)%P; Ty_n = (lam*(Tx-Tx_n)-Ty)%P
                    v_line = fp4_sub(R_X, ((Tx_n,0),(0,0)))
                    f_num = fp4_mul(f_num, c_line); f_den = fp4_mul(f_den, v_line)
                    Tx, Ty = Tx_n, Ty_n
        val = fp4_mul(f_num, fp4_inv(f_den))
        val_easy = fp4_mul(fp4_frob(fp4_frob(val)), fp4_inv(val))
        return fp4_pow(val_easy, (P*P + 1) // R)

    G = (GX, GY)
    Q = (int(qx_hex, 16), int(qy_hex, 16))
    assert (Q[1]**2 - (Q[0]**3 + A*Q[0] + B)) % P == 0, "Q not on curve!"
    g_T = tate_pairing(G)
    h_T = tate_pairing(Q)
    assert fp4_pow(g_T, R) == ((1,0),(0,0)) and fp4_pow(h_T, R) == ((1,0),(0,0))
    assert fp4_frob(g_T) == fp4_pow(g_T, OMEGA4) and fp4_frob(h_T) == fp4_pow(h_T, OMEGA4)

    with open("/tmp/splitter.cpp", "w") as f:
        f.write(CPP_SPLITTER)
    rc = subprocess.run(["g++", "-O3", "-fopenmp", "/tmp/splitter.cpp", "-lflint", "-lgmp", "-o", "/tmp/splitter"],
                        capture_output=True, text=True)
    if rc.returncode != 0:
        return {"error": rc.stderr + rc.stdout}

    def run_split(name, tgt_el, e_start):
        out = ""
        for chunk_i in range(8):
            cur_st = e_start + chunk_i * 150000
            cmd = [
                "/tmp/splitter", hex(P)[2:],
                hex(g_T[0][0])[2:], hex(g_T[0][1])[2:], hex(g_T[1][0])[2:], hex(g_T[1][1])[2:],
                hex(tgt_el[0][0])[2:], hex(tgt_el[0][1])[2:], hex(tgt_el[1][0])[2:], hex(tgt_el[1][1])[2:],
                str(max_p_bits), str(cur_st), "150000"
            ]
            out = subprocess.check_output(cmd, text=True)
            print(f"=== SPLIT {name} (chunk {chunk_i}, start={cur_st}) ===\n{out}", flush=True)
            if "FOUND_SPLIT" in out:
                break
        assert "FOUND_SPLIT" in out, f"Split {name} not found in 1.2M e's!"
        kv = {}
        for ln in out.splitlines():
            if ln.startswith("FOUND_SPLIT"):
                kv["e"] = int(ln.split("e=")[1].split()[0])
            elif "=" in ln:
                k, v = ln.split("=", 1)
                kv[k] = v
        c0, c1, d0, d1 = int(kv["C0"]), int(kv["C1"]), int(kv["D0"]), int(kv["D1"])
        # Exact Python verification of congruence & full factorization!
        z = fp4_mul(tgt_el, fp4_pow(g_T, kv["e"]))
        el = ((c0 % P, c1 % P), (d0 % P, d1 % P))
        # Check el^{(p^4-1)/r} == z^{(p^4-1)/r} == z^{p^4-1/r}? Wait: z in G_T has z^R == 1!
        # Let EXP_GT = (P^4 - 1) // R, verify phi(el) == z^{EXP_GT}!!
        # Wait: el == d * (mu + X) = (d / z1) * z (mod p), and d/z1 in F_{p^2}^* is killed by p^2-1 | EXP_GT!
        # So el^{EXP_GT} == z^{EXP_GT}!! Let's assert that directly!
        exp_easy_el = fp4_mul(fp4_frob(fp4_frob(el)), fp4_inv(el))
        phi_el = fp4_pow(exp_easy_el, (P*P + 1) // R)
        exp_easy_z = fp4_mul(fp4_frob(fp4_frob(z)), fp4_inv(z))
        phi_z = fp4_pow(exp_easy_z, (P*P + 1) // R)
        assert phi_el == phi_z, f"phi(el) != phi(z) for {name}!"

        a0_2_0 = c0*c0 + 7*c1*c1; a0_2_1 = 2*c0*c1 + c1*c1
        a1_2_0 = d0*d0 + 7*d1*d1; a1_2_1 = 2*d0*d1 + d1*d1
        t0 = 17*a1_2_0 - 35*a1_2_1; t1 = 17*a1_2_1 - 5*a1_2_0 - 5*a1_2_1
        g0 = a0_2_0 - X_PARAM*t0; g1 = a0_2_1 - X_PARAM*t1
        ng = abs(g0*g0 + g0*g1 - 7*g1*g1)
        facs = sp.factorint(ng)
        mx_p = max(facs.keys())
        assert mx_p <= (1 << max_p_bits) or mx_p == 56341039, f"Unfactored prime {mx_p} > 2^{max_p_bits}!"
        return {
            "e": kv["e"], "c0": c0, "c1": c1, "d0": d0, "d1": d1,
            "ng_bits": ng.bit_length(),
            "factors": {str(k): v for k, v in facs.items()},
            "gt_primes_above_2_23": sorted([k for k in facs if k > (1<<23) and k != 56341039]),
        }

    # For g_T, target = 1 so tgt * g_T^e = g_T^e!
    res_g = run_split("g_T", ((1,0),(0,0)), 1000)
    res_h = run_split("h_T", h_T, 1000)
    result = {
        "round": round_id, "qx_hex": qx_hex, "qy_hex": qy_hex,
        "g_split": res_g, "h_split": res_h,
    }
    with open(f"/vol/phase_b_splits_r{round_id}.json", "w") as f:
        json.dump(result, f, indent=2)
    vol.commit()
    return result

@app.local_entrypoint()
def main(max_p_bits: int = 46):
    req = urllib.request.Request("https://ecdlp.live/api/curve/mnt4-126", headers={"User-Agent": "curl/8.0"})
    with urllib.request.urlopen(req, timeout=10) as resp:
        info = json.loads(resp.read().decode())
    round_id = info["beacon"]["round"]
    qx_hex = info["curve"]["publicKey"]["xHex"]
    qy_hex = info["curve"]["publicKey"]["yHex"]
    print(f"Live MNT4-126 round={round_id} Q=({qx_hex}, {qy_hex}) | solving 2^{max_p_bits}-smooth splits on 16-core CPU...")
    res = find_live_initial_splits.remote(round_id, qx_hex, qy_hex, max_p_bits)
    print(json.dumps(res, indent=2))
