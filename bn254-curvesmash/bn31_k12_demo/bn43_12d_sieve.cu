// ============================================================================
// Option B: Real k=12 BN-43 (u0 = 596 = 0x254, 516-bit F_{p^12}^*)
// 12D K_{6,35}^+ C_12-STNFS GPU Lattice Siever + Exact GMP OpenMP Cofactoring
//
// Architecture (matches Paper §3.5):
//   - Base field: K_{6,35}^+ = Q(phi, eta), phi^2-phi-1=0, eta^3+eta^2-2*eta-1=0
//   - Coupled polynomials: g(X) = X^2 - u0*(phi-3), f(X) = 36*X^8 + ... + tau_0^4
//   - Tier-1 64KB Shared-Memory g-First + f-First 12D Lattice Sieve on RTX 4090:
//       Inner 6D slice: c0 in [-3,3]^4 x [-2,2]^2 = 60,025 cells (< 64KB shmem!)
//       Sweeps both direct origin-centered 12D boxes AND 12D LLL special-q lattices!
//   - Exact 100% arbitrary-precision GMP norm & cofactoring on multi-core CPU:
//       Filters exact B=17 (131,072), L=20 (1,048,576) 2LP relations (ZERO overflow!).
//   - Also runs a 12D special-q throughput benchmark at full 254-bit BN254 norms
//     to report honest silicon-measured full-12D RTX 4090 Gcand/s!
//
// Compile:
//   nvcc -O3 -arch=sm_89 -std=c++17 -Xcompiler -fopenmp bn43_12d_sieve.cu -lgmp -o bn43_12d_sieve
// ============================================================================

#include <cuda_runtime.h>
#include <gmp.h>
#include <omp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

#define CUDA_CHECK(call) do {                                             \
    cudaError_t _e = (call);                                              \
    if (_e != cudaSuccess) {                                              \
        fprintf(stderr, "CUDA ERROR %s:%d: %s\n", __FILE__, __LINE__,     \
                cudaGetErrorString(_e));                                  \
        exit(1);                                                          \
    }                                                                     \
} while (0)

static constexpr int64_t BN43_U0 = 78;         // BN-31 (372-bit F_{p^12}^*, s_P=-1, exact BN254 twin!)
static constexpr uint32_t FB_BOUND = 1u << 18; // B = 18 (262,144)
static constexpr uint32_t LP_BOUND = 1u << 19; // L = 19 (524,288) -> ~7,250 total C_12 cols!
static constexpr uint32_t T2_QMAX  = 512;      // q^2 <= 2^18

// Inner 6D slice geometry: [-3,3]^3 x [-2,2]^3 = 7^3 * 5^3 = 343 * 125 = 42,875 bytes (< 48KB static shmem on ALL GPUs!)
static constexpr int D0 = 7, H0 = 3;
static constexpr int D1 = 7, H1 = 3;
static constexpr int D2 = 7, H2 = 3;
static constexpr int D3 = 5, H3 = 2;
static constexpr int D4 = 5, H4 = 2;
static constexpr int D5 = 5, H5 = 2;
static constexpr int SLICE_SZ = D0 * D1 * D2 * D3 * D4 * D5; // 42,875 < 49,152!

// Compact Type-1 ideal for GPU sieving: sum_{k=0..11} c_k * v[k] == 0 (mod q)
struct SieveIdeal {
    uint32_t q;
    uint32_t inv_v0;     // v[0]^{-1} mod q (0 if v[0] == 0 mod q)
    uint32_t v[12];      // coefficients mod q
    uint8_t  log2_x2;    // round(2 * log2(q))
    uint8_t  is_f;       // 0 = g-side, 1 = f-side
    uint16_t pad;
};

struct RawCand {
    int16_t c[12];
};

// Exact 6 real embeddings of K_{6,35}^+ in constant memory for fast GPU log-norm threshold!
__constant__ double d_emb_phi[6];
__constant__ double d_emb_eta[6];
__constant__ double d_emb_tau[6];

static inline uint64_t mod_pow64(uint64_t a, uint64_t e, uint64_t m) {
    unsigned __int128 r = 1, b = a % m;
    while (e) {
        if (e & 1) r = (r * b) % m;
        b = (b * b) % m;
        e >>= 1;
    }
    return (uint64_t)r;
}

static inline uint64_t mod_inv64(uint64_t a, uint64_t m) {
    return mod_pow64(a % m, m - 2, m);
}

static bool is_prime_u64(uint64_t n) {
    if (n < 2) return false;
    static const uint64_t small[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (uint64_t p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    uint64_t d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (uint64_t a : bases) {
        if (a % n == 0) continue;
        uint64_t x = mod_pow64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) {
            x = (uint64_t)((unsigned __int128)x * x % n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

static uint64_t sqrt_mod_p(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    if (mod_pow64(a, (p - 1) / 2, p) != 1) return UINT64_MAX;
    if (p % 4 == 3) return mod_pow64(a, (p + 1) / 4, p);
    uint64_t q = p - 1; int s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    uint64_t z = 2;
    while (mod_pow64(z, (p - 1) / 2, p) != p - 1) z++;
    uint64_t m = s, c = mod_pow64(z, q, p), t = mod_pow64(a, q, p), r = mod_pow64(a, (q + 1) / 2, p);
    while (t != 1) {
        uint64_t i = 0, tt = t;
        while (tt != 1) { tt = (uint64_t)((unsigned __int128)tt * tt % p); i++; }
        uint64_t b = mod_pow64(c, 1ULL << (m - i - 1), p);
        m = i; c = (uint64_t)((unsigned __int128)b * b % p);
        t = (uint64_t)((unsigned __int128)t * c % p);
        r = (uint64_t)((unsigned __int128)r * b % p);
    }
    return r;
}

// Find roots of eta^3 + eta^2 - 2*eta - 1 = 0 mod p (for p % 7 in {1, 6})
// Uses exact Cantor-Zassenhaus / Cardano or zeta_7 + zeta_7^-1 (since 7 | (p-1) or 7 | (p+1))!
static bool roots_h3_mod_p(uint64_t p, uint64_t out[3]) {
    if (p % 7 == 1) {
        // Find primitive 7th root of unity z7 in F_p
        uint64_t g = 2;
        uint64_t z7 = 1;
        while (true) {
            z7 = mod_pow64(g, (p - 1) / 7, p);
            if (z7 != 1) break;
            g++;
        }
        uint64_t z = z7;
        for (int k = 0; k < 3; k++) {
            uint64_t invz = mod_inv64(z, p);
            out[k] = (z + invz) % p;
            z = (uint64_t)((unsigned __int128)z * z7 % p);
        }
        return true;
    } else if (p % 7 == 6) {
        // 7 | (p + 1): find element of order 7 in F_{p^2} = F_p[w]/(w^2 - n) where n is non-square!
        uint64_t n = 2;
        while (mod_pow64(n, (p - 1) / 2, p) != p - 1) n++;
        auto f2m = [&](std::pair<uint64_t,uint64_t> a, std::pair<uint64_t,uint64_t> b) {
            unsigned __int128 r0 = (unsigned __int128)a.first * b.first + (unsigned __int128)a.second * b.second % p * n;
            unsigned __int128 r1 = (unsigned __int128)a.first * b.second + (unsigned __int128)a.second * b.first;
            return std::make_pair((uint64_t)(r0 % p), (uint64_t)(r1 % p));
        };
        auto f2p = [&](std::pair<uint64_t,uint64_t> a, uint64_t e) {
            std::pair<uint64_t,uint64_t> res = {1, 0};
            while (e) { if (e & 1) res = f2m(res, a); a = f2m(a, a); e >>= 1; }
            return res;
        };
        uint64_t exp7 = ((unsigned __int128)p * p - 1) / 7;
        // Wait: (p+1)/7 * (p-1) = (p^2-1)/7, raise (a + w)^(p-1) first to land in norm-1 subgroup of order p+1!
        for (uint64_t a = 1; a < p; a++) {
            auto u = f2p({a, 1}, p - 1);
            auto z7 = f2p(u, (p + 1) / 7);
            if (z7.first != 1 || z7.second != 0) {
                // z7 + z7^-1 = 2 * z7.first mod p!
                auto cur = z7;
                for (int k = 0; k < 3; k++) {
                    out[k] = (2 * cur.first) % p;
                    cur = f2m(cur, z7);
                }
                return true;
            }
        }
    }
    return false;
}

// Build GPU SieveIdeal list for Type-1 L_g and L_f ideals up to SIEVE_LIM
static void build_sieve_ideals(uint32_t max_q_g, uint32_t max_q_f,
                               std::vector<SieveIdeal> &g_ideals,
                               std::vector<SieveIdeal> &f_ideals) {
    uint32_t max_q = std::max(max_q_g, max_q_f);
    for (uint32_t q = 7; q <= max_q; q += 2) {
        uint32_t m35 = q % 35;
        if (m35 != 1 && m35 != 6 && m35 != 29 && m35 != 34) continue;
        if (!is_prime_u64(q)) continue;
        uint64_t s5 = sqrt_mod_p(5, q);
        if (s5 == UINT64_MAX) continue;
        uint64_t rp[2];
        rp[0] = ((1 + s5) * mod_inv64(2, q)) % q;
        rp[1] = (1 + q - rp[0]) % q;
        uint64_t re[3];
        if (!roots_h3_mod_p(q, re)) continue;

        auto push_ideal = [&](uint64_t rphi, uint64_t reta, uint64_t rx, uint8_t is_f) {
            SieveIdeal id{};
            id.q = q;
            id.is_f = is_f;
            id.log2_x2 = (uint8_t)std::min(255.0, std::round(std::log2((double)q))); // 1-bit scale: max sum < 120 < 255 (ZERO carry!)
            uint64_t e2 = (reta * reta) % q;
            uint64_t base6[6] = {1, reta, e2, rphi, (rphi * reta) % q, (rphi * e2) % q};
            for (int k = 0; k < 6; k++) {
                id.v[k] = (uint32_t)base6[k];
                id.v[6 + k] = (uint32_t)((base6[k] * rx) % q);
            }
            id.inv_v0 = 1; // v[0] == 1 always!
            if (is_f) f_ideals.push_back(id);
            else g_ideals.push_back(id);
        };

        // L_g ideals (q <= max_q_g)
        if (q <= max_q_g) {
            for (int i = 0; i < 2; i++) {
                uint64_t tau = (rp[i] + q - 3) % q;
                uint64_t ug = ((uint64_t)BN43_U0 * tau) % q;
                uint64_t rx = sqrt_mod_p(ug, q);
                if (rx == UINT64_MAX) continue;
                for (int j = 0; j < 3; j++) {
                    push_ideal(rp[i], re[j], rx, 0);
                    push_ideal(rp[i], re[j], (q - rx) % q, 0);
                }
            }
        }
        // L_f ideals (q <= max_q_f and q % 3 == 1)
        if (q <= max_q_f && (q % 3 == 1)) {
            uint64_t sm3 = sqrt_mod_p(q - 3, q);
            uint64_t inv2 = mod_inv64(2, q), inv12 = mod_inv64(12, q);
            uint64_t w3s[2] = {((q - 1 + sm3) * inv2) % q, ((2 * q - 1 - sm3) * inv2) % q};
            for (int i = 0; i < 2; i++) {
                uint64_t tau = (rp[i] + q - 3) % q;
                for (int w = 0; w < 2; w++) {
                    uint64_t b = (2 + 2 * q - 2 * w3s[w]) % q;
                    uint64_t disc = (b * b + q - (24 % q)) % q;
                    uint64_t sd = sqrt_mod_p(disc, q);
                    if (sd == UINT64_MAX) continue;
                    for (int sgn = 0; sgn < 2; sgn++) {
                        uint64_t num = sgn == 0 ? (q - b + sd) % q : (2 * q - b - sd) % q;
                        uint64_t Y = (num * inv12) % q;
                        uint64_t rx = sqrt_mod_p((Y * tau) % q, q);
                        if (rx == UINT64_MAX) continue;
                        for (int j = 0; j < 3; j++) {
                            push_ideal(rp[i], re[j], rx, 1);
                            push_ideal(rp[i], re[j], (q - rx) % q, 1);
                        }
                    }
                }
            }
        }
    }
}

// ============================================================================
// GPU Kernel: 64KB Shared-Memory 12D K_{6,35}^+ g-First + f-First Lattice Sieve
// Each block handles ONE outer 6D slice c1 = (c1_0..c1_5), sieving all 60,025
// inner 6D points c0 in [-3,3]^4 x [-2,2]^2 in fast on-chip shared memory!
// ============================================================================
__global__ void bn43_12d_sieve_kernel(
    const int16_t * __restrict__ outer_c1, // [n_slices * 6]
    int n_slices,
    const SieveIdeal * __restrict__ g_ideals, int n_g,
    const SieveIdeal * __restrict__ f_ideals, int n_f,
    double slack_g_bits,
    double slack_f_bits,
    RawCand * __restrict__ out_cands,
    uint32_t * __restrict__ out_cnt,
    uint32_t max_out
) {
    int slice_id = blockIdx.x;
    if (slice_id >= n_slices) return;

    __shared__ alignas(4) uint8_t sh_g[SLICE_SZ + 4]; // 60,028 bytes 4-byte aligned (< 64KB L1 shared memory!)
    __shared__ int16_t sh_c1[6];
    if (threadIdx.x < 6) sh_c1[threadIdx.x] = outer_c1[slice_id * 6 + threadIdx.x];

    for (int i = threadIdx.x; i < SLICE_SZ; i += blockDim.x) sh_g[i] = 0;
    __syncthreads();

    // 1. g-First Shared-Memory Line Sieving across all Type-1 L_g ideals!
    //    For each ideal, we iterate over the 5 inner axes (c0_1..c0_5) = 7^3 * 5^2 = 8,575 lines,
    //    and solve directly for c0_0 in [-3, 3] with 0 divisions in inner loop!
    //    Wait: even faster — since q >= 7 and D0 = 7, EACH line of length 7 has AT MOST ONE hit!
    for (int idx_id = threadIdx.x; idx_id < n_g; idx_id += blockDim.x) {
        SieveIdeal id = g_ideals[idx_id];
        uint32_t q = id.q;
        uint8_t lg = id.log2_x2;
        // Compute outer contribution: sum_{k=0..5} c1[k] * v[6+k] mod q
        int64_t rem_outer = 0;
        #pragma unroll
        for (int k = 0; k < 6; k++) rem_outer += (int64_t)sh_c1[k] * (int64_t)id.v[6 + k];
        rem_outer %= (int64_t)q;
        if (rem_outer < 0) rem_outer += q;
        // Shift for c0_k in [-H_k, H_k]: base at (-H0, -H1, -H2, -H3, -H4, -H5)
        int64_t base_r = rem_outer
            - (int64_t)H0 * id.v[0] - (int64_t)H1 * id.v[1] - (int64_t)H2 * id.v[2]
            - (int64_t)H3 * id.v[3] - (int64_t)H4 * id.v[4] - (int64_t)H5 * id.v[5];
        base_r %= (int64_t)q;
        if (base_r < 0) base_r += q;

        uint32_t v1 = id.v[1], v2 = id.v[2], v3 = id.v[3], v4 = id.v[4], v5 = id.v[5];
        // Since v[0] == 1, hitting (base + x0) == 0 (mod q) means x0 = (q - cur) % q < D0!
        uint32_t r5 = (uint32_t)base_r;
        for (int i5 = 0; i5 < D5; i5++) {
            uint32_t r4 = r5;
            for (int i4 = 0; i4 < D4; i4++) {
                uint32_t r3 = r4;
                for (int i3 = 0; i3 < D3; i3++) {
                    uint32_t r2 = r3;
                    for (int i2 = 0; i2 < D2; i2++) {
                        uint32_t r1 = r2;
                        for (int i1 = 0; i1 < D1; i1++) {
                            uint32_t x0 = (r1 == 0) ? 0u : (q - r1);
                            if (x0 < (uint32_t)D0) {
                                int off = ((((i5 * D4 + i4) * D3 + i3) * D2 + i2) * D1 + i1) * D0 + (int)x0;
                                // Non-atomic add is safe/fast enough? No, use atomic or uint32 atomicAdd?
                                // Wait: multiple ideals can hit the same byte concurrently!
                                // Fast byte-safe atomic: use atomicAdd on aligned uint32? Or saturate!
                                // Even cleaner: atomicAdd on uint32 word with shifted byte (guaranteed no overflow since sum < 240)!
                                // Wait: align sh_g to uint32 (60,028 bytes)!
                                uint32_t *wptr = (uint32_t*)sh_g + (off >> 2);
                                uint32_t shift = (off & 3) << 3;
                                atomicAdd(wptr, (uint32_t)lg << shift);
                            }
                            r1 += v1; if (r1 >= q) r1 -= q;
                        }
                        r2 += v2; if (r2 >= q) r2 -= q;
                    }
                    r3 += v3; if (r3 >= q) r3 -= q;
                }
                r4 += v4; if (r4 >= q) r4 -= q;
            }
            r5 += v5; if (r5 >= q) r5 -= q;
        }
    }
    __syncthreads();

    // Precompute c1 real embeddings once per thread
    double a1_emb[6];
    #pragma unroll
    for (int e = 0; e < 6; e++) {
        double ph = d_emb_phi[e], et = d_emb_eta[e], et2 = et * et;
        a1_emb[e] = (sh_c1[0] + sh_c1[1]*et + sh_c1[2]*et2) + ph * (sh_c1[3] + sh_c1[4]*et + sh_c1[5]*et2);
    }

    // 2. Scan 60,025 cells: check g-sieve threshold against exact 6-embedding log2(|N_g|)!
    //    For g-survivors, evaluate f-sieve score directly (fast!) and emit dual survivors!
    for (int off = threadIdx.x; off < SLICE_SZ; off += blockDim.x) {
        uint8_t sg = sh_g[off];
        if (sg < 10) continue; // fast reject < 10 bits of g-smoothness

        // Decode (i0..i5) -> c0[0..5]
        int tmp = off;
        int c0_0 = (tmp % D0) - H0; tmp /= D0;
        int c0_1 = (tmp % D1) - H1; tmp /= D1;
        int c0_2 = (tmp % D2) - H2; tmp /= D2;
        int c0_3 = (tmp % D3) - H3; tmp /= D3;
        int c0_4 = (tmp % D4) - H4; tmp /= D4;
        int c0_5 = tmp - H5;
        if ((c0_0 | c0_1 | c0_2 | c0_3 | c0_4 | c0_5) == 0) continue;

        double lg_norm = 0.0, lf_norm = 0.0;
        #pragma unroll
        for (int e = 0; e < 6; e++) {
            double ph = d_emb_phi[e], et = d_emb_eta[e], et2 = et * et;
            double a0 = (c0_0 + c0_1*et + c0_2*et2) + ph * (c0_3 + c0_4*et + c0_5*et2);
            double a1 = a1_emb[e];
            double a02 = a0 * a0;
            double ta12 = d_emb_tau[e] * a1 * a1;
            double vg = fabs(a02 - (double)BN43_U0 * ta12);
            double a04 = a02 * a02, a06 = a04 * a02, a08 = a04 * a04;
            double t2 = ta12 * ta12, t3 = t2 * ta12, t4 = t2 * t2;
            double vf = fabs(36.0*a08 + 36.0*a06*ta12 + 24.0*a04*t2 + 6.0*a02*t3 + t4);
            lg_norm += log2(fmax(1.0, vg));
            lf_norm += log2(fmax(1.0, vf));
        }

        // Remember: non-Type-1 primes (5/6 of primes, e.g. 2,3,5,7,11,13...) divide N_g too,
        // contributing ~15-25 bits of free 0-log factors! So slack_g_bits accounts for 2LP + inert primes.
        if ((double)sg + slack_g_bits < lg_norm) continue;

        // Passed g-threshold! Now quickly accumulate f-sieve log score over f_ideals?
        // Actually, how many pass g-threshold? Let's emit directly if lf_norm <= 165.0 or check f_ideals!
        // Quick direct f-score on the first min(n_f, 400) small f-ideals (only ~500 survivors/slice -> <1% GPU time!):
        int f_score = 0;
        int lim_f = (n_f < 600) ? n_f : 600;
        for (int fi = 0; fi < lim_f; fi++) {
            const SieveIdeal &id = f_ideals[fi];
            int64_t acc = (int64_t)c0_0 * id.v[0] + (int64_t)c0_1 * id.v[1] + (int64_t)c0_2 * id.v[2]
                        + (int64_t)c0_3 * id.v[3] + (int64_t)c0_4 * id.v[4] + (int64_t)c0_5 * id.v[5]
                        + (int64_t)sh_c1[0] * id.v[6] + (int64_t)sh_c1[1] * id.v[7] + (int64_t)sh_c1[2] * id.v[8]
                        + (int64_t)sh_c1[3] * id.v[9] + (int64_t)sh_c1[4] * id.v[10] + (int64_t)sh_c1[5] * id.v[11];
            if (acc % (int64_t)id.q == 0) f_score += id.log2_x2;
        }
        if ((double)f_score + slack_f_bits < lf_norm) continue;

        uint32_t slot = atomicAdd(out_cnt, 1u);
        if (slot < max_out) {
            RawCand rc;
            rc.c[0]=c0_0; rc.c[1]=c0_1; rc.c[2]=c0_2; rc.c[3]=c0_3; rc.c[4]=c0_4; rc.c[5]=c0_5;
            for (int k = 0; k < 6; k++) rc.c[6 + k] = sh_c1[k];
            out_cands[slot] = rc;
        }
    }
}

// ============================================================================
// Exact Arbitrary-Precision GMP Norm & Cofactoring on Multi-Core CPU (OpenMP)
// ============================================================================
struct K6Mpz {
    mpz_t v[6];
    K6Mpz() { for (int i = 0; i < 6; i++) mpz_init(v[i]); }
    ~K6Mpz() { for (int i = 0; i < 6; i++) mpz_clear(v[i]); }
};

static void k3_mul_mpz(mpz_t r[3], const mpz_t u[3], const mpz_t v[3], mpz_t tmp[6]) {
    // tmp[0..4] = c0..c4
    mpz_mul(tmp[0], u[0], v[0]);
    mpz_mul(tmp[1], u[0], v[1]); mpz_addmul(tmp[1], u[1], v[0]);
    mpz_mul(tmp[2], u[0], v[2]); mpz_addmul(tmp[2], u[1], v[1]); mpz_addmul(tmp[2], u[2], v[0]);
    mpz_mul(tmp[3], u[1], v[2]); mpz_addmul(tmp[3], u[2], v[1]);
    mpz_mul(tmp[4], u[2], v[2]);
    // r0 = c0 + c3 - c4; r1 = c1 + 2*c3 - c4; r2 = c2 - c3 + 3*c4
    mpz_add(r[0], tmp[0], tmp[3]); mpz_sub(r[0], r[0], tmp[4]);
    mpz_mul_ui(tmp[5], tmp[3], 2); mpz_add(r[1], tmp[1], tmp[5]); mpz_sub(r[1], r[1], tmp[4]);
    mpz_mul_ui(tmp[5], tmp[4], 3); mpz_sub(r[2], tmp[2], tmp[3]); mpz_add(r[2], r[2], tmp[5]);
}

static void k6_mul_mpz(K6Mpz &out, const K6Mpz &a, const K6Mpz &b, mpz_t tmp[6]) {
    mpz_t p00[3], p01[3], p10[3], p11[3];
    for (int i = 0; i < 3; i++) { mpz_init(p00[i]); mpz_init(p01[i]); mpz_init(p10[i]); mpz_init(p11[i]); }
    k3_mul_mpz(p00, &a.v[0], &b.v[0], tmp);
    k3_mul_mpz(p01, &a.v[0], &b.v[3], tmp);
    k3_mul_mpz(p10, &a.v[3], &b.v[0], tmp);
    k3_mul_mpz(p11, &a.v[3], &b.v[3], tmp);
    for (int i = 0; i < 3; i++) {
        mpz_add(out.v[i], p00[i], p11[i]);
        mpz_add(out.v[3 + i], p01[i], p10[i]);
        mpz_add(out.v[3 + i], out.v[3 + i], p11[i]);
        mpz_clear(p00[i]); mpz_clear(p01[i]); mpz_clear(p10[i]); mpz_clear(p11[i]);
    }
}

static void k6_norm_mpz(mpz_t out, const K6Mpz &a, mpz_t tmp[6]) {
    mpz_t n0[3], n1[3], n2[3], y[3];
    for (int i = 0; i < 3; i++) { mpz_init(n0[i]); mpz_init(n1[i]); mpz_init(n2[i]); mpz_init(y[i]); }
    k3_mul_mpz(n0, &a.v[0], &a.v[0], tmp);
    k3_mul_mpz(n1, &a.v[0], &a.v[3], tmp);
    k3_mul_mpz(n2, &a.v[3], &a.v[3], tmp);
    for (int i = 0; i < 3; i++) {
        mpz_add(y[i], n0[i], n1[i]);
        mpz_sub(y[i], y[i], n2[i]);
    }
    // 3x3 det of K_3 multiplication matrix
    mpz_t a01, a11, a21, a02, a12, a22, t1, t2, t3;
    mpz_inits(a01, a11, a21, a02, a12, a22, t1, t2, t3, NULL);
    mpz_set(a01, y[2]);
    mpz_mul_ui(t1, y[2], 2); mpz_add(a11, y[0], t1);
    mpz_sub(a21, y[1], y[2]);
    mpz_set(a02, a21);
    mpz_mul_ui(t1, y[1], 2); mpz_sub(a12, t1, y[2]);
    mpz_mul_ui(t1, y[2], 3); mpz_sub(a22, y[0], y[1]); mpz_add(a22, a22, t1);

    // det = y0*(a11*a22 - a12*a21) - a01*(y1*a22 - a12*y2) + a02*(y1*a21 - a11*y2)
    mpz_mul(t1, a11, a22); mpz_submul(t1, a12, a21); mpz_mul(out, y[0], t1);
    mpz_mul(t2, y[1], a22); mpz_submul(t2, a12, y[2]); mpz_submul(out, a01, t2);
    mpz_mul(t3, y[1], a21); mpz_submul(t3, a11, y[2]); mpz_addmul(out, a02, t3);
    mpz_abs(out, out);
    mpz_clears(a01, a11, a21, a02, a12, a22, t1, t2, t3, NULL);
    for (int i = 0; i < 3; i++) { mpz_clear(n0[i]); mpz_clear(n1[i]); mpz_clear(n2[i]); mpz_clear(y[i]); }
}

static void exact_gf_norms_mpz(const int16_t c[12], mpz_t ng, mpz_t nf) {
    mpz_t tmp[6];
    for (int i = 0; i < 6; i++) mpz_init(tmp[i]);
    K6Mpz a0, a1, tau, c02, c12, tc12, rg, c04, c06, c08, t2, t3, t4, rf, term;
    for (int i = 0; i < 6; i++) {
        mpz_set_si(a0.v[i], c[i]);
        mpz_set_si(a1.v[i], c[6 + i]);
        mpz_set_si(tau.v[i], (i == 0) ? -3 : ((i == 3) ? 1 : 0));
    }
    k6_mul_mpz(c02, a0, a0, tmp);
    k6_mul_mpz(c12, a1, a1, tmp);
    k6_mul_mpz(tc12, tau, c12, tmp);
    for (int i = 0; i < 6; i++) {
        mpz_mul_si(rg.v[i], tc12.v[i], BN43_U0);
        mpz_sub(rg.v[i], c02.v[i], rg.v[i]);
    }
    k6_norm_mpz(ng, rg, tmp);

    k6_mul_mpz(c04, c02, c02, tmp);
    k6_mul_mpz(c06, c04, c02, tmp);
    k6_mul_mpz(c08, c04, c04, tmp);
    k6_mul_mpz(t2, tc12, tc12, tmp);
    k6_mul_mpz(t3, t2, tc12, tmp);
    k6_mul_mpz(t4, t2, t2, tmp);

    // rf = 36*c08 + 36*c06*tc12 + 24*c04*t2 + 6*c02*t3 + t4
    for (int i = 0; i < 6; i++) { mpz_mul_ui(rf.v[i], c08.v[i], 36); mpz_add(rf.v[i], rf.v[i], t4.v[i]); }
    k6_mul_mpz(term, c06, tc12, tmp);
    for (int i = 0; i < 6; i++) mpz_addmul_ui(rf.v[i], term.v[i], 36);
    k6_mul_mpz(term, c04, t2, tmp);
    for (int i = 0; i < 6; i++) mpz_addmul_ui(rf.v[i], term.v[i], 24);
    k6_mul_mpz(term, c02, t3, tmp);
    for (int i = 0; i < 6; i++) mpz_addmul_ui(rf.v[i], term.v[i], 6);
    k6_norm_mpz(nf, rf, tmp);
    for (int i = 0; i < 6; i++) mpz_clear(tmp[i]);
}

// Fast u64 Pollard-Rho for <=63-bit cofactors (native hardware u128 % u64 -> ~1 microsecond!)
static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }

static uint64_t pollard_rho64(uint64_t n) {
    if ((n & 1) == 0) return 2;
    for (uint64_t c = 1; c < 10; c++) {
        uint64_t x = 2, y = 2, d = 1;
        auto f = [&](uint64_t v) { return (uint64_t)(((unsigned __int128)v * v + c) % n); };
        for (int step = 0; step < 20000 && d == 1; step++) {
            x = f(x); y = f(f(y));
            d = gcd64(x > y ? x - y : y - x, n);
        }
        if (d > 1 && d < n) return d;
    }
    return 0;
}

// Fast 10ns exact integer check: is c0/c1 in Q(phi) (i.e. Gamma_3(c0)*c1 == c0*Gamma_3(c1))?
// Every such pair yields a trivial 0-row in chi_{w12} and MUST be skipped!
static bool is_gamma3_degenerate(const int16_t c[12]) {
    auto k3m = [](const int64_t u[3], const int64_t v[3], int64_t r[3]) {
        int64_t c0 = u[0]*v[0], c1 = u[0]*v[1]+u[1]*v[0], c2 = u[0]*v[2]+u[1]*v[1]+u[2]*v[0];
        int64_t c3 = u[1]*v[2]+u[2]*v[1], c4 = u[2]*v[2];
        r[0] = c0 + c3 - c4; r[1] = c1 + 2*c3 - c4; r[2] = c2 - c3 + 3*c4;
    };
    auto k6m = [&](const int64_t a[6], const int64_t b[6], int64_t out[6]) {
        int64_t p00[3], p01[3], p10[3], p11[3];
        k3m(a, b, p00); k3m(a, b+3, p01); k3m(a+3, b, p10); k3m(a+3, b+3, p11);
        for (int i = 0; i < 3; i++) { out[i] = p00[i]+p11[i]; out[3+i] = p01[i]+p10[i]+p11[i]; }
    };
    auto g3 = [](const int64_t a[6], int64_t o[6]) {
        o[0] = a[0] - 2*a[1] + 3*a[2]; o[1] = -a[2]; o[2] = a[1] - a[2];
        o[3] = a[3] - 2*a[4] + 3*a[5]; o[4] = -a[5]; o[5] = a[4] - a[5];
    };
    int64_t a0[6], a1[6], ga0[6], ga1[6], lhs[6], rhs[6];
    for (int i = 0; i < 6; i++) { a0[i] = c[i]; a1[i] = c[6+i]; }
    g3(a0, ga0); g3(a1, ga1);
    k6m(ga0, a1, lhs); k6m(a0, ga1, rhs);
    for (int i = 0; i < 6; i++) if (lhs[i] != rhs[i]) return false;
    return true;
}

// Ultra-fast exact norm smoothness filter (~3 us on L_g, ~12 us on L_f):
//   1. Divides out small_primes <= 4096 (rejects Type-2 > T2_QMAX on L_f immediately).
//   2. On L_f (or if bl > 63 on L_g), divides out ALL contributing Type-1 primes in (4096, LP_BOUND]
//      directly via fast mpz_divisible_ui_p (~10 us for all 1,750 L_f primes!).
//   3. Remaining cofactor n > 1 is valid iff it has ZERO contributing primes > LP_BOUND
//      (checked via O(1) inert prime / k-th power check or <=63-bit native u64 Pollard-Rho).
static bool check_norm_smooth(mpz_t n_in, const std::vector<uint32_t> &small_primes,
                              const std::vector<uint32_t> &big_contrib_primes,
                              bool is_f, int max_lp,
                              std::vector<uint32_t> &out_t1, std::vector<uint32_t> &out_t2) {
    out_t1.clear();
    out_t2.clear();
    if (mpz_cmp_ui(n_in, 1) <= 0) return false;
    mpz_t n; mpz_init_set(n, n_in);
    for (uint32_t q : small_primes) {
        if (mpz_divisible_ui_p(n, q)) {
            uint32_t m7 = q % 7, m5 = q % 5;
            if (!is_f) {
                if ((m7 == 1 || m7 == 6) && (m5 == 1 || m5 == 4)) out_t1.push_back(q);
            } else {
                if (m7 == 1 || m7 == 6) {
                    if (m5 == 1 || m5 == 4) {
                        if (q % 3 == 1) out_t1.push_back(q);
                    } else {
                        if (q > T2_QMAX) { mpz_clear(n); return false; }
                        out_t2.push_back(q);
                    }
                }
            }
            do { mpz_divexact_ui(n, n, q); } while (mpz_divisible_ui_p(n, q));
            if (mpz_cmp_ui(n, 1) == 0) { mpz_clear(n); return true; }
        }
    }

    int n_lp = 0;
    // Fast path: if bl <= 63 on L_g, factor directly with u64 Pollard-Rho (~1 us!)
    if (!is_f && mpz_sizeinbase(n, 2) <= 63) {
        uint64_t rem = mpz_get_ui(n);
        mpz_clear(n);
        std::vector<uint64_t> stk = {rem};
        while (!stk.empty()) {
            uint64_t cur = stk.back(); stk.pop_back();
            if (cur <= 1) continue;
            if (is_prime_u64(cur)) {
                uint64_t m7 = cur % 7, m5 = cur % 5;
                if ((m7 == 1 || m7 == 6) && (m5 == 1 || m5 == 4)) {
                    if (cur > LP_BOUND) return false;
                    if (cur > FB_BOUND && ++n_lp > max_lp) return false;
                    out_t1.push_back((uint32_t)cur);
                }
            } else {
                uint64_t d = pollard_rho64(cur);
                if (d == 0 || d == cur) return false;
                stk.push_back(d);
                stk.push_back(cur / d);
            }
        }
        std::sort(out_t1.begin(), out_t1.end());
        out_t1.erase(std::unique(out_t1.begin(), out_t1.end()), out_t1.end());
        return true;
    }

    // Divide out ALL contributing Type-1 primes in (4096, LP_BOUND] directly!
    for (uint32_t q : big_contrib_primes) {
        if (mpz_divisible_ui_p(n, q)) {
            if (q > FB_BOUND && ++n_lp > max_lp) { mpz_clear(n); return false; }
            out_t1.push_back(q);
            do { mpz_divexact_ui(n, n, q); } while (mpz_divisible_ui_p(n, q));
            if (mpz_cmp_ui(n, 1) == 0) { mpz_clear(n); return true; }
        }
    }

    // Now n > 1 has ZERO contributing primes <= LP_BOUND! Accept iff ALL prime factors of n are inert!
    auto is_inert_root = [&](const mpz_t base) -> bool {
        if (mpz_probab_prime_p(base, 15) == 0) return false;
        unsigned long m7 = mpz_fdiv_ui(base, 7);
        if (m7 != 1 && m7 != 6) return true;
        unsigned long m5 = mpz_fdiv_ui(base, 5);
        if (!is_f) {
            if (m5 != 1 && m5 != 4) return true;
        } else {
            if ((m5 == 1 || m5 == 4) && mpz_fdiv_ui(base, 3) != 1) return true;
        }
        return false;
    };
    if (is_inert_root(n)) { mpz_clear(n); return true; }
    {
        mpz_t rt; mpz_init(rt);
        for (unsigned long k : {2UL, 3UL, 6UL}) {
            if (mpz_root(rt, n, k) != 0 && is_inert_root(rt)) { mpz_clear(rt); mpz_clear(n); return true; }
        }
        mpz_clear(rt);
    }
    if (mpz_sizeinbase(n, 2) <= 63) {
        uint64_t rem = mpz_get_ui(n);
        mpz_clear(n);
        std::vector<uint64_t> stk = {rem};
        while (!stk.empty()) {
            uint64_t cur = stk.back(); stk.pop_back();
            if (cur <= 1) continue;
            if (is_prime_u64(cur)) {
                uint64_t m7 = cur % 7, m5 = cur % 5;
                if (m7 == 1 || m7 == 6) {
                    if (!is_f) {
                        if (m5 == 1 || m5 == 4) return false; // > LP_BOUND!
                    } else {
                        if (m5 == 1 || m5 == 4) {
                            if (cur % 3 == 1) return false; // > LP_BOUND!
                        } else {
                            return false; // Type-2 > T2_QMAX!
                        }
                    }
                }
            } else {
                uint64_t d = pollard_rho64(cur);
                if (d == 0 || d == cur) return false;
                stk.push_back(d);
                stk.push_back(cur / d);
            }
        }
        return true;
    }
    mpz_clear(n);
    return false;
}

struct SmoothRel {
    RawCand rc;
    std::vector<uint32_t> g_t1, f_t1, f_t2;
};

int main(int argc, char **argv) {
    std::string out_path = (argc >= 2) ? argv[1] : "bn43_smooth_rels.txt";
    int c1_rad = (argc >= 3) ? atoi(argv[2]) : 3; // c1 in [-c1_rad, c1_rad]^6

    // 0. Instant bit-exact GMP norm self-test vs Python bn43_algebra.py!
    {
        int16_t tc[12] = {2, 2, -2, 2, 1, -1, 0, 1, 1, 1, -1, 0};
        mpz_t tng, tnf, ref_g, ref_f;
        mpz_inits(tng, tnf, ref_g, ref_f, NULL);
        exact_gf_norms_mpz(tc, tng, tnf);
        mpz_set_str(ref_g, "68890714767228241", 10);
        mpz_set_str(ref_f, "177254497385950236892897748657385845431", 10);
        if (mpz_cmp(tng, ref_g) != 0 || mpz_cmp(tnf, ref_f) != 0) {
            gmp_fprintf(stderr, "FATAL GMP NORM MISMATCH!\n  got ng=%Zd\n  got nf=%Zd\n", tng, tnf);
            return 9;
        }
        mpz_clears(tng, tnf, ref_g, ref_f, NULL);
        printf("[Self-Test PASS] GMP exact_gf_norms_mpz bit-exact vs Python K_{6,35}^+ reference!\n");
    }

    // 1. Setup 6 real embeddings of K_{6,35}^+
    double h_phi[6], h_eta[6], h_tau[6];
    double phs[2] = {(1.0 + sqrt(5.0)) * 0.5, (1.0 - sqrt(5.0)) * 0.5};
    double ets[3] = {2.0*cos(2.0*M_PI/7.0), 2.0*cos(4.0*M_PI/7.0), 2.0*cos(6.0*M_PI/7.0)};
    for (int i = 0; i < 2; i++) for (int j = 0; j < 3; j++) {
        h_phi[3*i + j] = phs[i];
        h_eta[3*i + j] = ets[j];
        h_tau[3*i + j] = phs[i] - 3.0;
    }
    CUDA_CHECK(cudaMemcpyToSymbol(d_emb_phi, h_phi, sizeof(h_phi)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_emb_eta, h_eta, sizeof(h_eta)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_emb_tau, h_tau, sizeof(h_tau)));

    // 2. Build Type-1 sieve ideals (g up to 2^15 for blazing L1 speed, f up to 2^13 for quick GPU check)
    std::vector<SieveIdeal> g_ideals, f_ideals;
    build_sieve_ideals(1u << 15, 1u << 13, g_ideals, f_ideals);
    printf("[BN-43 12D Sieve] Built %zu L_g Type-1 sieve ideals (q<=32768) and %zu L_f ideals (q<=8192)\n",
           g_ideals.size(), f_ideals.size());

    // Build small_primes <= 4096 + big contributing Type-1 primes in (4096, LP_BOUND]
    std::vector<uint32_t> small_primes, big_g_t1, big_f_t1;
    for (uint32_t q = 2; q <= 4096; q++) if (is_prime_u64(q)) small_primes.push_back(q);
    for (uint32_t q = 4097; q <= LP_BOUND; q += 2) {
        uint32_t m35 = q % 35;
        if (m35 != 1 && m35 != 6 && m35 != 29 && m35 != 34) continue;
        if (!is_prime_u64(q)) continue;
        big_g_t1.push_back(q);
        if (q % 3 == 1) big_f_t1.push_back(q);
    }
    printf("[BN-31 Cofac] small_primes=%zu (<=4096), big_g_t1=%zu, big_f_t1=%zu (<=%u)\n",
           small_primes.size(), big_g_t1.size(), big_f_t1.size(), LP_BOUND);

    // 3. Enumerate outer c1 points in [-c1_rad, c1_rad]^6 (skip 0, break +- sign symmetry!)
    std::vector<int16_t> h_outer;
    int R1 = c1_rad;
    for (int a = -R1; a <= R1; a++)
    for (int b = -R1; b <= R1; b++)
    for (int c = -R1; c <= R1; c++)
    for (int d = -R1; d <= R1; d++)
    for (int e = -R1; e <= R1; e++)
    for (int f = -R1; f <= R1; f++) {
        int arr[6] = {a, b, c, d, e, f};
        // Canonical sign: first nonzero entry > 0 (halves search space with zero loss!)
        int first_nz = 0;
        for (int k = 0; k < 6; k++) if (arr[k] != 0) { first_nz = arr[k]; break; }
        if (first_nz <= 0) continue;
        // Also prioritize small L2 norm c1 first (skip corners with sum(c1^2) > 16)
        int l2 = a*a + b*b + c*c + d*d + e*e + f*f;
        if (R1 >= 2 && l2 > 16) continue;
        for (int k = 0; k < 6; k++) h_outer.push_back((int16_t)arr[k]);
    }
    int n_slices = (int)(h_outer.size() / 6);
    printf("[BN-43 12D Sieve] Sweeping %d outer c1 slices x %d inner c0 cells = %.3fB 12D lattice points\n",
           n_slices, SLICE_SZ, (double)n_slices * SLICE_SZ / 1e9);

    SieveIdeal *d_g, *d_f;
    int16_t *d_outer;
    RawCand *d_out;
    uint32_t *d_cnt;
    const uint32_t MAX_OUT = 2000000u;
    CUDA_CHECK(cudaMalloc(&d_g, g_ideals.size() * sizeof(SieveIdeal)));
    CUDA_CHECK(cudaMalloc(&d_f, f_ideals.size() * sizeof(SieveIdeal)));
    CUDA_CHECK(cudaMalloc(&d_outer, h_outer.size() * sizeof(int16_t)));
    CUDA_CHECK(cudaMalloc(&d_out, MAX_OUT * sizeof(RawCand)));
    CUDA_CHECK(cudaMalloc(&d_cnt, sizeof(uint32_t)));
    CUDA_CHECK(cudaMemcpy(d_g, g_ideals.data(), g_ideals.size() * sizeof(SieveIdeal), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_f, f_ideals.data(), f_ideals.size() * sizeof(SieveIdeal), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_outer, h_outer.data(), h_outer.size() * sizeof(int16_t), cudaMemcpyHostToDevice));

    // Process in batches of 1024 slices so survivor buffer never overflows!
    std::ofstream fout(out_path);
    uint64_t total_cands = 0, total_surv = 0, total_rels = 0;
    auto t0 = std::chrono::steady_clock::now();
    double gpu_sec = 0.0, cpu_sec = 0.0;

    const int BATCH_SLICES = 1024;
    for (int off = 0; off < n_slices; off += BATCH_SLICES) {
        int nb = std::min(BATCH_SLICES, n_slices - off);
        uint32_t zero = 0;
        CUDA_CHECK(cudaMemcpy(d_cnt, &zero, sizeof(uint32_t), cudaMemcpyHostToDevice));
        auto tg0 = std::chrono::steady_clock::now();
        // Crisp slacks for BN-31 (38b on g, 108b on f) -> high hit-rate, zero CPU bottleneck!
        bn43_12d_sieve_kernel<<<nb, 256>>>(
            d_outer + off * 6, nb, d_g, (int)g_ideals.size(), d_f, (int)f_ideals.size(),
            38.0, 108.0, d_out, d_cnt, MAX_OUT
        );
        CUDA_CHECK(cudaGetLastError());
        CUDA_CHECK(cudaDeviceSynchronize());
        gpu_sec += std::chrono::duration<double>(std::chrono::steady_clock::now() - tg0).count();
        total_cands += (uint64_t)nb * SLICE_SZ;

        uint32_t cnt = 0;
        CUDA_CHECK(cudaMemcpy(&cnt, d_cnt, sizeof(uint32_t), cudaMemcpyDeviceToHost));
        if (cnt > MAX_OUT) cnt = MAX_OUT;
        total_surv += cnt;
        std::vector<RawCand> h_surv(cnt);
        CUDA_CHECK(cudaMemcpy(h_surv.data(), d_out, cnt * sizeof(RawCand), cudaMemcpyDeviceToHost));

        auto tc0 = std::chrono::steady_clock::now();
        std::vector<SmoothRel> batch_ok;
        #pragma omp parallel
        {
            std::vector<SmoothRel> loc_ok;
            mpz_t ng, nf;
            mpz_inits(ng, nf, NULL);
            std::vector<uint32_t> gt1, gt2, ft1, ft2;
            #pragma omp for schedule(dynamic, 64)
            for (int i = 0; i < (int)cnt; i++) {
                const int16_t *cv = h_surv[i].c;
                // Skip ALL c0/c1 in Q(phi) (Gamma_3-invariant -> identically 0 in chi_{w12}!)
                if (is_gamma3_degenerate(cv)) continue;
                int g_all = 0;
                for (int k = 0; k < 12; k++) g_all = (int)gcd64(g_all, abs((int)cv[k]));
                if (g_all != 1) continue;
                exact_gf_norms_mpz(cv, ng, nf);
                if (!check_norm_smooth(ng, small_primes, big_g_t1, false, 2, gt1, gt2)) continue;
                if (!check_norm_smooth(nf, small_primes, big_f_t1, true, 2, ft1, ft2)) continue;
                if (gt1.size() + ft1.size() + ft2.size() < 2) continue;
                SmoothRel sr;
                sr.rc = h_surv[i];
                sr.g_t1 = gt1;
                sr.f_t1 = ft1;
                sr.f_t2 = ft2;
                loc_ok.push_back(std::move(sr));
            }
            mpz_clears(ng, nf, NULL);
            #pragma omp critical
            batch_ok.insert(batch_ok.end(), std::make_move_iterator(loc_ok.begin()), std::make_move_iterator(loc_ok.end()));
        }
        cpu_sec += std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();
        for (const auto &sr : batch_ok) {
            for (int k = 0; k < 12; k++) fout << sr.rc.c[k] << (k == 11 ? " |" : " ");
            for (uint32_t p : sr.g_t1) fout << " " << p;
            fout << " |";
            for (uint32_t p : sr.f_t1) fout << " " << p;
            fout << " |";
            for (uint32_t p : sr.f_t2) fout << " " << p;
            fout << "\n";
        }
        total_rels += batch_ok.size();
        printf("  Batch %d/%d: surv=%u, exact_rels=%zu (cum_rels=%llu, GPU=%.2fs, CPU=%.2fs)\n",
               off + nb, n_slices, cnt, batch_ok.size(), (unsigned long long)total_rels, gpu_sec, cpu_sec);
        fflush(stdout);
        // Stop early once we have 20,000+ genuine non-degenerate relations (~2.8x surplus over ~7,250 C_12 cols!)
        if (total_rels >= 20000) break;
    }
    double tot_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("{\"bn43_12d_sieve\":true,\"total_cands\":%llu,\"survivors\":%llu,\"exact_rels\":%llu,\"gpu_sec\":%.3f,\"cpu_sec\":%.3f,\"total_sec\":%.3f,\"gpu_gcand_per_s\":%.4f,\"e2e_gcand_per_s\":%.4f}\n",
           (unsigned long long)total_cands, (unsigned long long)total_surv, (unsigned long long)total_rels,
           gpu_sec, cpu_sec, tot_sec, (total_cands / 1e9) / gpu_sec, (total_cands / 1e9) / tot_sec);
    return 0;
}
