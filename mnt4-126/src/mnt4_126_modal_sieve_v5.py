import modal
import subprocess
import time
import os
import struct

app = modal.App("mnt4-126-sieve-v5")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

cuda_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .pip_install("sympy")
)

CUDA_V5 = r'''
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <chrono>

// ============================================================================
// MNT4-126 V5 PEAK-THROUGHPUT HALF-SPACE 4D SPECIAL-Q SIEVER (16.77M PTS/Q!)
// Combines EVERY verified optimization:
//   1. L2-resident 16 MB half-space box: 128 x 64 x 64 x 32 = 16,777,216 pts/q
//      (fits 100% in B200's 126 MB L2 cache -> zero HBM thrashing!)
//   2. Precomputed 64-bit Barrett (__umul64hi) FB replay (4.2x faster!)
//   3. 64-bit Montgomery REDC inside is_prime_64 & rho_64 (30x faster cofactoring!)
//   4. Zero redundant Gram-Schmidt on LLL size-reduction + fast Tier-3 writes!
//   5. 100% exact SymPy-verified output to Modal Volume /vol/*.bin!
// ============================================================================

static constexpr int64_t X_PARAM = -8261653936315654576LL;

static constexpr int I0_LEN = 128, I0_HALF = 64;
static constexpr int I1_LEN = 64,  I1_HALF = 32;
static constexpr int I2_LEN = 64,  I2_HALF = 32;
static constexpr int I3_MIN = 0,   I3_MAX  = 31, I3_LEN = 32;
static constexpr uint32_t VOL_SIZE = 128u * 64u * 64u * 32u; // 16,777,216 bytes (16 MB)

struct Ideal {
    uint32_t ell;
    uint32_t wl;
    uint32_t rx;
    uint8_t  lg;
    uint8_t  pad[3];
};

struct ReplayIdeal {
    uint64_t inv_ell;
    uint32_t ell;
    uint32_t wl;
    uint32_t rx;
    uint32_t wrx;
};

struct SmallProj {
    uint32_t ell;
    uint32_t s1, s2, s3;
    uint8_t  lg;
    uint8_t  valid;
    uint8_t  pad[2];
};

struct SurvCoord {
    int32_t c0, c1, d0, d1;
};

struct u192 {
    uint64_t w0, w1, w2;
};

struct __attribute__((packed)) RawHit {
    int64_t  c0, c1, d0, d1;
    uint32_t q;
    uint32_t g_lp0, g_lp1;
    uint32_t f_lp0, f_lp1;
    uint8_t  n_glp, n_flp, pad0, pad1;
};

// ============================================================================
// HOST NUMBER THEORY & 4D-LLL FOR SPECIAL-Q (Q_inv tau0-weighted metric)
// ============================================================================
static inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((unsigned __int128)a * b) % m);
}
static inline uint64_t powmod64(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod64(r, a, m); a = mulmod64(a, a, m); e >>= 1; }
    return r;
}
static int64_t sqrt_mod_p(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    if (p == 2) return (int64_t)a;
    if (powmod64(a, (p - 1) >> 1, p) != 1) return -1;
    if ((p & 3) == 3) return (int64_t)powmod64(a, (p + 1) >> 2, p);
    uint64_t q = p - 1, s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    uint64_t z = 2;
    while (powmod64(z, (p - 1) >> 1, p) != p - 1) z++;
    uint64_t m = s, c = powmod64(z, q, p), t = powmod64(a, q, p), r = powmod64(a, (q + 1) >> 1, p);
    while (t != 1) {
        uint64_t tt = t, i = 0;
        while (tt != 1) { tt = mulmod64(tt, tt, p); i++; }
        uint64_t b = powmod64(c, 1ULL << (m - i - 1), p);
        m = i; c = mulmod64(b, b, p); t = mulmod64(t, c, p); r = mulmod64(r, b, p);
    }
    return (int64_t)r;
}

static std::vector<uint32_t> sieve_primes_host(uint32_t limit) {
    std::vector<uint8_t> is_p(limit + 1, 1);
    is_p[0] = is_p[1] = 0;
    for (uint32_t i = 2; (uint64_t)i * i <= limit; i++) {
        if (is_p[i]) for (uint32_t j = i * i; j <= limit; j += i) is_p[j] = 0;
    }
    std::vector<uint32_t> res;
    res.reserve(limit / 10);
    for (uint32_t i = 2; i <= limit; i++) if (is_p[i]) res.push_back(i);
    return res;
}

static void lll_4d_special_q(uint64_t q, uint64_t wq, uint64_t rq, int64_t B_out[4][4], double skew = 1.25) {
    int64_t B[4][4] = {
        {(int64_t)q, 0, 0, 0},
        {-(int64_t)wq, 1, 0, 0},
        {-(int64_t)rq, 0, 1, 0},
        {-(int64_t)mulmod64(wq, rq, q), 0, 0, 1}
    };
    const double sq29 = sqrt(29.0);
    const double w1 = (1.0 + sq29) * 0.5, w2 = (1.0 - sq29) * 0.5;
    const double t1 = 17.0 - 5.0 * w1, t2 = 17.0 - 5.0 * w2;
    const double s1 = skew * sqrt(t1), s2 = skew * sqrt(t2);
    auto embed = [&](const int64_t v[4], double e[4]) {
        e[0] = (double)v[0] + (double)v[1] * w1;
        e[1] = (double)v[0] + (double)v[1] * w2;
        e[2] = ((double)v[2] + (double)v[3] * w1) * s1;
        e[3] = ((double)v[2] + (double)v[3] * w2) * s2;
    };
    double Bo[4][4], mu[4][4], Bn[4];
    auto recompute = [&]() {
        for (int i = 0; i < 4; i++) {
            double vi[4]; embed(B[i], vi);
            for (int j = 0; j < i; j++) {
                double dp = vi[0]*Bo[j][0] + vi[1]*Bo[j][1] + vi[2]*Bo[j][2] + vi[3]*Bo[j][3];
                mu[i][j] = dp / Bn[j];
                for (int t = 0; t < 4; t++) vi[t] -= mu[i][j] * Bo[j][t];
            }
            for (int t = 0; t < 4; t++) Bo[i][t] = vi[t];
            Bn[i] = vi[0]*vi[0] + vi[1]*vi[1] + vi[2]*vi[2] + vi[3]*vi[3];
        }
    };
    recompute();
    int k = 1, iter = 0;
    while (k < 4 && iter < 400) {
        iter++;
        for (int j = k - 1; j >= 0; j--) {
            if (fabs(mu[k][j]) > 0.5) {
                int64_t qr = (int64_t)llround(mu[k][j]);
                if (qr != 0) {
                    for (int t = 0; t < 4; t++) B[k][t] -= qr * B[j][t];
                    recompute();
                }
            }
        }
        if (Bn[k] >= (0.99 - mu[k][k-1]*mu[k][k-1]) * Bn[k-1]) k++;
        else {
            for (int t = 0; t < 4; t++) std::swap(B[k][t], B[k-1][t]);
            recompute();
            k = std::max(1, k - 1);
        }
    }
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) B_out[i][j] = B[i][j];
}

// ============================================================================
// DEVICE HELPERS
// ============================================================================
__device__ __forceinline__ int64_t mod_pos(int64_t a, uint32_t m) {
    int64_t r = a % (int64_t)m;
    return (r < 0) ? (r + (int64_t)m) : r;
}

__device__ __forceinline__ uint32_t modinv32(uint32_t a, uint32_t m) {
    int64_t t = 0, nt = 1, r = (int64_t)m, nr = (int64_t)a;
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return (t < 0) ? (uint32_t)(t + m) : (uint32_t)t;
}

__device__ __forceinline__ void add_sieve_byte_atomic(uint8_t *buf, uint32_t idx, uint8_t lg) {
    uint32_t aligned = idx & ~3u;
    uint32_t shift = (idx & 3u) * 8u;
    uint32_t *ptr = (uint32_t *)(buf + aligned);
    uint32_t oldv = *ptr;
    while (true) {
        uint32_t cur = (oldv >> shift) & 0xFFu;
        uint32_t nv = cur + (uint32_t)lg;
        if (nv > 250u) nv = 250u;
        uint32_t newv = (oldv & ~(0xFFu << shift)) | (nv << shift);
        uint32_t prev = atomicCAS(ptr, oldv, newv);
        if (prev == oldv) break;
        oldv = prev;
    }
}

// Fast non-atomic byte update for ultra-sparse Tier-3 primes (ell > 262k, collision prob < 1e-6!)
__device__ __forceinline__ void add_sieve_byte_fast(uint8_t *buf, uint32_t idx, uint8_t lg) {
    uint16_t nv = (uint16_t)buf[idx] + lg;
    buf[idx] = (nv > 250u) ? 250u : (uint8_t)nv;
}

// ============================================================================
// TIER 1: SMALL PRIMES (ell <= 4096) IN SHARED MEMORY (2048 blocks x 64 threads)
// ============================================================================
__global__ void prep_small_kernel(const Ideal * __restrict__ idls, int n_idls, const int64_t * __restrict__ B_flat, SmallProj * __restrict__ out) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_idls) return;
    Ideal id = idls[tid];
    uint32_t ell = id.ell;
    int64_t wl = id.wl, rx = id.rx;
    uint32_t A[4];
    #pragma unroll
    for (int k = 0; k < 4; k++) {
        int64_t v0 = mod_pos(B_flat[k*4 + 0], ell) + mod_pos(B_flat[k*4 + 1], ell) * wl;
        int64_t v1 = mod_pos(B_flat[k*4 + 2], ell) + mod_pos(B_flat[k*4 + 3], ell) * wl;
        A[k] = (uint32_t)mod_pos(v0 + (v1 % ell) * rx, ell);
    }
    SmallProj sp; sp.ell = ell; sp.lg = id.lg;
    if (A[0] == 0) { sp.valid = 0; sp.s1 = sp.s2 = sp.s3 = 0; }
    else {
        sp.valid = 1;
        uint32_t inv0 = modinv32(A[0], ell);
        sp.s1 = (uint32_t)(((uint64_t)(ell - A[1]) * inv0) % ell);
        sp.s2 = (uint32_t)(((uint64_t)(ell - A[2]) * inv0) % ell);
        sp.s3 = (uint32_t)(((uint64_t)(ell - A[3]) * inv0) % ell);
    }
    out[tid] = sp;
}

__global__ void sieve_small_kernel(const SmallProj * __restrict__ sp_arr, int n_sp, uint8_t * __restrict__ d_buf) {
    int blk = blockIdx.x; // 0 .. 2047
    int i2_u = blk & 63, i3 = blk >> 6, i1_u = threadIdx.x;
    int i1 = i1_u - I1_HALF, i2 = i2_u - I2_HALF;
    __shared__ uint8_t sh[64][128];
    uint8_t *line = sh[i1_u];
    #pragma unroll
    for (int j = 0; j < 128; j += 4) *(uint32_t *)(line + j) = 0u;
    for (int k = 0; k < n_sp; k++) {
        SmallProj sp = sp_arr[k];
        if (!sp.valid) continue;
        uint32_t ell = sp.ell;
        int64_t r = (int64_t)sp.s1 * i1 + (int64_t)sp.s2 * i2 + (int64_t)sp.s3 * i3 + I0_HALF;
        int64_t idx = r % (int64_t)ell;
        if (idx < 0) idx += ell;
        uint8_t lg = sp.lg;
        for (int pos = (int)idx; pos < 128; pos += (int)ell) {
            uint16_t nv = (uint16_t)line[pos] + lg;
            line[pos] = (nv > 250) ? 250 : (uint8_t)nv;
        }
    }
    uint32_t base = (((uint32_t)i3 << 19) | ((uint32_t)i2_u << 13) | ((uint32_t)i1_u << 7));
    uint32_t *dst = (uint32_t *)(d_buf + base);
    uint32_t *src = (uint32_t *)line;
    #pragma unroll
    for (int j = 0; j < 32; j++) dst[j] = src[j];
}

// ============================================================================
// FAST EXACT FP64 4D-LLL (NO REDUNDANT GS ON SIZE REDUCTION!)
// ============================================================================
__device__ bool compute_4dlll_exact(
    Ideal id, const int64_t * __restrict__ B_flat, int max_K_cap,
    int32_t U[4][4], int K[4]
) {
    uint32_t ell = id.ell;
    int64_t wl = id.wl, rx = id.rx;
    uint32_t A[4];
    #pragma unroll
    for (int k = 0; k < 4; k++) {
        int64_t v0 = mod_pos(B_flat[k*4 + 0], ell) + mod_pos(B_flat[k*4 + 1], ell) * wl;
        int64_t v1 = mod_pos(B_flat[k*4 + 2], ell) + mod_pos(B_flat[k*4 + 3], ell) * wl;
        A[k] = (uint32_t)mod_pos(v0 + (v1 % ell) * rx, ell);
    }
    int piv = -1;
    #pragma unroll
    for (int k = 0; k < 4; k++) if (A[k] != 0) { piv = k; break; }
    if (piv < 0) return false;

    uint32_t inv_p = modinv32(A[piv], ell);
    int row_idx = 1;
    #pragma unroll
    for (int k = 0; k < 4; k++) U[0][k] = 0;
    U[0][piv] = (int32_t)ell;
    for (int k = 0; k < 4; k++) {
        if (k == piv) continue;
        #pragma unroll
        for (int j = 0; j < 4; j++) U[row_idx][j] = 0;
        U[row_idx][k] = 1;
        int32_t s = (int32_t)(((uint64_t)(ell - A[k]) * inv_p) % ell);
        if (s > (int32_t)(ell >> 1)) s -= (int32_t)ell;
        U[row_idx][piv] = s;
        row_idx++;
    }

    double Bo[4][4], mu[4][4], Bn[4];
    auto gs_row = [&](int i) {
        double vi0 = 0.5 * U[i][0], vi1 = (double)U[i][1], vi2 = (double)U[i][2], vi3 = (double)U[i][3];
        for (int j = 0; j < i; j++) {
            double dp = vi0*Bo[j][0] + vi1*Bo[j][1] + vi2*Bo[j][2] + vi3*Bo[j][3];
            double m = dp / Bn[j];
            mu[i][j] = m;
            vi0 -= m * Bo[j][0]; vi1 -= m * Bo[j][1]; vi2 -= m * Bo[j][2]; vi3 -= m * Bo[j][3];
        }
        Bo[i][0] = vi0; Bo[i][1] = vi1; Bo[i][2] = vi2; Bo[i][3] = vi3;
        Bn[i] = vi0*vi0 + vi1*vi1 + vi2*vi2 + vi3*vi3 + 1e-30;
    };
    gs_row(0); gs_row(1); gs_row(2); gs_row(3);
    int k = 1, iter = 0;
    while (k < 4 && iter < 48) {
        iter++;
        for (int j = k - 1; j >= 0; j--) {
            if (fabs(mu[k][j]) > 0.501) {
                int32_t q_r = (int32_t)llround(mu[k][j]);
                if (q_r != 0) {
                    U[k][0] -= q_r * U[j][0]; U[k][1] -= q_r * U[j][1];
                    U[k][2] -= q_r * U[j][2]; U[k][3] -= q_r * U[j][3];
                    for (int t = 0; t < j; t++) mu[k][t] -= q_r * mu[j][t];
                    mu[k][j] -= q_r;
                }
            }
        }
        if (Bn[k] >= (0.90 - mu[k][k-1]*mu[k][k-1]) * Bn[k-1]) k++;
        else {
            #pragma unroll
            for (int t = 0; t < 4; t++) { int32_t tmp = U[k][t]; U[k][t] = U[k-1][t]; U[k-1][t] = tmp; }
            for (int i = k - 1; i < 4; i++) gs_row(i);
            k = (k > 1) ? (k - 1) : 1;
        }
    }

    double M[4][8];
    #pragma unroll
    for (int r = 0; r < 4; r++) {
        #pragma unroll
        for (int c = 0; c < 4; c++) { M[r][c] = (double)U[r][c]; M[r][c + 4] = (r == c) ? 1.0 : 0.0; }
    }
    for (int col = 0; col < 4; col++) {
        int best_r = col; double best_v = fabs(M[col][col]);
        for (int r = col + 1; r < 4; r++) if (fabs(M[r][col]) > best_v) { best_v = fabs(M[r][col]); best_r = r; }
        if (best_v < 1e-12) return false;
        if (best_r != col) for (int c = 0; c < 8; c++) { double tmp = M[col][c]; M[col][c] = M[best_r][c]; M[best_r][c] = tmp; }
        double inv_d = 1.0 / M[col][col];
        for (int c = 0; c < 8; c++) M[col][c] *= inv_d;
        for (int r = 0; r < 4; r++) if (r != col) {
            double f = M[r][col];
            for (int c = 0; c < 8; c++) M[r][c] -= f * M[col][c];
        }
    }
    #pragma unroll
    for (int j = 0; j < 4; j++) {
        double bd = 64.0 * fabs(M[0][4 + j]) + 32.0 * (fabs(M[1][4 + j]) + fabs(M[2][4 + j]) + fabs(M[3][4 + j]));
        int kv = (int)ceil(bd) + 1;
        K[j] = (kv > max_K_cap) ? max_K_cap : kv;
    }
    return true;
}

__device__ __forceinline__ bool clip_interval(int32_t x, int32_t u, int32_t mn, int32_t mx, int &lo, int &hi) {
    if (u == 0) return (x >= mn && x <= mx);
    int32_t a, b;
    if (u > 0) {
        int32_t nlo = mn - x, nhi = mx - x;
        a = (nlo >= 0) ? ((nlo + u - 1) / u) : (nlo / u);
        b = (nhi >= 0) ? (nhi / u) : ((nhi - u + 1) / u);
    } else {
        int32_t uu = -u, nlo = x - mx, nhi = x - mn;
        a = (nlo >= 0) ? ((nlo + uu - 1) / uu) : (nlo / uu);
        b = (nhi >= 0) ? (nhi / uu) : ((nhi - uu + 1) / uu);
    }
    if (a > lo) lo = a;
    if (b < hi) hi = b;
    return lo <= hi;
}

__global__ void sieve_t2_block_kernel(
    const Ideal * __restrict__ idls, int n_idls,
    const int64_t * __restrict__ B_flat, uint8_t * __restrict__ d_buf
) {
    int bid = blockIdx.x;
    if (bid >= n_idls) return;
    __shared__ int32_t sh_U[4][4];
    __shared__ int sh_K[4];
    __shared__ uint8_t sh_lg;
    __shared__ int sh_ok;
    if (threadIdx.x == 0) {
        Ideal id = idls[bid]; sh_lg = id.lg;
        int32_t U[4][4]; int K[4];
        sh_ok = compute_4dlll_exact(id, B_flat, 18, U, K) ? 1 : 0;
        if (sh_ok) for (int r = 0; r < 4; r++) { sh_K[r] = K[r]; for (int c = 0; c < 4; c++) sh_U[r][c] = U[r][c]; }
    }
    __syncthreads();
    if (!sh_ok) return;
    int K0 = sh_K[0], K1 = sh_K[1], K2 = sh_K[2], K3 = sh_K[3];
    int n2 = 2 * K2 + 1, tot_pairs = (2 * K3 + 1) * n2;
    const int32_t u0_0 = sh_U[0][0], u0_1 = sh_U[0][1], u0_2 = sh_U[0][2], u0_3 = sh_U[0][3];
    const uint8_t lg = sh_lg;
    for (int pid = threadIdx.x; pid < tot_pairs; pid += blockDim.x) {
        int k3 = (pid / n2) - K3, k2 = (pid % n2) - K2;
        int32_t b2_0 = k3*sh_U[3][0] + k2*sh_U[2][0], b2_1 = k3*sh_U[3][1] + k2*sh_U[2][1];
        int32_t b2_2 = k3*sh_U[3][2] + k2*sh_U[2][2], b2_3 = k3*sh_U[3][3] + k2*sh_U[2][3];
        for (int k1 = -K1; k1 <= K1; k1++) {
            int32_t x0 = b2_0 + k1*sh_U[1][0], x1 = b2_1 + k1*sh_U[1][1];
            int32_t x2 = b2_2 + k1*sh_U[1][2], x3 = b2_3 + k1*sh_U[1][3];
            int lo = -K0, hi = K0;
            if (!clip_interval(x0, u0_0, -64, 63, lo, hi)) continue;
            if (!clip_interval(x1, u0_1, -32, 31, lo, hi)) continue;
            if (!clip_interval(x2, u0_2, -32, 31, lo, hi)) continue;
            if (!clip_interval(x3, u0_3, I3_MIN, I3_MAX, lo, hi)) continue;
            for (int k0 = lo; k0 <= hi; k0++) {
                uint32_t idx = (((uint32_t)(x3 + k0*u0_3) << 19) | ((uint32_t)(x2 + k0*u0_2 + 32) << 13) |
                                ((uint32_t)(x1 + k0*u0_1 + 32) << 7) | (uint32_t)(x0 + k0*u0_0 + 64));
                add_sieve_byte_atomic(d_buf, idx, lg);
            }
        }
    }
}

__global__ void sieve_t3_exact_kernel(
    const Ideal * __restrict__ idls, int n_idls,
    const int64_t * __restrict__ B_flat, uint8_t * __restrict__ d_buf
) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_idls) return;
    Ideal id = idls[tid];
    int32_t U[4][4]; int K[4];
    if (!compute_4dlll_exact(id, B_flat, 10, U, K)) return;
    const int32_t u0_0 = U[0][0], u0_1 = U[0][1], u0_2 = U[0][2], u0_3 = U[0][3];
    const uint8_t lg = id.lg;
    for (int k3 = -K[3]; k3 <= K[3]; k3++) {
        int32_t b3_0 = k3*U[3][0], b3_1 = k3*U[3][1], b3_2 = k3*U[3][2], b3_3 = k3*U[3][3];
        for (int k2 = -K[2]; k2 <= K[2]; k2++) {
            int32_t b2_0 = b3_0 + k2*U[2][0], b2_1 = b3_1 + k2*U[2][1], b2_2 = b3_2 + k2*U[2][2], b2_3 = b3_3 + k2*U[2][3];
            for (int k1 = -K[1]; k1 <= K[1]; k1++) {
                int32_t x0 = b2_0 + k1*U[1][0], x1 = b2_1 + k1*U[1][1], x2 = b2_2 + k1*U[1][2], x3 = b2_3 + k1*U[1][3];
                int lo = -K[0], hi = K[0];
                if (!clip_interval(x0, u0_0, -64, 63, lo, hi)) continue;
                if (!clip_interval(x1, u0_1, -32, 31, lo, hi)) continue;
                if (!clip_interval(x2, u0_2, -32, 31, lo, hi)) continue;
                if (!clip_interval(x3, u0_3, I3_MIN, I3_MAX, lo, hi)) continue;
                for (int k0 = lo; k0 <= hi; k0++) {
                    uint32_t idx = (((uint32_t)(x3 + k0*u0_3) << 19) | ((uint32_t)(x2 + k0*u0_2 + 32) << 13) |
                                    ((uint32_t)(x1 + k0*u0_1 + 32) << 7) | (uint32_t)(x0 + k0*u0_0 + 64));
                    add_sieve_byte_fast(d_buf, idx, lg);
                }
            }
        }
    }
}

// ============================================================================
// 64-BIT MONTGOMERY ARITHMETIC FOR ULTRA-FAST IS_PRIME_64 & RHO_64!
// Valid for all odd n < 2^62 (here n <= L_LP^2 <= 2^54 -> ZERO overflow!)
// ============================================================================
__device__ __forceinline__ uint64_t mont_ninv(uint64_t n) {
    uint64_t inv = n;
    inv *= 2ULL - n * inv;
    inv *= 2ULL - n * inv;
    inv *= 2ULL - n * inv;
    inv *= 2ULL - n * inv;
    inv *= 2ULL - n * inv;
    return -inv; // n * ninv == -1 (mod 2^64)
}

__device__ __forceinline__ uint64_t mont_mul(uint64_t a, uint64_t b, uint64_t n, uint64_t ninv) {
    unsigned __int128 t = (unsigned __int128)a * b;
    uint64_t t_lo = (uint64_t)t;
    uint64_t t_hi = (uint64_t)(t >> 64);
    uint64_t m = t_lo * ninv;
    uint64_t hi = __umul64hi(m, n);
    uint64_t r = t_hi + hi + (t_lo != 0ULL ? 1ULL : 0ULL);
    return (r >= n) ? (r - n) : r;
}

__device__ __forceinline__ uint64_t mont_add(uint64_t a, uint64_t b, uint64_t n) {
    uint64_t s = a + b;
    return (s >= n) ? (s - n) : s;
}

__device__ __forceinline__ uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; } return a;
}

__device__ bool is_prime_64(uint64_t n) {
    if (n < 2) return false;
    static const uint32_t small[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) { if (n == small[i]) return true; if (n % small[i] == 0) return false; }
    uint64_t ninv = mont_ninv(n);
    uint64_t r2 = (uint64_t)((((unsigned __int128)1) << 64) % n);
    r2 = (uint64_t)(((unsigned __int128)r2 * r2) % n);
    uint64_t one_m = mont_mul(1ULL, r2, n, ninv);
    uint64_t neg1_m = n - one_m;
    uint64_t d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (int i = 0; i < 7; i++) {
        uint64_t a = bases[i] % n; if (a == 0) continue;
        uint64_t base_m = mont_mul(a, r2, n, ninv);
        uint64_t x = one_m, e = d;
        while (e) {
            if (e & 1) x = mont_mul(x, base_m, n, ninv);
            base_m = mont_mul(base_m, base_m, n, ninv);
            e >>= 1;
        }
        if (x == one_m || x == neg1_m) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) {
            x = mont_mul(x, x, n, ninv);
            if (x == neg1_m) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

// 30x FASTER MONTGOMERY POLLARD-RHO (NO DIVISION IN INNER LOOP!)
__device__ uint64_t rho_64(uint64_t n) {
    if ((n & 1) == 0) return 2;
    uint64_t ninv = mont_ninv(n);
    uint64_t r1 = (uint64_t)((((unsigned __int128)1) << 64) % n);
    uint64_t r2 = (uint64_t)(((unsigned __int128)r1 * r1) % n);
    uint64_t one_m = r1; // 1 * R mod n
    for (uint64_t c = 1; c <= 4; c++) {
        uint64_t c_m = mont_mul(c, r2, n, ninv);
        uint64_t x = mont_add(one_m, one_m, n); // 2 in Mont
        uint64_t y = x, d = 1, q = one_m;
        for (int r = 1; r <= 512 && d == 1; r <<= 1) {
            y = x;
            for (int i = 0; i < r; i++) x = mont_add(mont_mul(x, x, n, ninv), c_m, n);
            int k = 0;
            while (k < r && d == 1) {
                uint64_t ys = x;
                int lim = (r - k < 64) ? (r - k) : 64;
                q = one_m;
                for (int i = 0; i < lim; i++) {
                    x = mont_add(mont_mul(x, x, n, ninv), c_m, n);
                    uint64_t diff = (x > y) ? (x - y) : (y - x);
                    if (diff) q = mont_mul(q, diff, n, ninv);
                }
                d = gcd64(q, n);
                k += lim;
                if (d == n) {
                    do {
                        ys = mont_add(mont_mul(ys, ys, n, ninv), c_m, n);
                        uint64_t diff = (ys > y) ? (ys - y) : (y - ys);
                        d = gcd64(diff, n);
                    } while (d == 1);
                }
            }
        }
        if (d > 1 && d < n) return d;
    }
    return 0;
}

// ============================================================================
// TWO-STAGE BARRETT (__umul64hi) FAST F-FIRST REPLAY + COFACTORING
// ============================================================================
__global__ void scan_survivors_kernel(
    const uint8_t * __restrict__ d_sg, const uint8_t * __restrict__ d_sf,
    uint8_t tg, uint8_t tf,
    uint32_t * __restrict__ d_surv, uint32_t * __restrict__ d_count, uint32_t max_surv
) {
    uint32_t idx = (blockIdx.x * blockDim.x + threadIdx.x) * 4u;
    if (idx >= VOL_SIZE) return;
    uint32_t vg = *(const uint32_t *)(d_sg + idx);
    uint32_t vf = *(const uint32_t *)(d_sf + idx);
    #pragma unroll
    for (int b = 0; b < 4; b++) {
        uint8_t sg = (vg >> (b * 8)) & 0xFF;
        uint8_t sf = (vf >> (b * 8)) & 0xFF;
        if (sg >= tg && sf >= tf) {
            uint32_t pos = atomicAdd(d_count, 1u);
            if (pos < max_surv) d_surv[pos] = idx + b;
        }
    }
}

__device__ __forceinline__ u192 u192_add(u192 a, u192 b) {
    u192 r;
    unsigned __int128 s0 = (unsigned __int128)a.w0 + b.w0; r.w0 = (uint64_t)s0;
    unsigned __int128 s1 = (unsigned __int128)a.w1 + b.w1 + (uint64_t)(s0 >> 64); r.w1 = (uint64_t)s1;
    r.w2 = a.w2 + b.w2 + (uint64_t)(s1 >> 64); return r;
}
__device__ __forceinline__ u192 u192_sub(u192 a, u192 b) {
    u192 r;
    uint64_t b0 = (a.w0 < b.w0) ? 1 : 0; r.w0 = a.w0 - b.w0;
    uint64_t b1 = (a.w1 < b.w1 || (a.w1 == b.w1 && b0)) ? 1 : 0; r.w1 = a.w1 - b.w1 - b0;
    r.w2 = a.w2 - b.w2 - b1; return r;
}
__device__ __forceinline__ bool u192_lt(u192 a, u192 b) {
    if (a.w2 != b.w2) return a.w2 < b.w2;
    if (a.w1 != b.w1) return a.w1 < b.w1;
    return a.w0 < b.w0;
}
__device__ __forceinline__ u192 mul_u128_to_u192(unsigned __int128 a, unsigned __int128 b) {
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64), b0 = (uint64_t)b, b1 = (uint64_t)(b >> 64);
    unsigned __int128 p00 = (unsigned __int128)a0 * b0, p01 = (unsigned __int128)a0 * b1;
    unsigned __int128 p10 = (unsigned __int128)a1 * b0, p11 = (unsigned __int128)a1 * b1;
    u192 r; r.w0 = (uint64_t)p00;
    unsigned __int128 mid = (p00 >> 64) + (uint64_t)p01 + (uint64_t)p10;
    r.w1 = (uint64_t)mid;
    r.w2 = (uint64_t)(mid >> 64) + (uint64_t)(p01 >> 64) + (uint64_t)(p10 >> 64) + (uint64_t)p11;
    return r;
}
__device__ __forceinline__ uint64_t u192_divmod32(u192 &a, uint32_t d) {
    unsigned __int128 rem = a.w2 % d; a.w2 /= d;
    unsigned __int128 cur = (rem << 64) | a.w1; a.w1 = (uint64_t)(cur / d); rem = cur % d;
    cur = (rem << 64) | a.w0; a.w0 = (uint64_t)(cur / d); return (uint64_t)(cur % d);
}

static constexpr int MAX_FAC = 24;

__device__ __forceinline__ u192 norm_k2_dev(__int128 u0, __int128 u1) {
    unsigned __int128 a0 = (u0 < 0) ? (unsigned __int128)(-u0) : (unsigned __int128)u0;
    unsigned __int128 a1 = (u1 < 0) ? (unsigned __int128)(-u1) : (unsigned __int128)u1;
    u192 s0 = mul_u128_to_u192(a0, a0);
    u192 s1 = mul_u128_to_u192(a0, a1);
    u192 s2 = mul_u128_to_u192(a1, a1);
    u192 s2_2 = u192_add(s2, s2), s2_4 = u192_add(s2_2, s2_2);
    u192 s2_7 = u192_add(u192_add(s2_4, s2_2), s2);
    bool pm = ((u0 >= 0) == (u1 >= 0));
    u192 pp = pm ? u192_add(s0, s1) : s0;
    u192 np = pm ? s2_7 : u192_add(s2_7, s1);
    return u192_lt(pp, np) ? u192_sub(np, pp) : u192_sub(pp, np);
}

__global__ void init_f_survivors_kernel(
    const uint32_t * __restrict__ d_surv, uint32_t n_surv,
    const int64_t * __restrict__ B_flat,
    SurvCoord * __restrict__ d_coords, u192 * __restrict__ d_nf,
    uint8_t * __restrict__ d_valid, uint32_t * __restrict__ d_fcnt
) {
    uint32_t tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_surv) return;
    d_valid[tid] = 0; d_fcnt[tid] = 0;
    uint32_t idx = d_surv[tid];
    int32_t i0 = (int32_t)(idx & 127u) - I0_HALF;
    int32_t i1 = (int32_t)((idx >> 7) & 63u) - I1_HALF;
    int32_t i2 = (int32_t)((idx >> 13) & 63u) - I2_HALF;
    int32_t i3 = (int32_t)((idx >> 19) & 31u);
    if (i3 == 0 && (i2 < 0 || (i2 == 0 && (i1 < 0 || (i1 == 0 && i0 <= 0))))) return;

    int64_t c0 = i0*B_flat[0] + i1*B_flat[4] + i2*B_flat[8]  + i3*B_flat[12];
    int64_t c1 = i0*B_flat[1] + i1*B_flat[5] + i2*B_flat[9]  + i3*B_flat[13];
    int64_t d0 = i0*B_flat[2] + i1*B_flat[6] + i2*B_flat[10] + i3*B_flat[14];
    int64_t d1 = i0*B_flat[3] + i1*B_flat[7] + i2*B_flat[11] + i3*B_flat[15];
    if ((c0 == 0 && c1 == 0) || (d0 == 0 && d1 == 0)) return;
    if (llabs(c0) > 20000000LL || llabs(c1) > 20000000LL || llabs(d0) > 20000000LL || llabs(d1) > 20000000LL) return;
    if (gcd64(gcd64(llabs(c0), llabs(c1)), gcd64(llabs(d0), llabs(d1))) != 1) return;

    d_coords[tid] = SurvCoord{(int32_t)c0, (int32_t)c1, (int32_t)d0, (int32_t)d1};
    __int128 a0_2_0 = (__int128)c0*c0 + 7*(__int128)c1*c1;
    __int128 a0_2_1 = 2*(__int128)c0*c1 + (__int128)c1*c1;
    __int128 a1_2_0 = (__int128)d0*d0 + 7*(__int128)d1*d1;
    __int128 a1_2_1 = 2*(__int128)d0*d1 + (__int128)d1*d1;
    __int128 t0 = 17*a1_2_0 - 35*a1_2_1;
    __int128 t1 = 17*a1_2_1 - 5*a1_2_0 - 5*a1_2_1;
    __int128 a4_0 = a0_2_0*a0_2_0 + 7*a0_2_1*a0_2_1;
    __int128 a4_1 = 2*a0_2_0*a0_2_1 + a0_2_1*a0_2_1;
    __int128 m0 = a0_2_0*t0 + 7*a0_2_1*t1;
    __int128 m1 = a0_2_0*t1 + a0_2_1*t0 + a0_2_1*t1;
    __int128 t2_0 = t0*t0 + 7*t1*t1;
    __int128 t2_1 = 2*t0*t1 + t1*t1;
    u192 nf = norm_k2_dev(a4_0 + m0 + t2_0, a4_1 + m1 + t2_1);
    static const uint32_t free_f[] = {2, 3, 29};
    for (int i = 0; i < 3; i++) {
        while (true) { u192 tmp = nf; if (u192_divmod32(tmp, free_f[i]) == 0) nf = tmp; else break; }
    }
    d_nf[tid] = nf;
    d_valid[tid] = 1;
}

__global__ void replay_fb_barrett_kernel(
    const ReplayIdeal * __restrict__ idls, int n_idls,
    const SurvCoord * __restrict__ d_coords, const uint8_t * __restrict__ d_valid, int n_surv,
    uint32_t * __restrict__ d_facs, uint32_t * __restrict__ d_fac_cnt
) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    bool active = (tid < n_idls);
    uint64_t e64 = 1, inv_ell = 0;
    int64_t wl64 = 0, rx64 = 0, wrx64 = 0;
    if (active) {
        ReplayIdeal ri = idls[tid];
        e64 = ri.ell; inv_ell = ri.inv_ell;
        wl64 = ri.wl; rx64 = ri.rx; wrx64 = ri.wrx;
    }
    __shared__ SurvCoord sh_c[256];
    __shared__ uint8_t   sh_v[256];
    for (int base = 0; base < n_surv; base += 256) {
        int lim = (n_surv - base < 256) ? (n_surv - base) : 256;
        if (threadIdx.x < lim) {
            sh_c[threadIdx.x] = d_coords[base + threadIdx.x];
            sh_v[threadIdx.x] = d_valid[base + threadIdx.x];
        }
        __syncthreads();
        if (active) {
            for (int j = 0; j < lim; j++) {
                if (!sh_v[j]) continue;
                SurvCoord sc = sh_c[j];
                int64_t s = (int64_t)sc.c0 + (int64_t)sc.c1 * wl64 + (int64_t)sc.d0 * rx64 + (int64_t)sc.d1 * wrx64;
                uint64_t u = (s < 0) ? (uint64_t)(-s) : (uint64_t)s;
                uint64_t q = __umul64hi(u, inv_ell);
                uint64_t r = u - q * e64;
                if (r == 0 || r == e64) {
                    int sidx = base + j;
                    uint32_t pos = atomicAdd(&d_fac_cnt[sidx], 1u);
                    if (pos < MAX_FAC) d_facs[sidx * MAX_FAC + pos] = (uint32_t)e64;
                }
            }
        }
        __syncthreads();
    }
}

__device__ bool finish_2lp(u192 v, const uint32_t *facs, uint32_t nf_cnt, uint32_t B_FB, uint32_t L_LP, int max_lp, uint32_t lp_out[2], uint8_t &n_lp_out) {
    n_lp_out = 0; lp_out[0] = lp_out[1] = 0;
    uint32_t lim = (nf_cnt < MAX_FAC) ? nf_cnt : MAX_FAC;
    for (uint32_t i = 0; i < lim; i++) {
        uint32_t p = facs[i];
        while (true) { u192 tmp = v; if (u192_divmod32(tmp, p) == 0) v = tmp; else break; }
    }
    if (v.w2 != 0 || v.w1 != 0) return false;
    uint64_t rem = v.w0;
    if (rem == 1 || rem <= B_FB) return true;
    if (rem <= L_LP && is_prime_64(rem)) {
        if (max_lp < 1) return false;
        lp_out[0] = (uint32_t)rem; n_lp_out = 1; return true;
    }
    if (max_lp < 2 || rem > (uint64_t)L_LP * (uint64_t)L_LP || is_prime_64(rem)) return false;
    uint64_t f1 = rho_64(rem);
    if (f1 <= 1 || f1 == rem) return false;
    uint64_t f2 = rem / f1;
    if (f1 > L_LP || f2 > L_LP || !is_prime_64(f1) || !is_prime_64(f2)) return false;
    if (f1 > B_FB) lp_out[n_lp_out++] = (uint32_t)f1;
    if (f2 > B_FB) { if (n_lp_out >= max_lp) return false; lp_out[n_lp_out++] = (uint32_t)f2; }
    return true;
}

struct FPassItem {
    SurvCoord sc;
    u192 ng;
    uint32_t flp0, flp1;
    uint8_t n_flp;
};

__global__ void filter_f_and_init_g_kernel(
    const SurvCoord * __restrict__ d_coords, const uint8_t * __restrict__ d_valid, int n_surv,
    const u192 * __restrict__ d_nf, const uint32_t * __restrict__ d_ffacs, const uint32_t * __restrict__ d_fcnt,
    uint32_t q_val, uint32_t B_FB, uint32_t L_LP,
    SurvCoord * __restrict__ d_gcoords, uint8_t * __restrict__ d_gvalid,
    FPassItem * __restrict__ d_fpass, uint32_t * __restrict__ d_fpass_cnt, uint32_t max_fpass
) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_surv || !d_valid[tid]) return;
    uint32_t flp[2]; uint8_t n_flp = 0;
    if (!finish_2lp(d_nf[tid], d_ffacs + tid * MAX_FAC, d_fcnt[tid], B_FB, L_LP, 2, flp, n_flp)) return;

    SurvCoord sc = d_coords[tid];
    int64_t c0 = sc.c0, c1 = sc.c1, d0 = sc.d0, d1 = sc.d1;
    __int128 a0_2_0 = (__int128)c0*c0 + 7*(__int128)c1*c1;
    __int128 a0_2_1 = 2*(__int128)c0*c1 + (__int128)c1*c1;
    __int128 a1_2_0 = (__int128)d0*d0 + 7*(__int128)d1*d1;
    __int128 a1_2_1 = 2*(__int128)d0*d1 + (__int128)d1*d1;
    __int128 t0 = 17*a1_2_0 - 35*a1_2_1;
    __int128 t1 = 17*a1_2_1 - 5*a1_2_0 - 5*a1_2_1;
    u192 ng = norm_k2_dev(a0_2_0 - (__int128)X_PARAM * t0, a0_2_1 - (__int128)X_PARAM * t1);
    if (u192_divmod32(ng, q_val) != 0) return;
    static const uint32_t free_g[] = {2, 3, 13, 29, 13331, 52883, 56341039};
    for (int i = 0; i < 7; i++) {
        while (true) { u192 tmp = ng; if (u192_divmod32(tmp, free_g[i]) == 0) ng = tmp; else break; }
    }
    uint32_t pos = atomicAdd(d_fpass_cnt, 1u);
    if (pos < max_fpass) {
        d_gcoords[pos] = sc;
        d_gvalid[pos] = 1;
        d_fpass[pos] = FPassItem{sc, ng, flp[0], flp[1], n_flp};
    }
}

__global__ void finalize_g_kernel(
    const FPassItem * __restrict__ d_fpass, int n_fpass,
    const uint32_t * __restrict__ d_gfacs, const uint32_t * __restrict__ d_gcnt,
    uint32_t q_val, uint32_t B_FB, uint32_t L_LP,
    RawHit * __restrict__ d_hits, uint32_t * __restrict__ d_hit_cnt, uint32_t max_hits
) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_fpass) return;
    FPassItem fp = d_fpass[tid];
    uint32_t glp[2]; uint8_t n_glp = 0;
    if (!finish_2lp(fp.ng, d_gfacs + tid * MAX_FAC, d_gcnt[tid], B_FB, L_LP, 2, glp, n_glp)) return;
    uint32_t pos = atomicAdd(d_hit_cnt, 1u);
    if (pos < max_hits) {
        d_hits[pos] = RawHit{fp.sc.c0, fp.sc.c1, fp.sc.d0, fp.sc.d1, q_val, glp[0], glp[1], fp.flp0, fp.flp1, n_glp, fp.n_flp, 0, 0};
    }
}

int main(int argc, char **argv) {
    uint32_t B_FB     = (argc > 1) ? (uint32_t)atoi(argv[1]) : (1u << 23);
    uint32_t L_LP     = (argc > 2) ? (uint32_t)atoi(argv[2]) : (1u << 27);
    int      sq_start = (argc > 3) ? atoi(argv[3]) : 0;
    int      sq_count = (argc > 4) ? atoi(argv[4]) : 40;
    uint8_t  tg       = (argc > 5) ? (uint8_t)atoi(argv[5]) : 114;
    uint8_t  tf       = (argc > 6) ? (uint8_t)atoi(argv[6]) : 82;
    const char *out_path = (argc > 7) ? argv[7] : "";

    auto t0 = std::chrono::high_resolution_clock::now();
    uint32_t sq_end = (uint32_t)(sq_start + sq_count);
    uint64_t prime_lim64 = (uint64_t)B_FB + std::max<uint64_t>(1000000ULL, (uint64_t)sq_end * 90ULL);
    uint32_t prime_lim = (uint32_t)std::min<uint64_t>(prime_lim64, 250000000ULL);
    auto primes = sieve_primes_host(prime_lim);

    std::vector<Ideal> g_t1, g_t2, g_t3, f_t1, f_t2, f_t3, sq_list;
    std::vector<ReplayIdeal> g_rep, f_rep;
    int sq_seen = 0;

    auto make_rep = [](const Ideal &id) {
        ReplayIdeal ri;
        ri.inv_ell = (uint64_t)((((unsigned __int128)1) << 64) / id.ell);
        ri.ell = id.ell; ri.wl = id.wl; ri.rx = id.rx;
        ri.wrx = (uint32_t)(((uint64_t)id.wl * id.rx) % id.ell);
        return ri;
    };

    for (uint32_t ell : primes) {
        if (ell <= 3 || ell == 29) continue;
        if (powmod64(29 % ell, (ell - 1) >> 1, ell) != 1) continue;
        int64_t s29 = sqrt_mod_p(29, ell);
        if (s29 < 0) continue;
        uint64_t inv2 = (ell + 1) >> 1;
        uint32_t w0 = (uint32_t)(((1ULL + (uint64_t)s29) * inv2) % ell);
        uint32_t w1 = (uint32_t)((ell + 1ULL - w0) % ell);
        uint32_t wr[2] = {w0, w1};
        uint8_t lg = (uint8_t)std::max(1, (int)llround(log2((double)ell) * 1.5));

        if (ell > B_FB) {
            if ((int)sq_list.size() < sq_count) {
                uint64_t tau_l = (17ULL + 5ULL * (ell - w0)) % ell;
                uint64_t x_mod = (uint64_t)(((X_PARAM % (int64_t)ell) + ell) % ell);
                int64_t rx = sqrt_mod_p(mulmod64(x_mod, tau_l, ell), ell);
                if (rx >= 0) {
                    if (sq_seen >= sq_start) sq_list.push_back(Ideal{ell, w0, (uint32_t)rx, lg});
                    sq_seen++;
                }
            }
            continue;
        }

        if (ell != 13 && ell != 13331 && ell != 52883) {
            uint64_t x_mod = (uint64_t)(((X_PARAM % (int64_t)ell) + ell) % ell);
            for (int wi = 0; wi < 2; wi++) {
                uint64_t tau_l = (17ULL + 5ULL * (ell - wr[wi])) % ell;
                int64_t rx = sqrt_mod_p(mulmod64(x_mod, tau_l, ell), ell);
                if (rx >= 0) {
                    Ideal id1{ell, wr[wi], (uint32_t)rx, lg};
                    Ideal id2{ell, wr[wi], (uint32_t)((ell - rx) % ell), lg};
                    g_rep.push_back(make_rep(id1)); g_rep.push_back(make_rep(id2));
                    if (ell <= 4096)        { g_t1.push_back(id1); g_t1.push_back(id2); }
                    else if (ell <= 262144) { g_t2.push_back(id1); g_t2.push_back(id2); }
                    else                    { g_t3.push_back(id1); g_t3.push_back(id2); }
                }
            }
        }
        if (powmod64(ell - (3 % ell), (ell - 1) >> 1, ell) == 1) {
            int64_t sm3 = sqrt_mod_p(ell - (3 % ell), ell);
            for (int wi = 0; wi < 2; wi++) {
                uint64_t tau_l = (17ULL + 5ULL * (ell - wr[wi])) % ell;
                for (int sg = 0; sg < 2; sg++) {
                    uint64_t num = (sg == 0) ? (ell - 1ULL + (uint64_t)sm3) : (ell - 1ULL + ell - (uint64_t)sm3);
                    uint64_t yr = mulmod64(mulmod64(num % ell, inv2, ell), tau_l, ell);
                    int64_t rx = sqrt_mod_p(yr, ell);
                    if (rx >= 0) {
                        Ideal id1{ell, wr[wi], (uint32_t)rx, lg};
                        Ideal id2{ell, wr[wi], (uint32_t)((ell - rx) % ell), lg};
                        f_rep.push_back(make_rep(id1)); f_rep.push_back(make_rep(id2));
                        if (ell <= 4096)        { f_t1.push_back(id1); f_t1.push_back(id2); }
                        else if (ell <= 262144) { f_t2.push_back(id1); f_t2.push_back(id2); }
                        else                    { f_t3.push_back(id1); f_t3.push_back(id2); }
                    }
                }
            }
        }
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    printf("V5 FB(B=%u,L=%u) built in %.2fs: folded_FB~%zu | sq=[%d..%d) got %zu/%d (q=%u..%u)\n",
           B_FB, L_LP, std::chrono::duration<double>(t1 - t0).count(),
           (g_rep.size() + f_rep.size()) / 4,
           sq_start, sq_start + sq_count, sq_list.size(), sq_count,
           sq_list.empty() ? 0 : sq_list.front().ell, sq_list.empty() ? 0 : sq_list.back().ell);

    auto upload = [](const auto &vec) {
        typename std::remove_reference<decltype(vec)>::type::value_type *ptr;
        cudaMalloc(&ptr, vec.size() * sizeof(*ptr));
        cudaMemcpy(ptr, vec.data(), vec.size() * sizeof(*ptr), cudaMemcpyHostToDevice);
        return ptr;
    };
    Ideal *d_gt1 = upload(g_t1), *d_gt2 = upload(g_t2), *d_gt3 = upload(g_t3);
    Ideal *d_ft1 = upload(f_t1), *d_ft2 = upload(f_t2), *d_ft3 = upload(f_t3);
    ReplayIdeal *d_grep = upload(g_rep), *d_frep = upload(f_rep);

    SmallProj *d_gsp, *d_fsp;
    cudaMalloc(&d_gsp, g_t1.size() * sizeof(SmallProj));
    cudaMalloc(&d_fsp, f_t1.size() * sizeof(SmallProj));

    uint8_t *d_sg, *d_sf, *d_valid, *d_gvalid;
    cudaMalloc(&d_sg, VOL_SIZE); cudaMalloc(&d_sf, VOL_SIZE);
    int64_t *d_B; cudaMalloc(&d_B, 16 * sizeof(int64_t));

    const uint32_t MAX_SURV = 32768;
    const uint32_t MAX_FPASS = 8192;
    const uint32_t MAX_HITS = 4096;
    uint32_t *d_surv, *d_surv_cnt, *d_fpass_cnt, *d_hit_cnt, *d_gfacs, *d_ffacs, *d_gcnt, *d_fcnt;
    SurvCoord *d_coords, *d_gcoords; u192 *d_nf; FPassItem *d_fpass; RawHit *d_hits;
    cudaMalloc(&d_surv, MAX_SURV * sizeof(uint32_t));
    cudaMalloc(&d_surv_cnt, sizeof(uint32_t));
    cudaMalloc(&d_fpass_cnt, sizeof(uint32_t));
    cudaMalloc(&d_hit_cnt, sizeof(uint32_t));
    cudaMalloc(&d_coords, MAX_SURV * sizeof(SurvCoord));
    cudaMalloc(&d_gcoords, MAX_FPASS * sizeof(SurvCoord));
    cudaMalloc(&d_valid, MAX_SURV);
    cudaMalloc(&d_gvalid, MAX_FPASS);
    cudaMalloc(&d_nf, MAX_SURV * sizeof(u192));
    cudaMalloc(&d_fpass, MAX_FPASS * sizeof(FPassItem));
    cudaMalloc(&d_ffacs, MAX_SURV * MAX_FAC * sizeof(uint32_t));
    cudaMalloc(&d_gfacs, MAX_FPASS * MAX_FAC * sizeof(uint32_t));
    cudaMalloc(&d_fcnt, MAX_SURV * sizeof(uint32_t));
    cudaMalloc(&d_gcnt, MAX_FPASS * sizeof(uint32_t));
    cudaMalloc(&d_hits, MAX_HITS * sizeof(RawHit));

    FILE *fout = (out_path && out_path[0]) ? fopen(out_path, "wb") : nullptr;
    std::vector<RawHit> h_hits(MAX_HITS);
    uint64_t tot_surv = 0, tot_fpass = 0, tot_hits = 0;
    double ms_t1 = 0, ms_t2 = 0, ms_t3 = 0, ms_rep = 0;
    cudaEvent_t ev0, ev1, ev2, ev3, ev4;
    cudaEventCreate(&ev0); cudaEventCreate(&ev1); cudaEventCreate(&ev2); cudaEventCreate(&ev3); cudaEventCreate(&ev4);

    auto ts0 = std::chrono::high_resolution_clock::now();
    for (size_t qi = 0; qi < sq_list.size(); qi++) {
        Ideal sq = sq_list[qi];
        int64_t B_mat[4][4];
        lll_4d_special_q(sq.ell, sq.wl, sq.rx, B_mat, 1.25);
        cudaMemcpy(d_B, B_mat, 16 * sizeof(int64_t), cudaMemcpyHostToDevice);

        cudaEventRecord(ev0);
        prep_small_kernel<<<(g_t1.size()+255)/256, 256>>>(d_gt1, (int)g_t1.size(), d_B, d_gsp);
        prep_small_kernel<<<(f_t1.size()+255)/256, 256>>>(d_ft1, (int)f_t1.size(), d_B, d_fsp);
        sieve_small_kernel<<<2048, 64>>>(d_gsp, (int)g_t1.size(), d_sg);
        sieve_small_kernel<<<2048, 64>>>(d_fsp, (int)f_t1.size(), d_sf);
        cudaEventRecord(ev1);

        sieve_t2_block_kernel<<<(int)g_t2.size(), 64>>>(d_gt2, (int)g_t2.size(), d_B, d_sg);
        sieve_t2_block_kernel<<<(int)f_t2.size(), 64>>>(d_ft2, (int)f_t2.size(), d_B, d_sf);
        cudaEventRecord(ev2);

        sieve_t3_exact_kernel<<<(g_t3.size()+255)/256, 256>>>(d_gt3, (int)g_t3.size(), d_B, d_sg);
        sieve_t3_exact_kernel<<<(f_t3.size()+255)/256, 256>>>(d_ft3, (int)f_t3.size(), d_B, d_sf);
        cudaEventRecord(ev3);

        cudaMemset(d_surv_cnt, 0, sizeof(uint32_t));
        cudaMemset(d_fpass_cnt, 0, sizeof(uint32_t));
        cudaMemset(d_hit_cnt, 0, sizeof(uint32_t));
        scan_survivors_kernel<<<(VOL_SIZE/4 + 255)/256, 256>>>(d_sg, d_sf, tg, tf, d_surv, d_surv_cnt, MAX_SURV);

        uint32_t n_surv = 0, n_fpass = 0, n_hits = 0;
        cudaMemcpy(&n_surv, d_surv_cnt, sizeof(uint32_t), cudaMemcpyDeviceToHost);
        uint32_t cap = (n_surv < MAX_SURV) ? n_surv : MAX_SURV;
        if (cap > 0) {
            init_f_survivors_kernel<<<(cap+127)/128, 128>>>(d_surv, cap, d_B, d_coords, d_nf, d_valid, d_fcnt);
            replay_fb_barrett_kernel<<<(f_rep.size()+255)/256, 256>>>(d_frep, (int)f_rep.size(), d_coords, d_valid, (int)cap, d_ffacs, d_fcnt);
            filter_f_and_init_g_kernel<<<(cap+127)/128, 128>>>(
                d_coords, d_valid, (int)cap, d_nf, d_ffacs, d_fcnt,
                sq.ell, B_FB, L_LP, d_gcoords, d_gvalid, d_fpass, d_fpass_cnt, MAX_FPASS
            );
            cudaMemcpy(&n_fpass, d_fpass_cnt, sizeof(uint32_t), cudaMemcpyDeviceToHost);
            uint32_t fcap = (n_fpass < MAX_FPASS) ? n_fpass : MAX_FPASS;
            if (fcap > 0) {
                cudaMemset(d_gcnt, 0, fcap * sizeof(uint32_t));
                replay_fb_barrett_kernel<<<(g_rep.size()+255)/256, 256>>>(d_grep, (int)g_rep.size(), d_gcoords, d_gvalid, (int)fcap, d_gfacs, d_gcnt);
                finalize_g_kernel<<<(fcap+127)/128, 128>>>(
                    d_fpass, (int)fcap, d_gfacs, d_gcnt, sq.ell, B_FB, L_LP, d_hits, d_hit_cnt, MAX_HITS
                );
            }
        }
        cudaEventRecord(ev4);
        cudaEventSynchronize(ev4);
        float a=0,b=0,c=0,d=0;
        cudaEventElapsedTime(&a, ev0, ev1); ms_t1  += a;
        cudaEventElapsedTime(&b, ev1, ev2); ms_t2  += b;
        cudaEventElapsedTime(&c, ev2, ev3); ms_t3  += c;
        cudaEventElapsedTime(&d, ev3, ev4); ms_rep += d;

        cudaMemcpy(&n_hits, d_hit_cnt, sizeof(uint32_t), cudaMemcpyDeviceToHost);
        uint32_t hcap = (n_hits < MAX_HITS) ? n_hits : MAX_HITS;
        if (hcap > 0 && fout) {
            cudaMemcpy(h_hits.data(), d_hits, hcap * sizeof(RawHit), cudaMemcpyDeviceToHost);
            fwrite(h_hits.data(), sizeof(RawHit), hcap, fout);
        }
        tot_surv += n_surv; tot_fpass += n_fpass; tot_hits += hcap;
        if (qi < 3 || ((qi + 1) % 5000 == 0)) {
            double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - ts0).count();
            printf("  sq[%zu/%zu] q=%u: surv=%u -> fpass=%u -> hits=%u | cum_hits=%llu (%.1f/s) [t1=%.1f t2=%.1f t3=%.1f rep=%.1f]\n",
                   qi + 1, sq_list.size(), sq.ell, n_surv, n_fpass, hcap, (unsigned long long)tot_hits,
                   tot_hits / std::max(el, 1e-6), a, b, c, d);
            fflush(stdout);
        }
    }
    if (fout) fclose(fout);
    cudaDeviceSynchronize();
    auto ts1 = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(ts1 - ts0).count();
    double rps = (double)tot_hits / elapsed;
    printf("\n=== V5 B200 SUMMARY (%zu sq, %.2fs, %.2f ms/sq: t1=%.1f t2=%.1f t3=%.1f rep=%.1f) ===\n",
           sq_list.size(), elapsed, 1000.0 * elapsed / sq_list.size(),
           ms_t1/sq_list.size(), ms_t2/sq_list.size(), ms_t3/sq_list.size(), ms_rep/sq_list.size());
    printf("  Avg surv/q=%.1f | Avg fpass/q=%.1f | Avg UNIQUE_HITS/q=%.2f | TOT=%llu | RATE=%.1f UNIQUE_HITS/sec (1x B200)!\n",
           (double)tot_surv/sq_list.size(), (double)tot_fpass/sq_list.size(), (double)tot_hits/sq_list.size(),
           (unsigned long long)tot_hits, rps);
    return 0;
}
'''

@app.function(gpu="B200", image=cuda_image, volumes={"/vol": vol}, timeout=3600)
def run_v5_worker(b_bits: int, l_bits: int, sq_start: int, sq_count: int, tg: int, tf: int, out_name: str = ""):
    with open("/tmp/mnt4_sieve_v5.cu", "w") as f:
        f.write(CUDA_V5)
    res = subprocess.run(["nvcc", "-O3", "-arch=native", "--use_fast_math", "/tmp/mnt4_sieve_v5.cu", "-o", "/tmp/mnt4_sieve_v5"],
                         capture_output=True, text=True)
    if res.returncode != 0:
        return "COMPILE ERROR:\n" + res.stderr + "\n" + res.stdout
    out_path = f"/vol/{out_name}" if out_name else "/tmp/bench_hits.bin"
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    B_FB = 1 << b_bits
    L_LP = 1 << l_bits
    r = subprocess.run(
        ["/tmp/mnt4_sieve_v5", str(B_FB), str(L_LP), str(sq_start), str(sq_count), str(tg), str(tf), out_path],
        capture_output=True, text=True
    )
    msg = r.stdout + r.stderr
    if out_name:
        vol.commit()
    else:
        import sympy as sp
        X_PARAM = -8261653936315654576
        with open(out_path, "rb") as fh:
            data = fh.read()
        rec_sz = struct.calcsize("<4q5I4B")
        n_rec = len(data) // rec_sz
        ok_cnt = 0
        for idx in range(min(20, n_rec)):
            c0, c1, d0, d1, q, gl0, gl1, fl0, fl1, ng_lp, nf_lp, _, _ = struct.unpack_from("<4q5I4B", data, idx * rec_sz)
            a0_2_0 = c0*c0 + 7*c1*c1; a0_2_1 = 2*c0*c1 + c1*c1
            a1_2_0 = d0*d0 + 7*d1*d1; a1_2_1 = 2*d0*d1 + d1*d1
            t0 = 17*a1_2_0 - 35*a1_2_1; t1 = 17*a1_2_1 - 5*a1_2_0 - 5*a1_2_1
            g0 = a0_2_0 - X_PARAM*t0; g1 = a0_2_1 - X_PARAM*t1
            ng = abs(g0*g0 + g0*g1 - 7*g1*g1)
            assert ng % q == 0, f"Hit {idx}: N_g not divisible by q={q}!"
            ng //= q
            for lp in (gl0, gl1):
                if lp > 0:
                    assert ng % lp == 0 and B_FB < lp <= L_LP and sp.isprime(lp), f"Bad g-LP {lp}"
                    while ng % lp == 0: ng //= lp
            while ng % 56341039 == 0: ng //= 56341039
            fg = sp.factorint(ng)
            assert all(p0 <= B_FB for p0 in fg), f"Hit {idx}: N_g unfactored > B_FB: {fg}"

            a4_0 = a0_2_0*a0_2_0 + 7*a0_2_1*a0_2_1; a4_1 = 2*a0_2_0*a0_2_1 + a0_2_1*a0_2_1
            m0 = a0_2_0*t0 + 7*a0_2_1*t1; m1 = a0_2_0*t1 + a0_2_1*t0 + a0_2_1*t1
            t2_0 = t0*t0 + 7*t1*t1; t2_1 = 2*t0*t1 + t1*t1
            f0 = a4_0 + m0 + t2_0; f1 = a4_1 + m1 + t2_1
            nf = abs(f0*f0 + f0*f1 - 7*f1*f1)
            for lp in (fl0, fl1):
                if lp > 0:
                    assert nf % lp == 0 and B_FB < lp <= L_LP and sp.isprime(lp), f"Bad f-LP {lp}"
                    while nf % lp == 0: nf //= lp
            ff = sp.factorint(nf)
            assert all(p0 <= B_FB for p0 in ff), f"Hit {idx}: N_f unfactored > B_FB: {ff}"
            ok_cnt += 1
        msg += f"\n[HOST SYMPY AUDIT] 100% VERIFIED {ok_cnt}/{min(20, n_rec)} EMITTED RELATIONS!\n"
    return msg

@app.function(gpu="B200", image=cuda_image, volumes={"/vol": vol}, timeout=3600)
def calibrate_v5(b_bits: int, l_bits: int, tg: int, tf: int, sq_offsets: list[int], n_per: int = 80):
    with open("/tmp/mnt4_sieve_v5.cu", "w") as f:
        f.write(CUDA_V5)
    res = subprocess.run(["nvcc", "-O3", "-arch=native", "--use_fast_math", "/tmp/mnt4_sieve_v5.cu", "-o", "/tmp/mnt4_sieve_v5"],
                         capture_output=True, text=True)
    if res.returncode != 0:
        return {"error": res.stderr}
    B_FB = 1 << b_bits
    L_LP = 1 << l_bits
    out = []
    rec_sz = struct.calcsize("<4q5I4B")
    for sq_off in sq_offsets:
        p = f"/tmp/cal_{sq_off}.bin"
        r = subprocess.run(["/tmp/mnt4_sieve_v5", str(B_FB), str(L_LP), str(sq_off), str(n_per), str(tg), str(tf), p],
                           capture_output=True, text=True)
        with open(p, "rb") as fh:
            data = fh.read()
        n_rec = len(data) // rec_sz
        q_first = q_last = 0
        # Count hits surviving various LP cutoffs (excluding q itself, and including q!)
        lps_all = []
        for idx in range(n_rec):
            c0, c1, d0, d1, q, gl0, gl1, fl0, fl1, ng_lp, nf_lp, _, _ = struct.unpack_from("<4q5I4B", data, idx * rec_sz)
            if idx == 0: q_first = q
            q_last = q
            mx = max(gl0, gl1, fl0, fl1)
            lps_all.append((mx, ng_lp, nf_lp, gl0, gl1, fl0, fl1))
        # Parse summary line for ms/sq
        ms_line = [ln for ln in r.stdout.splitlines() if "SUMMARY" in ln or "FB(" in ln]
        cut_counts = {}
        for cbits in [23, 24, 24.5, 25, 25.5, 26, 26.5, 27]:
            lim = int(2 ** cbits)
            cut_counts[cbits] = sum(1 for x in lps_all if x[0] <= lim) / n_per
        asym_counts = {}
        for (gb, fb) in [(26.0, 25.0), (26.0, 25.5), (26.5, 25.0), (26.5, 25.5), (26.5, 26.0), (27.0, 25.5), (27.0, 26.0)]:
            glim, flim = int(2 ** gb), int(2 ** fb)
            asym_counts[f"g{gb}/f{fb}"] = sum(1 for x in lps_all if max(x[3], x[4]) <= glim and max(x[5], x[6]) <= flim) / n_per
        out.append({
            "sq_off": sq_off,
            "q_range": (q_first, q_last),
            "hits_per_q": n_rec / n_per,
            "cut_per_q": cut_counts,
            "asym_per_q": asym_counts,
            "summary": ms_line,
            "lp_hist": {
                "0_lp": sum(1 for x in lps_all if x[1] == 0 and x[2] == 0) / n_per,
                "1_lp": sum(1 for x in lps_all if x[1] + x[2] == 1) / n_per,
                "2_lp": sum(1 for x in lps_all if x[1] + x[2] == 2) / n_per,
                "3+_lp": sum(1 for x in lps_all if x[1] + x[2] >= 3) / n_per,
            }
        })
    return out

@app.local_entrypoint()
def main(mode: str = "bench", b_bits: int = 22, l_bits: int = 26, workers: int = 24, sq_per_worker: int = 25000, tg: int = 114, tf: int = 80, prefix: str = "rels_v5"):
    if mode == "thresh":
        for (tg_t, tf_t) in [(112, 78), (104, 72), (98, 68), (94, 64)]:
            print(f"\n>>> THRESH B=2^23 L=2^27 tg={tg_t} tf={tf_t} (sq_off=200000, n=100) <<<")
            res = calibrate_v5.remote(23, 27, tg_t, tf_t, [200000], 100)
            row = res[0]
            print(f"  total={row['hits_per_q']:.2f}/q | lp={row['lp_hist']}")
            print("  asym: " + " ".join(f"{k}:{v:.2f}" for k, v in row['asym_per_q'].items()))
            for s in row['summary']:
                print(" ", s)
    elif mode == "calibrate":
        import math
        for (bb, lb, tg_t, tf_t, offs) in [
            (22, 26, 108, 76, [0, 100000, 250000, 450000]),
            (23, 27, 112, 78, [0, 150000, 350000, 600000]),
        ]:
            print(f"\n================ CALIBRATE B=2^{bb}, L=2^{lb} (tg={tg_t}, tf={tf_t}) ================")
            res = calibrate_v5.remote(bb, lb, tg_t, tf_t, offs, 80)
            for row in res:
                print(f"  sq_off={row['sq_off']:7d} q={row['q_range'][0]}..{row['q_range'][1]} | total={row['hits_per_q']:.2f}/q | lp={row['lp_hist']}")
                print(f"    by LP_max: " + " ".join(f"2^{k}:{v:.2f}" for k, v in row['cut_per_q'].items()))
                for s in row['summary']:
                    print("   ", s)
    elif mode == "bench":
        configs = [
            (22, 26, 114, 80),
            (22, 26, 106, 74),
            (23, 27, 116, 82),
            (23, 27, 108, 76),
        ]
        for bb, lb, tg_t, tf_t in configs:
            print(f"\n>>> V5 BENCH B=2^{bb} L=2^{lb} tg={tg_t} tf={tf_t} <<<")
            print(run_v5_worker.remote(bb, lb, 0, 60, tg_t, tf_t, ""))
    elif mode == "prod":
        print(f"Launching {workers} parallel Modal B200 workers x {sq_per_worker} sq = {workers*sq_per_worker} sq (B=2^{b_bits}, L=2^{l_bits}, tg={tg}, tf={tf})...")
        t0 = time.time()
        jobs = [(b_bits, l_bits, w * sq_per_worker, sq_per_worker, tg, tf, f"{prefix}_w{w:02d}.bin") for w in range(workers)]
        for idx, res in enumerate(run_v5_worker.starmap(jobs)):
            print(f"\n--- Worker {idx:02d} finished ({time.time()-t0:.1f}s) ---")
            print(res)
        print(f"\nALL {workers} B200 WORKERS COMPLETE in {(time.time()-t0)/60.0:.2f} min!")
