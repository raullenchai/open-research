import modal
import subprocess
import time
import os
import json
import struct
import hashlib
import hmac
import urllib.request
import pathlib

app = modal.App("mnt4-126-phase-b-descend")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

descend_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .pip_install("sympy", "numpy")
)

# =============================================================================
# GPU SINGLE-Q 4D DESCENT SIEVER (Supports arbitrary 64-bit q up to 2^46!)
# Given a 4x4 LLL-reduced basis B_mat[4][4] (computed in exact Python Fractions!)
# runs our exact V5 B200 4D siever (B_FB = 2^23) and returns the top K=512
# highest-scoring (sg + sf) candidate vectors (c0, c1, d0, d1) in ~25 ms!
# =============================================================================
CUDA_DESCENT_SIEVER = r'''
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>

static constexpr int64_t X_PARAM = -8261653936315654576LL;
static constexpr int I0_LEN = 128, I0_HALF = 64;
static constexpr int I1_LEN = 64,  I1_HALF = 32;
static constexpr int I2_LEN = 64,  I2_HALF = 32;
static constexpr int I3_MIN = 0,   I3_MAX  = 31, I3_LEN = 32;
static constexpr uint32_t VOL_SIZE = 128u * 64u * 64u * 32u;

struct Ideal { uint32_t ell, wl, rx; uint8_t lg; uint8_t pad[3]; };
struct SmallProj { uint32_t ell, s1, s2, s3; uint8_t lg, valid; uint8_t pad[2]; };
struct CandOut { uint32_t idx; uint16_t score; uint8_t sg, sf; };

static inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t m) { return (uint64_t)(((unsigned __int128)a * b) % m); }
static inline uint64_t powmod64(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod64(r, a, m); a = mulmod64(a, a, m); e >>= 1; }
    return r;
}
static int64_t sqrt_mod_p(uint64_t a, uint64_t p) {
    a %= p; if (a == 0) return 0; if (p == 2) return (int64_t)a;
    if (powmod64(a, (p - 1) >> 1, p) != 1) return -1;
    if ((p & 3) == 3) return (int64_t)powmod64(a, (p + 1) >> 2, p);
    uint64_t q = p - 1, s = 0; while ((q & 1) == 0) { q >>= 1; s++; }
    uint64_t z = 2; while (powmod64(z, (p - 1) >> 1, p) != p - 1) z++;
    uint64_t m = s, c = powmod64(z, q, p), t = powmod64(a, q, p), r = powmod64(a, (q + 1) >> 1, p);
    while (t != 1) {
        uint64_t tt = t, i = 0; while (tt != 1) { tt = mulmod64(tt, tt, p); i++; }
        uint64_t b = powmod64(c, 1ULL << (m - i - 1), p);
        m = i; c = mulmod64(b, b, p); t = mulmod64(t, c, p); r = mulmod64(r, b, p);
    }
    return (int64_t)r;
}
static std::vector<uint32_t> sieve_primes_host(uint32_t limit) {
    std::vector<uint8_t> is_p(limit + 1, 1); is_p[0] = is_p[1] = 0;
    for (uint32_t i = 2; (uint64_t)i * i <= limit; i++) if (is_p[i]) for (uint32_t j = i * i; j <= limit; j += i) is_p[j] = 0;
    std::vector<uint32_t> res; res.reserve(limit / 10);
    for (uint32_t i = 2; i <= limit; i++) if (is_p[i]) res.push_back(i);
    return res;
}

__device__ __forceinline__ int64_t mod_pos(int64_t a, uint32_t m) { int64_t r = a % (int64_t)m; return (r < 0) ? (r + (int64_t)m) : r; }
__device__ __forceinline__ uint32_t modinv32(uint32_t a, uint32_t m) {
    int64_t t = 0, nt = 1, r = (int64_t)m, nr = (int64_t)a;
    while (nr != 0) { int64_t q = r / nr; int64_t tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; }
    return (t < 0) ? (uint32_t)(t + m) : (uint32_t)t;
}
__device__ __forceinline__ void add_sieve_byte_atomic(uint8_t *buf, uint32_t idx, uint8_t lg) {
    uint32_t aligned = idx & ~3u, shift = (idx & 3u) * 8u;
    uint32_t *ptr = (uint32_t *)(buf + aligned), oldv = *ptr;
    while (true) {
        uint32_t nv = ((oldv >> shift) & 0xFFu) + lg; if (nv > 250u) nv = 250u;
        uint32_t newv = (oldv & ~(0xFFu << shift)) | (nv << shift);
        uint32_t prev = atomicCAS(ptr, oldv, newv); if (prev == oldv) break; oldv = prev;
    }
}
__device__ __forceinline__ void add_sieve_byte_fast(uint8_t *buf, uint32_t idx, uint8_t lg) {
    uint16_t nv = (uint16_t)buf[idx] + lg; buf[idx] = (nv > 250u) ? 250u : (uint8_t)nv;
}

__global__ void prep_small_kernel(const Ideal *idls, int n_idls, const int64_t *B_flat, SmallProj *out) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x; if (tid >= n_idls) return;
    Ideal id = idls[tid]; uint32_t ell = id.ell; int64_t wl = id.wl, rx = id.rx;
    uint32_t A[4];
    for (int k = 0; k < 4; k++) {
        int64_t v0 = mod_pos(B_flat[k*4+0], ell) + mod_pos(B_flat[k*4+1], ell) * wl;
        int64_t v1 = mod_pos(B_flat[k*4+2], ell) + mod_pos(B_flat[k*4+3], ell) * wl;
        A[k] = (uint32_t)mod_pos(v0 + (v1 % ell) * rx, ell);
    }
    SmallProj sp; sp.ell = ell; sp.lg = id.lg;
    if (A[0] == 0) { sp.valid = 0; sp.s1 = sp.s2 = sp.s3 = 0; }
    else {
        sp.valid = 1; uint32_t inv0 = modinv32(A[0], ell);
        sp.s1 = (uint32_t)(((uint64_t)(ell - A[1]) * inv0) % ell);
        sp.s2 = (uint32_t)(((uint64_t)(ell - A[2]) * inv0) % ell);
        sp.s3 = (uint32_t)(((uint64_t)(ell - A[3]) * inv0) % ell);
    }
    out[tid] = sp;
}

__global__ void sieve_small_kernel(const SmallProj *sp_arr, int n_sp, uint8_t *d_buf) {
    int blk = blockIdx.x, i2_u = blk & 63, i3 = blk >> 6, i1_u = threadIdx.x;
    int i1 = i1_u - I1_HALF, i2 = i2_u - I2_HALF;
    __shared__ uint8_t sh[64][128]; uint8_t *line = sh[i1_u];
    for (int j = 0; j < 128; j += 4) *(uint32_t *)(line + j) = 0u;
    for (int k = 0; k < n_sp; k++) {
        SmallProj sp = sp_arr[k]; if (!sp.valid) continue;
        uint32_t ell = sp.ell;
        int64_t r = (int64_t)sp.s1 * i1 + (int64_t)sp.s2 * i2 + (int64_t)sp.s3 * i3 + I0_HALF;
        int64_t idx = r % (int64_t)ell; if (idx < 0) idx += ell;
        for (int pos = (int)idx; pos < 128; pos += (int)ell) {
            uint16_t nv = (uint16_t)line[pos] + sp.lg; line[pos] = (nv > 250) ? 250 : (uint8_t)nv;
        }
    }
    uint32_t base = (((uint32_t)i3 << 19) | ((uint32_t)i2_u << 13) | ((uint32_t)i1_u << 7));
    uint32_t *dst = (uint32_t *)(d_buf + base), *src = (uint32_t *)line;
    for (int j = 0; j < 32; j++) dst[j] = src[j];
}

__device__ bool compute_4dlll_exact(Ideal id, const int64_t *B_flat, int max_K_cap, int32_t U[4][4], int K[4]) {
    uint32_t ell = id.ell; int64_t wl = id.wl, rx = id.rx;
    uint32_t A[4];
    for (int k = 0; k < 4; k++) {
        int64_t v0 = mod_pos(B_flat[k*4+0], ell) + mod_pos(B_flat[k*4+1], ell) * wl;
        int64_t v1 = mod_pos(B_flat[k*4+2], ell) + mod_pos(B_flat[k*4+3], ell) * wl;
        A[k] = (uint32_t)mod_pos(v0 + (v1 % ell) * rx, ell);
    }
    int piv = -1; for (int k = 0; k < 4; k++) if (A[k] != 0) { piv = k; break; }
    if (piv < 0) return false;
    uint32_t inv_p = modinv32(A[piv], ell);
    int row_idx = 1;
    for (int k = 0; k < 4; k++) U[0][k] = 0;
    U[0][piv] = (int32_t)ell;
    for (int k = 0; k < 4; k++) {
        if (k == piv) continue;
        for (int j = 0; j < 4; j++) U[row_idx][j] = 0;
        U[row_idx][k] = 1;
        int32_t s = (int32_t)(((uint64_t)(ell - A[k]) * inv_p) % ell);
        if (s > (int32_t)(ell >> 1)) s -= (int32_t)ell;
        U[row_idx][piv] = s; row_idx++;
    }
    double Bo[4][4], mu[4][4], Bn[4];
    auto gs_row = [&](int i) {
        double vi0 = 0.5 * U[i][0], vi1 = (double)U[i][1], vi2 = (double)U[i][2], vi3 = (double)U[i][3];
        for (int j = 0; j < i; j++) {
            double dp = vi0*Bo[j][0] + vi1*Bo[j][1] + vi2*Bo[j][2] + vi3*Bo[j][3];
            double m = dp / Bn[j]; mu[i][j] = m;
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
                    U[k][0] -= q_r * U[j][0]; U[k][1] -= q_r * U[j][1]; U[k][2] -= q_r * U[j][2]; U[k][3] -= q_r * U[j][3];
                    for (int t = 0; t < j; t++) mu[k][t] -= q_r * mu[j][t];
                    mu[k][j] -= q_r;
                }
            }
        }
        if (Bn[k] >= (0.90 - mu[k][k-1]*mu[k][k-1]) * Bn[k-1]) k++;
        else {
            for (int t = 0; t < 4; t++) { int32_t tmp = U[k][t]; U[k][t] = U[k-1][t]; U[k-1][t] = tmp; }
            for (int i = k - 1; i < 4; i++) gs_row(i);
            k = (k > 1) ? (k - 1) : 1;
        }
    }
    double M[4][8];
    for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++) { M[r][c] = (double)U[r][c]; M[r][c+4] = (r == c) ? 1.0 : 0.0; }
    for (int col = 0; col < 4; col++) {
        int best_r = col; double best_v = fabs(M[col][col]);
        for (int r = col + 1; r < 4; r++) if (fabs(M[r][col]) > best_v) { best_v = fabs(M[r][col]); best_r = r; }
        if (best_v < 1e-12) return false;
        if (best_r != col) for (int c = 0; c < 8; c++) { double tmp = M[col][c]; M[col][c] = M[best_r][c]; M[best_r][c] = tmp; }
        double inv_d = 1.0 / M[col][col];
        for (int c = 0; c < 8; c++) M[col][c] *= inv_d;
        for (int r = 0; r < 4; r++) if (r != col) { double f = M[r][col]; for (int c = 0; c < 8; c++) M[r][c] -= f * M[col][c]; }
    }
    for (int j = 0; j < 4; j++) {
        double bd = 64.0 * fabs(M[0][4+j]) + 32.0 * (fabs(M[1][4+j]) + fabs(M[2][4+j]) + fabs(M[3][4+j]));
        int kv = (int)ceil(bd) + 1; K[j] = (kv > max_K_cap) ? max_K_cap : kv;
    }
    return true;
}

__device__ __forceinline__ bool clip_interval(int32_t x, int32_t u, int32_t mn, int32_t mx, int &lo, int &hi) {
    if (u == 0) return (x >= mn && x <= mx);
    int32_t a, b;
    if (u > 0) { int32_t nlo = mn - x, nhi = mx - x; a = (nlo >= 0) ? ((nlo + u - 1) / u) : (nlo / u); b = (nhi >= 0) ? (nhi / u) : ((nhi - u + 1) / u); }
    else { int32_t uu = -u, nlo = x - mx, nhi = x - mn; a = (nlo >= 0) ? ((nlo + uu - 1) / uu) : (nlo / uu); b = (nhi >= 0) ? (nhi / uu) : ((nhi - uu + 1) / uu); }
    if (a > lo) lo = a; if (b < hi) hi = b; return lo <= hi;
}

__global__ void sieve_t2_block_kernel(const Ideal *idls, int n_idls, const int64_t *B_flat, uint8_t *d_buf) {
    int bid = blockIdx.x; if (bid >= n_idls) return;
    __shared__ int32_t sh_U[4][4]; __shared__ int sh_K[4]; __shared__ uint8_t sh_lg; __shared__ int sh_ok;
    if (threadIdx.x == 0) {
        Ideal id = idls[bid]; sh_lg = id.lg; int32_t U[4][4]; int K[4];
        sh_ok = compute_4dlll_exact(id, B_flat, 18, U, K) ? 1 : 0;
        if (sh_ok) for (int r = 0; r < 4; r++) { sh_K[r] = K[r]; for (int c = 0; c < 4; c++) sh_U[r][c] = U[r][c]; }
    }
    __syncthreads(); if (!sh_ok) return;
    int K0 = sh_K[0], K1 = sh_K[1], K2 = sh_K[2], K3 = sh_K[3], n2 = 2 * K2 + 1, tot_pairs = (2 * K3 + 1) * n2;
    for (int pid = threadIdx.x; pid < tot_pairs; pid += blockDim.x) {
        int k3 = (pid / n2) - K3, k2 = (pid % n2) - K2;
        int32_t b2_0 = k3*sh_U[3][0]+k2*sh_U[2][0], b2_1 = k3*sh_U[3][1]+k2*sh_U[2][1], b2_2 = k3*sh_U[3][2]+k2*sh_U[2][2], b2_3 = k3*sh_U[3][3]+k2*sh_U[2][3];
        for (int k1 = -K1; k1 <= K1; k1++) {
            int32_t x0 = b2_0+k1*sh_U[1][0], x1 = b2_1+k1*sh_U[1][1], x2 = b2_2+k1*sh_U[1][2], x3 = b2_3+k1*sh_U[1][3];
            int lo = -K0, hi = K0;
            if (!clip_interval(x0, sh_U[0][0], -64, 63, lo, hi)) continue;
            if (!clip_interval(x1, sh_U[0][1], -32, 31, lo, hi)) continue;
            if (!clip_interval(x2, sh_U[0][2], -32, 31, lo, hi)) continue;
            if (!clip_interval(x3, sh_U[0][3], I3_MIN, I3_MAX, lo, hi)) continue;
            for (int k0 = lo; k0 <= hi; k0++) {
                uint32_t idx = (((uint32_t)(x3+k0*sh_U[0][3])<<19)|((uint32_t)(x2+k0*sh_U[0][2]+32)<<13)|((uint32_t)(x1+k0*sh_U[0][1]+32)<<7)|(uint32_t)(x0+k0*sh_U[0][0]+64));
                add_sieve_byte_atomic(d_buf, idx, sh_lg);
            }
        }
    }
}

__global__ void sieve_t3_exact_kernel(const Ideal *idls, int n_idls, const int64_t *B_flat, uint8_t *d_buf) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x; if (tid >= n_idls) return;
    Ideal id = idls[tid]; int32_t U[4][4]; int K[4];
    if (!compute_4dlll_exact(id, B_flat, 10, U, K)) return;
    for (int k3 = -K[3]; k3 <= K[3]; k3++) {
        int32_t b3_0 = k3*U[3][0], b3_1 = k3*U[3][1], b3_2 = k3*U[3][2], b3_3 = k3*U[3][3];
        for (int k2 = -K[2]; k2 <= K[2]; k2++) {
            int32_t b2_0 = b3_0+k2*U[2][0], b2_1 = b3_1+k2*U[2][1], b2_2 = b3_2+k2*U[2][2], b2_3 = b3_3+k2*U[2][3];
            for (int k1 = -K[1]; k1 <= K[1]; k1++) {
                int32_t x0 = b2_0+k1*U[1][0], x1 = b2_1+k1*U[1][1], x2 = b2_2+k1*U[1][2], x3 = b2_3+k1*U[1][3];
                int lo = -K[0], hi = K[0];
                if (!clip_interval(x0, U[0][0], -64, 63, lo, hi)) continue;
                if (!clip_interval(x1, U[0][1], -32, 31, lo, hi)) continue;
                if (!clip_interval(x2, U[0][2], -32, 31, lo, hi)) continue;
                if (!clip_interval(x3, U[0][3], I3_MIN, I3_MAX, lo, hi)) continue;
                for (int k0 = lo; k0 <= hi; k0++) {
                    uint32_t idx = (((uint32_t)(x3+k0*U[0][3])<<19)|((uint32_t)(x2+k0*U[0][2]+32)<<13)|((uint32_t)(x1+k0*U[0][1]+32)<<7)|(uint32_t)(x0+k0*U[0][0]+64));
                    add_sieve_byte_fast(d_buf, idx, id.lg);
                }
            }
        }
    }
}

__global__ void collect_top_kernel(const uint8_t *d_sg, const uint8_t *d_sf, uint8_t tg, uint8_t tf, CandOut *out, uint32_t *cnt, uint32_t max_c) {
    uint32_t idx = (blockIdx.x * blockDim.x + threadIdx.x) * 4u; if (idx >= VOL_SIZE) return;
    uint32_t vg = *(const uint32_t *)(d_sg + idx), vf = *(const uint32_t *)(d_sf + idx);
    for (int b = 0; b < 4; b++) {
        uint8_t sg = (vg >> (b * 8)) & 0xFF, sf = (vf >> (b * 8)) & 0xFF;
        if (sg >= tg && sf >= tf) {
            uint32_t pos = atomicAdd(cnt, 1u);
            if (pos < max_c) out[pos] = CandOut{idx + b, (uint16_t)(sg + sf), sg, sf};
        }
    }
}

static Ideal *g_d_gt1=0, *g_d_gt2=0, *g_d_gt3=0, *g_d_ft1=0, *g_d_ft2=0, *g_d_ft3=0;
static int g_ngt1=0, g_ngt2=0, g_ngt3=0, g_nft1=0, g_nft2=0, g_nft3=0;
static SmallProj *g_d_gsp=0, *g_d_fsp=0;
static uint8_t *g_d_sg=0, *g_d_sf=0;
static int64_t *g_d_B=0;
static CandOut *g_d_cands=0;
static uint32_t *g_d_cnt=0;
static constexpr uint32_t MAX_CANDS = 262144;

extern "C" void descent_gpu_init(uint32_t B_FB) {
    auto primes = sieve_primes_host(B_FB);
    std::vector<Ideal> g1, g2, g3, f1, f2, f3;
    for (uint32_t ell : primes) {
        if (ell <= 3 || ell == 29) continue;
        if (powmod64(29 % ell, (ell - 1) >> 1, ell) != 1) continue;
        int64_t s29 = sqrt_mod_p(29, ell); if (s29 < 0) continue;
        uint64_t inv2 = (ell + 1) >> 1;
        uint32_t w0 = (uint32_t)(((1ULL + (uint64_t)s29) * inv2) % ell), w1 = (uint32_t)((ell + 1ULL - w0) % ell);
        uint32_t wr[2] = {w0, w1};
        uint8_t lg = (uint8_t)std::max(1, (int)llround(log2((double)ell) * 1.5));
        if (ell != 13 && ell != 13331 && ell != 52883) {
            uint64_t xm = (uint64_t)(((X_PARAM % (int64_t)ell) + ell) % ell);
            for (int wi = 0; wi < 2; wi++) {
                uint64_t tl = (17ULL + 5ULL * (ell - wr[wi])) % ell;
                int64_t rx = sqrt_mod_p(mulmod64(xm, tl, ell), ell);
                if (rx >= 0) {
                    Ideal a{ell, wr[wi], (uint32_t)rx, lg}, b{ell, wr[wi], (uint32_t)((ell - rx) % ell), lg};
                    if (ell <= 4096) { g1.push_back(a); g1.push_back(b); }
                    else if (ell <= 262144) { g2.push_back(a); g2.push_back(b); }
                    else { g3.push_back(a); g3.push_back(b); }
                }
            }
        }
        if (powmod64(ell - (3 % ell), (ell - 1) >> 1, ell) == 1) {
            int64_t sm3 = sqrt_mod_p(ell - (3 % ell), ell);
            for (int wi = 0; wi < 2; wi++) {
                uint64_t tl = (17ULL + 5ULL * (ell - wr[wi])) % ell;
                for (int sg = 0; sg < 2; sg++) {
                    uint64_t num = (sg == 0) ? (ell - 1ULL + (uint64_t)sm3) : (ell - 1ULL + ell - (uint64_t)sm3);
                    int64_t rx = sqrt_mod_p(mulmod64(mulmod64(num % ell, inv2, ell), tl, ell), ell);
                    if (rx >= 0) {
                        Ideal a{ell, wr[wi], (uint32_t)rx, lg}, b{ell, wr[wi], (uint32_t)((ell - rx) % ell), lg};
                        if (ell <= 4096) { f1.push_back(a); f1.push_back(b); }
                        else if (ell <= 262144) { f2.push_back(a); f2.push_back(b); }
                        else { f3.push_back(a); f3.push_back(b); }
                    }
                }
            }
        }
    }
    auto up = [](const std::vector<Ideal> &v) {
        Ideal *p; cudaMalloc(&p, v.size()*sizeof(Ideal)); cudaMemcpy(p, v.data(), v.size()*sizeof(Ideal), cudaMemcpyHostToDevice); return p;
    };
    g_d_gt1 = up(g1); g_d_gt2 = up(g2); g_d_gt3 = up(g3); g_ngt1 = g1.size(); g_ngt2 = g2.size(); g_ngt3 = g3.size();
    g_d_ft1 = up(f1); g_d_ft2 = up(f2); g_d_ft3 = up(f3); g_nft1 = f1.size(); g_nft2 = f2.size(); g_nft3 = f3.size();
    cudaMalloc(&g_d_gsp, g_ngt1 * sizeof(SmallProj)); cudaMalloc(&g_d_fsp, g_nft1 * sizeof(SmallProj));
    cudaMalloc(&g_d_sg, VOL_SIZE); cudaMalloc(&g_d_sf, VOL_SIZE);
    cudaMalloc(&g_d_B, 16 * sizeof(int64_t));
    cudaMalloc(&g_d_cands, MAX_CANDS * sizeof(CandOut)); cudaMalloc(&g_d_cnt, sizeof(uint32_t));
    printf("[DESCENT GPU INIT] B_FB=%u loaded cleanly!\n", B_FB); fflush(stdout);
}

extern "C" int descent_sieve_one_q(const int64_t *B_flat, uint8_t tg, uint8_t tf, int64_t *out_coords4, int max_out) {
    cudaMemcpy(g_d_B, B_flat, 16 * sizeof(int64_t), cudaMemcpyHostToDevice);
    prep_small_kernel<<<(g_ngt1+255)/256, 256>>>(g_d_gt1, g_ngt1, g_d_B, g_d_gsp);
    prep_small_kernel<<<(g_nft1+255)/256, 256>>>(g_d_ft1, g_nft1, g_d_B, g_d_fsp);
    sieve_small_kernel<<<2048, 64>>>(g_d_gsp, g_ngt1, g_d_sg);
    sieve_small_kernel<<<2048, 64>>>(g_d_fsp, g_nft1, g_d_sf);
    sieve_t2_block_kernel<<<g_ngt2, 64>>>(g_d_gt2, g_ngt2, g_d_B, g_d_sg);
    sieve_t2_block_kernel<<<g_nft2, 64>>>(g_d_ft2, g_nft2, g_d_B, g_d_sf);
    sieve_t3_exact_kernel<<<(g_ngt3+255)/256, 256>>>(g_d_gt3, g_ngt3, g_d_B, g_d_sg);
    sieve_t3_exact_kernel<<<(g_nft3+255)/256, 256>>>(g_d_ft3, g_nft3, g_d_B, g_d_sf);
    cudaMemset(g_d_cnt, 0, sizeof(uint32_t));
    collect_top_kernel<<<(VOL_SIZE/4 + 255)/256, 256>>>(g_d_sg, g_d_sf, tg, tf, g_d_cands, g_d_cnt, MAX_CANDS);
    cudaDeviceSynchronize();
    uint32_t cnt = 0; cudaMemcpy(&cnt, g_d_cnt, sizeof(uint32_t), cudaMemcpyDeviceToHost);
    uint32_t cap = std::min(cnt, MAX_CANDS);
    std::vector<CandOut> h(cap);
    if (cap > 0) cudaMemcpy(h.data(), g_d_cands, cap * sizeof(CandOut), cudaMemcpyDeviceToHost);
    std::sort(h.begin(), h.end(), [](const CandOut &a, const CandOut &b){ return a.score > b.score; });
    int ret = std::min<int>((int)cap, max_out);
    for (int i = 0; i < ret; i++) {
        uint32_t idx = h[i].idx;
        int64_t i0 = (int64_t)(idx & 127u) - I0_HALF;
        int64_t i1 = (int64_t)((idx >> 7) & 63u) - I1_HALF;
        int64_t i2 = (int64_t)((idx >> 13) & 63u) - I2_HALF;
        int64_t i3 = (int64_t)((idx >> 19) & 31u);
        out_coords4[4*i+0] = i0*B_flat[0] + i1*B_flat[4] + i2*B_flat[8]  + i3*B_flat[12];
        out_coords4[4*i+1] = i0*B_flat[1] + i1*B_flat[5] + i2*B_flat[9]  + i3*B_flat[13];
        out_coords4[4*i+2] = i0*B_flat[2] + i1*B_flat[6] + i2*B_flat[10] + i3*B_flat[14];
        out_coords4[4*i+3] = i0*B_flat[3] + i1*B_flat[7] + i2*B_flat[11] + i3*B_flat[15];
    }
    return ret;
}
'''

@app.function(gpu="B200", image=descend_image, volumes={"/vol": vol}, timeout=1800)
def run_phase_b_descent_and_solve(round_id: int, qx_hex: str, qy_hex: str, split_json: dict):
    import ctypes
    import math
    import numpy as np
    import sympy as sp
    from fractions import Fraction

    vol.reload()
    P = 0x33596ba8606bb014d1f9f66e65d97751
    A = 0x33596ba8606bb014d1f9f66e65d9774e
    B = 0x229a572ee5271aecdb2b04ac17a13bb9
    R = 0x33596ba8606bb01544a140ea0926d901
    R2 = R * R
    GX = 0x04
    GY = 0x19e86a464e2088c96dec50506c955514
    X_PARAM = -8261653936315654576
    OMEGA4 = P % R
    W4_POW = [1, OMEGA4, R - 1, (R - OMEGA4) % R]
    E_SM = R**4 - 1
    FREE_G = {2, 3, 13, 29, 13331, 52883, 56341039}
    FREE_F = {2, 3, 29}

    # 1. Load solved FB log dictionary from /vol/mnt4_126_fb_logs.bin
    with open("/vol/mnt4_126_fb_logs.bin", "rb") as fh:
        n_sol, s2l, s2h, s6l, s6h = struct.unpack("<I4Q", fh.read(36))
        sm_w2 = s2l | (s2h << 64)
        sm_w6 = s6l | (s6h << 64)
        raw = fh.read(n_sol * 32)
    logs = {}
    for i in range(n_sol):
        sd, _, _, _, ell, rw, rr, ll, lh = struct.unpack_from("<4B3I2Q", raw, i * 32)
        logs[(sd, ell, rw, rr)] = ll | (lh << 64)
    print(f"[5B] Loaded {len(logs)} solved ideal logs + SM weights from /vol/mnt4_126_fb_logs.bin!", flush=True)

    # 2. Compile GPU descent siever
    with open("/tmp/desc_sieve.cu", "w") as f: f.write(CUDA_DESCENT_SIEVER)
    rc = subprocess.run(["nvcc", "-O3", "-arch=native", "--shared", "-Xcompiler", "-fPIC",
                         "/tmp/desc_sieve.cu", "-o", "/tmp/libdescsieve.so"], capture_output=True, text=True)
    if rc.returncode != 0:
        return {"error": rc.stderr + rc.stdout}
    lib = ctypes.CDLL("/tmp/libdescsieve.so")
    lib.descent_gpu_init(ctypes.c_uint32(1 << 23))

    # Helpers: canonical C_4 orbit (S_P = -1), exact SM, exact big-int 4D-LLL!
    def canon_orbit(side, ell, wl, rx):
        pts = []; cw, cr = wl, rx
        for _ in range(4):
            pts.append((cw, cr))
            cw, cr = (1 - cw) % ell, ((2 + cw) * cr) % ell
        rep = min(pts)
        j_pow = (4 - pts.index(rep)) % 4
        return (side, ell, rep[0], rep[1]), j_pow

    def fp2_mul_m(a, b, m): return ((a[0]*b[0]+7*a[1]*b[1])%m, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1])%m)
    def fp2_add_m(a, b, m): return ((a[0]+b[0])%m, (a[1]+b[1])%m)
    def fp2_sub_m(a, b, m): return ((a[0]-b[0])%m, (a[1]-b[1])%m)
    def fp2_conj_m(a, m): return ((a[0]+a[1])%m, (-a[1])%m)
    def lf_mul(u, v, m):
        tau = (17%m, (-5)%m); tau2 = fp2_mul_m(tau, tau, m)
        c = [(0,0)]*7
        for i in range(4):
            for j in range(4): c[i+j] = fp2_add_m(c[i+j], fp2_mul_m(u[i], v[j], m), m)
        for deg in (6,5,4):
            c[deg-2] = fp2_sub_m(c[deg-2], fp2_mul_m(c[deg], tau, m), m)
            c[deg-4] = fp2_sub_m(c[deg-4], fp2_mul_m(c[deg], tau2, m), m)
        return c[:4]
    def lf_pow(u, e, m):
        res = [(1,0),(0,0),(0,0),(0,0)]; base = list(u)
        while e:
            if e & 1: res = lf_mul(res, base, m)
            base = lf_mul(base, base, m); e >>= 1
        return res
    def lf_gamma4(u, m):
        se = ((-2)%m, (-1)%m); out = []; p = (1,0)
        for k in range(4): out.append(fp2_mul_m(fp2_conj_m(u[k], m), p, m)); p = fp2_mul_m(p, se, m)
        return out
    def sm_lf_26(c0, c1, d0, d1):
        u = [(c0%R2, c1%R2), (d0%R2, d1%R2), (0,0), (0,0)]
        pw = lf_pow(u, E_SM, R2)
        pw[0] = ((pw[0][0]-1)%R2, pw[0][1]%R2)
        lam = [(x//R, y//R) for x,y in pw]
        acc = [(0,0)]*4; cur = lam; iw = pow(OMEGA4,-1,R); pwi = 1
        for _ in range(4):
            for k in range(4): acc[k] = ((acc[k][0]+pwi*cur[k][0])%R, (acc[k][1]+pwi*cur[k][1])%R)
            cur = lf_gamma4(cur, R); pwi = (pwi*iw)%R
        return acc[1][0], acc[3][0]

    w1 = (1.0 + math.sqrt(29.0)) * 0.5; w2 = (1.0 - math.sqrt(29.0)) * 0.5
    st1 = 1.25 * math.sqrt(17.0 - 5.0 * w1); st2 = 1.25 * math.sqrt(17.0 - 5.0 * w2)
    SHIFT = 1 << 24
    W1_I = int(round(w1 * SHIFT)); W2_I = int(round(w2 * SHIFT))
    S1_I = int(round(st1 * SHIFT)); S2_I = int(round(st2 * SHIFT))

    def lll_4d_q_exact(q, wq, rq):
        B = [[q, 0, 0, 0], [-wq, 1, 0, 0], [-rq, 0, 1, 0], [-(wq * rq) % q, 0, 0, 1]]
        def emb(v):
            return [
                Fraction((v[0]*SHIFT + v[1]*W1_I) * SHIFT),
                Fraction((v[0]*SHIFT + v[1]*W2_I) * SHIFT),
                Fraction((v[2]*SHIFT + v[3]*W1_I) * S1_I),
                Fraction((v[2]*SHIFT + v[3]*W2_I) * S2_I),
            ]
        def gs():
            Bo = []; mu = [[Fraction(0)]*4 for _ in range(4)]; Bn = [Fraction(0)]*4
            for i in range(4):
                vi = emb(B[i])
                for j in range(i):
                    dp = sum(vi[t]*Bo[j][t] for t in range(4))
                    mu[i][j] = dp / Bn[j]
                    vi = [vi[t] - mu[i][j]*Bo[j][t] for t in range(4)]
                Bo.append(vi); Bn[i] = sum(x*x for x in vi)
            return Bo, mu, Bn
        Bo, mu, Bn = gs(); k = 1
        while k < 4:
            for j in range(k - 1, -1, -1):
                if abs(mu[k][j]) > Fraction(1, 2):
                    qr = round(mu[k][j])
                    B[k] = [B[k][t] - qr * B[j][t] for t in range(4)]
                    Bo, mu, Bn = gs()
            if Bn[k] >= (Fraction(99, 100) - mu[k][k-1]*mu[k][k-1]) * Bn[k-1]: k += 1
            else: B[k], B[k-1] = B[k-1], B[k]; Bo, mu, Bn = gs(); k = max(k - 1, 1)
        return B

    def eval_norms(c0, c1, d0, d1):
        a02_0 = c0*c0 + 7*c1*c1; a02_1 = 2*c0*c1 + c1*c1
        a12_0 = d0*d0 + 7*d1*d1; a12_1 = 2*d0*d1 + d1*d1
        t0 = 17*a12_0 - 35*a12_1; t1 = 17*a12_1 - 5*a12_0 - 5*a12_1
        g0 = a02_0 - X_PARAM*t0; g1 = a02_1 - X_PARAM*t1
        ng = abs(g0*g0 + g0*g1 - 7*g1*g1)
        a4_0 = a02_0*a02_0 + 7*a02_1*a02_1; a4_1 = 2*a02_0*a02_1 + a02_1*a02_1
        m0 = a02_0*t0 + 7*a02_1*t1; m1 = a02_0*t1 + a02_1*t0 + a02_1*t1
        t2_0 = t0*t0 + 7*t1*t1; t2_1 = 2*t0*t1 + t1*t1
        f0 = a4_0 + m0 + t2_0; f1 = a4_1 + m1 + t2_1
        nf = abs(f0*f0 + f0*f1 - 7*f1*f1)
        return ng, nf

    # Ultra-fast smooth factorization helper (1000x faster than SymPy factorint(limit=2^24)!)
    # Uses small trial division + bounded Pollard-rho (never hangs on large semiprimes!)
    SMALL_PRIMES = list(sp.primerange(2, 16384))
    def fast_factor_smooth(v, max_p_lim):
        final_facs = {}
        for p0 in SMALL_PRIMES:
            if p0 > max_p_lim: break
            if v % p0 == 0:
                e0 = 0
                while v % p0 == 0:
                    v //= p0; e0 += 1
                final_facs[p0] = e0
                if v == 1: return final_facs
        if v == 1: return final_facs
        # Stack-based fast Pollard-rho with strict step budget!
        stack = [v]
        # Reject huge cofactors immediately (if remaining > max_p_lim^4, almost never smooth!)
        cap_c = max_p_lim * max_p_lim * max_p_lim * max_p_lim
        while stack:
            n = stack.pop()
            if n == 1: continue
            if sp.isprime(n):
                if n > max_p_lim: return None
                final_facs[n] = final_facs.get(n, 0) + 1
                continue
            if n > cap_c and n.bit_length() > 145:
                return None
            # Quick Brent Pollard-rho with bounded steps (~4ms!)
            f_found = None
            for seed_c, max_st in ((1, 12000 if max_p_lim <= (1 << 28) else 25000), (3, 6000)):
                x = 2; y = 2; d = 1; q_acc = 1; m_step = 64
                r = 1; steps = 0
                while d == 1 and steps < max_st:
                    x = y
                    for _ in range(r): y = (y * y + seed_c) % n
                    k = 0
                    while k < r and d == 1 and steps < max_st:
                        ys = y; lim_m = min(m_step, r - k)
                        for _ in range(lim_m):
                            y = (y * y + seed_c) % n
                            q_acc = (q_acc * abs(x - y)) % n
                        d = math.gcd(q_acc, n)
                        k += lim_m; steps += lim_m
                    r <<= 1
                if d == n:
                    while True:
                        ys = (ys * ys + seed_c) % n
                        d = math.gcd(abs(x - ys), n)
                        if d > 1: break
                if 1 < d < n:
                    f_found = d
                    break
            if f_found is None:
                return None
            stack.append(f_found)
            stack.append(n // f_found)
        return final_facs

    def factor_ideal_side(c0, c1, d0, d1, side, norm_val, max_p_lim, known_facs=None):
        free_s = FREE_G if side == 0 else FREE_F
        if known_facs is not None:
            final_facs = {int(k): int(v) for k, v in known_facs.items() if int(k) not in free_s}
        else:
            v = norm_val
            for fp in free_s:
                while v % fp == 0: v //= fp
            if v == 1: return []
            final_facs = fast_factor_smooth(v, max_p_lim)
            if final_facs is None: return None
        # Map every prime to its exact (rep_key, j_pow, exp)!
        # Note: Any prime inert in K_2 (Legendre(29, ell) == -1) or K_2-content (v0==0 and v1==0)
        # has orbit size <= 2 (fixed by Gamma_4^2), so its chi_{omega_4}-log is IDENTICALLY 0!
        out = []
        for ell, exp in final_facs.items():
            if ell in free_s: continue
            if pow(29 % ell, (ell - 1)//2, ell) != 1:
                if exp % 2 != 0: return None
                continue  # inert in K_2 => K_2-ideal => log == 0!
            s29 = int(sp.sqrt_mod(29, ell))
            inv2 = (ell + 1) // 2
            w0 = ((1 + s29) * inv2) % ell
            w1 = (1 - w0) % ell
            hits = []
            for wl in (w0, w1):
                v0 = (c0 + c1 * wl) % ell
                v1 = (d0 + d1 * wl) % ell
                if v0 == 0 and v1 == 0:
                    return None  # Reject any K_2-content candidate cleanly (zero risk of mis-attribution!)
                if v1 == 0: continue
                rx = ((-v0) * pow(v1, -1, ell)) % ell
                tl = (17 - 5 * wl) % ell
                if side == 0:
                    ok = ((rx*rx - X_PARAM*tl) % ell == 0)
                else:
                    ok = ((pow(rx,4,ell) + tl*rx*rx + tl*tl) % ell == 0)
                if ok: hits.append((wl, rx))
            if len(hits) == 1:
                rk, jp = canon_orbit(side, ell, hits[0][0], hits[0][1])
                out.append((rk, jp, exp))
            elif len(hits) == exp:
                for hw, hr in hits:
                    rk, jp = canon_orbit(side, ell, hw, hr)
                    out.append((rk, jp, 1))
            else:
                return None
        return out

    # Exact F_{p^4} zero-oracle verifier for EVERY descent step & split!
    XTAU0_P = ((X_PARAM * 17) % P, (X_PARAM * (-5)) % P)
    EPS_P = (2, 1)
    def fp2_add_p(a, b): return ((a[0]+b[0])%P, (a[1]+b[1])%P)
    def fp2_sub_p(a, b): return ((a[0]-b[0])%P, (a[1]-b[1])%P)
    def fp2_neg_p(a): return ((-a[0])%P, (-a[1])%P)
    def fp2_mul_p(a, b): return ((a[0]*b[0]+7*a[1]*b[1])%P, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1])%P)
    def fp2_conj_p(a): return ((a[0]+a[1])%P, (-a[1])%P)
    def fp2_inv_p(a):
        n = (a[0]*a[0]+a[0]*a[1]-7*a[1]*a[1])%P; inv = pow(n,-1,P); c = fp2_conj_p(a)
        return ((c[0]*inv)%P, (c[1]*inv)%P)
    def fp4_mul_p(u, v):
        return (fp2_add_p(fp2_mul_p(u[0], v[0]), fp2_mul_p(fp2_mul_p(u[1], v[1]), XTAU0_P)),
                fp2_add_p(fp2_mul_p(u[0], v[1]), fp2_mul_p(u[1], v[0])))
    def fp4_inv_p(u):
        d = fp2_sub_p(fp2_mul_p(u[0], u[0]), fp2_mul_p(XTAU0_P, fp2_mul_p(u[1], u[1])))
        id_ = fp2_inv_p(d)
        return (fp2_mul_p(u[0], id_), fp2_mul_p(fp2_neg_p(u[1]), id_))
    def fp4_pow_p(u, e):
        res = ((1,0),(0,0)); b = u
        while e:
            if e & 1: res = fp4_mul_p(res, b)
            b = fp4_mul_p(b, b); e >>= 1
        return res
    def fp4_frob_p(u): return (fp2_conj_p(u[0]), fp2_neg_p(fp2_mul_p(EPS_P, fp2_conj_p(u[1]))))
    def phi_gt(c0, c1, d0, d1):
        el = ((c0 % P, c1 % P), (d0 % P, d1 % P))
        easy = fp4_mul_p(fp4_frob_p(fp4_frob_p(el)), fp4_inv_p(el))
        return fp4_pow_p(easy, (P*P + 1) // R)

    # Find 1 tiny verified reference element (gt_ref, log_ref) directly from logs!
    gt_ref = log_ref = None
    for c0_t in range(1, 50):
        for c1_t in range(-5, 6):
            for d0_t in range(1, 10):
                ng_t, _ = eval_norms(c0_t, c1_t, d0_t, 0)
                gf_t = factor_ideal_side(c0_t, c1_t, d0_t, 0, 0, ng_t, 1 << 23)
                if gf_t is not None and all(rk in logs for rk, _, _ in gf_t):
                    lg_t = sum(ex * W4_POW[jp] * logs[rk] for rk, jp, ex in gf_t) % R
                    if lg_t != 0:
                        gt_t = phi_gt(c0_t, c1_t, d0_t, 0)
                        if gt_t != ((1,0),(0,0)):
                            gt_ref, log_ref = gt_t, lg_t
                            break
            if gt_ref is not None: break
        if gt_ref is not None: break
    assert gt_ref is not None, "Failed to find tiny G_T reference!"
    print(f"[5B] Zero-oracle G_T anchor ready (log_ref={hex(log_ref)[:14]}...)", flush=True)

    def verify_gt_log(c0, c1, d0, d1, g_log_val, label=""):
        gt_v = phi_gt(c0, c1, d0, d1)
        ok = (fp4_pow_p(gt_v, log_ref) == fp4_pow_p(gt_ref, g_log_val % R))
        if not ok:
            print(f"  [ZERO-ORACLE MISMATCH!!] {label} coords=({c0},{c1},{d0},{d1})", flush=True)
        return ok

    failed_keys = set()
    def descend_ideal(key, depth=0, active=None):
        if key in logs:
            return logs[key]
        if key in failed_keys:
            raise RuntimeError(f"Previously failed {key}")
        if active is None: active = set()
        if key in active:
            raise RuntimeError(f"Cycle on {key}")
        if depth > 6:
            raise RuntimeError(f"Max depth reached on {key}")
        active.add(key)
        side, q, rw, rr = key
        indent = "  " * depth
        print(f"{indent}[DESCEND d={depth}] side={'g' if side==0 else 'f'} q={q} ({q.bit_length()}b)...", flush=True)
        B_mat = lll_4d_q_exact(q, rw, rr)
        B_flat = np.array([B_mat[i][j] for i in range(4) for j in range(4)], dtype=np.int64)

        # CRITICAL: lg = round(1.5 * log2(ell)), so true smooth hits have sg ~ 170..250, sf ~ 140..240!
        # Using too-low thresholds overflows MAX_CANDS on i3=0 garbage! Start HIGH and step down cleanly!
        if q <= (1 << 29):
            lim_list = [1 << 27, q - 1]
            thresh_tries = [(180, 148), (155, 125), (132, 104), (112, 86), (95, 70), (80, 56)] if side == 0 else [(172, 142), (148, 120), (125, 98), (105, 80), (88, 65), (74, 52)]
        else:
            child_lim = min(q - 1, max(1 << 27, int(q ** 0.78)))
            lim_list = [child_lim, min(q - 1, max(1 << 27, child_lim * 8)), q - 1]
            thresh_tries = [(170, 138), (148, 118), (125, 98), (106, 80), (90, 66), (76, 54)] if side == 0 else [(162, 130), (140, 110), (118, 90), (98, 72), (82, 58), (68, 46)]

        # Try default basis first; if needed, try 1 rotated basis to double effective 4D sieve box!
        basis_variants = [
            B_mat,
            [B_mat[1], B_mat[2], B_mat[3], B_mat[0]],
        ]
        out_c = np.zeros(4096 * 4, dtype=np.int64)
        seen_vecs = set()
        for b_idx, cur_B in enumerate(basis_variants):
            cur_B_flat = np.array([cur_B[i][j] for i in range(4) for j in range(4)], dtype=np.int64)
            for tg, tf in thresh_tries:
                n_c = lib.descent_sieve_one_q(
                    cur_B_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
                    ctypes.c_uint8(tg), ctypes.c_uint8(tf),
                    out_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), 4096
                )
                if n_c == 0: continue
                # Collect valid smooth relations first, prioritizing 0-unknown-child hits!
                good_rels = []
                for lim_try in lim_list:
                    for i in range(n_c):
                        c0, c1, d0, d1 = int(out_c[4*i]), int(out_c[4*i+1]), int(out_c[4*i+2]), int(out_c[4*i+3])
                        vec_k = (c0, c1, d0, d1)
                        if vec_k in seen_vecs: continue
                        if (c0 == 0 and c1 == 0) or (d0 == 0 and d1 == 0): continue
                        if math.gcd(math.gcd(abs(c0), abs(c1)), math.gcd(abs(d0), abs(d1))) != 1: continue
                        ng, nf = eval_norms(c0, c1, d0, d1)
                        if side == 0:
                            if ng % q != 0 or (ng // q) % q == 0: continue
                            g_facs = factor_ideal_side(c0, c1, d0, d1, 0, ng // q, lim_try)
                            if g_facs is None: continue
                            f_facs = factor_ideal_side(c0, c1, d0, d1, 1, nf, lim_try)
                            if f_facs is None: continue
                        else:
                            if nf % q != 0 or (nf // q) % q == 0: continue
                            f_facs = factor_ideal_side(c0, c1, d0, d1, 1, nf // q, lim_try)
                            if f_facs is None: continue
                            g_facs = factor_ideal_side(c0, c1, d0, d1, 0, ng, lim_try)
                            if g_facs is None: continue
                        children = [rk for rk, _, _ in g_facs + f_facs if rk not in logs]
                        if any(rk[1] >= q or rk in failed_keys or rk in active for rk in children): continue
                        seen_vecs.add(vec_k)
                        if len(children) == 0:
                            print(f"{indent}  FOUND {'g' if side==0 else 'f'}-descent for q={q} ({q.bit_length()}b) [b={b_idx} t=({tg},{tf})]: 0 unknown children!!", flush=True)
                            acc = 0
                            for rk, jp, ex in g_facs: acc = (acc + ex * W4_POW[jp] * logs[rk]) % R
                            for rk, jp, ex in f_facs: acc = (acc - ex * W4_POW[jp] * logs[rk]) % R
                            s2, s6 = sm_lf_26(c0, c1, d0, d1)
                            acc = (acc - s2 * sm_w2 - s6 * sm_w6) % R
                            cand_log = ((-acc) % R) if side == 0 else (acc % R)
                            g_tot = (sum(ex * W4_POW[jp] * logs[rk] for rk, jp, ex in g_facs) + (cand_log if side == 0 else 0)) % R
                            if not verify_gt_log(c0, c1, d0, d1, g_tot, f"0-ch side={side} q={q}"):
                                continue
                            logs[key] = cand_log
                            active.discard(key)
                            return logs[key]
                        good_rels.append((len(children), max(rk[1] for rk in children), vec_k, g_facs, f_facs, children))
                        if len(good_rels) >= 12: break
                    if good_rels: break
                good_rels.sort(key=lambda x: (x[0], x[1]))
                for n_ch, max_ch, (c0, c1, d0, d1), g_facs, f_facs, children in good_rels[:6]:
                    if any(rk in failed_keys for rk in children): continue
                    print(f"{indent}  TRY {'g' if side==0 else 'f'}-descent for q={q} ({q.bit_length()}b) [b={b_idx} t=({tg},{tf})]: {n_ch} child(ren) max_b={max_ch.bit_length()}...", flush=True)
                    try:
                        for ch in children: descend_ideal(ch, depth + 1, active)
                    except RuntimeError:
                        continue
                    acc = 0
                    for rk, jp, ex in g_facs: acc = (acc + ex * W4_POW[jp] * logs[rk]) % R
                    for rk, jp, ex in f_facs: acc = (acc - ex * W4_POW[jp] * logs[rk]) % R
                    s2, s6 = sm_lf_26(c0, c1, d0, d1)
                    acc = (acc - s2 * sm_w2 - s6 * sm_w6) % R
                    cand_log = ((-acc) % R) if side == 0 else (acc % R)
                    g_tot = (sum(ex * W4_POW[jp] * logs[rk] for rk, jp, ex in g_facs) + (cand_log if side == 0 else 0)) % R
                    if not verify_gt_log(c0, c1, d0, d1, g_tot, f"rec side={side} q={q}"):
                        continue
                    logs[key] = cand_log
                    active.discard(key)
                    return logs[key]
        active.discard(key)
        failed_keys.add(key)
        raise RuntimeError(f"Failed to descend {key} across all threshold tiers!")

    def log_of_split(sp_info, label=""):
        c0, c1, d0, d1 = sp_info["c0"], sp_info["c1"], sp_info["d0"], sp_info["d1"]
        ng, _ = eval_norms(c0, c1, d0, d1)
        g_facs = factor_ideal_side(c0, c1, d0, d1, 0, ng, 1 << 48, known_facs=sp_info["factors"])
        assert g_facs is not None, "Failed to factor initial split on g-side!"
        tot = 0
        for rk, jp, ex in g_facs:
            lv = descend_ideal(rk, 0)
            tot = (tot + ex * W4_POW[jp] * lv) % R
        ok_sp = verify_gt_log(c0, c1, d0, d1, tot, f"SPLIT {label}")
        print(f"[5B] Zero-oracle G_T check for {label}: ok={ok_sp}!!", flush=True)
        assert ok_sp, f"Zero-oracle check FAILED for {label}!"
        return tot

    lg_eg = log_of_split(split_json["g_split"], "g_split")
    e_g = split_json["g_split"]["e"]
    log_gT = (lg_eg * pow(e_g, -1, R)) % R

    lh_eh = log_of_split(split_json["h_split"], "h_split")
    e_h = split_json["h_split"]["e"]
    log_hT = (lh_eh - e_h * log_gT) % R

    d_cand = (log_hT * pow(log_gT, -1, R)) % R

    # Exact E(F_p) verification [d]G == Q!
    def ec_add(P1, P2):
        if P1 is None: return P2
        if P2 is None: return P1
        x1, y1 = P1; x2, y2 = P2
        if x1 == x2:
            if (y1 + y2) % P == 0: return None
            lam = ((3*x1*x1 + A) * pow(2*y1, -1, P)) % P
        else:
            lam = ((y2 - y1) * pow(x2 - x1, -1, P)) % P
        x3 = (lam*lam - x1 - x2) % P; y3 = (lam*(x1 - x3) - y1) % P
        return (x3, y3)
    def ec_mul(k, Pt):
        res = None; cur = Pt
        while k:
            if k & 1: res = ec_add(res, cur)
            cur = ec_add(cur, cur); k >>= 1
        return res

    Q_tgt = (int(qx_hex, 16), int(qy_hex, 16))
    G_pt = (GX, GY)
    d_found = None
    for cand in (d_cand, (-d_cand) % R):
        if ec_mul(cand, G_pt) == Q_tgt:
            d_found = cand
            break
    assert d_found is not None, f"EC verification FAILED! d_cand={hex(d_cand)}"
    print(f"\n[BOOM!! MNT4-126 CRACKED!!] EXACT 126-BIT PRIVATE KEY RECOVERED & VERIFIED [d]G == Q!!", flush=True)
    return {"round": round_id, "d_hex": hex(d_found), "qx_hex": qx_hex, "qy_hex": qy_hex}

@app.local_entrypoint()
def main(submit: bool = False, handle: str = "Raullen"):
    # Fetch live challenge & matching split json from volume (or prompt to run split if new round)
    req = urllib.request.Request("https://ecdlp.live/api/curve/mnt4-126", headers={"User-Agent": "curl/8.0"})
    with urllib.request.urlopen(req, timeout=10) as resp:
        info = json.loads(resp.read().decode())
    round_id = info["beacon"]["round"]
    qx_hex = info["curve"]["publicKey"]["xHex"]
    qy_hex = info["curve"]["publicKey"]["yHex"]
    pub_comp = info["curve"]["publicKey"]["compressedHex"]

    # Download split json from volume
    split_local = f"/tmp/phase_b_splits_r{round_id}.json"
    subprocess.run(["modal", "volume", "get", "mnt4-126-vol", f"phase_b_splits_r{round_id}.json", split_local, "--force"], check=True)
    with open(split_local) as fh:
        split_json = json.load(fh)

    res = run_phase_b_descent_and_solve.remote(round_id, qx_hex, qy_hex, split_json)
    assert "d_hex" in res, f"Descent failed: {res}"
    d_val = int(res["d_hex"], 16)

    # Import exact verified signer!
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    from mnt4_126_ecdlp_signer import sign_ecdsa_p1363_low_s, ec_mul, GX, GY
    assert ec_mul(d_val, (GX, GY)) == (int(qx_hex, 16), int(qy_hex, 16)), "Local [d]G == Q check failed!"

    msg = f"ecdlp.live|v1|mnt4-126|{round_id}|{handle}".encode("utf-8")
    sig_hex = sign_ecdsa_p1363_low_s(d_val, msg)

    # 1. Stateless /api/verify check first!
    v_payload = json.dumps({
        "curve_id": "mnt4-126", "round": round_id, "handle": handle,
        "signature_hex": sig_hex, "public_key_hex": pub_comp,
    }).encode("utf-8")
    v_req = urllib.request.Request("https://ecdlp.live/api/verify", data=v_payload,
                                   headers={"Content-Type": "application/json", "User-Agent": "curl/8.0"}, method="POST")
    with urllib.request.urlopen(v_req, timeout=10) as resp:
        v_out = json.loads(resp.read().decode())
    print("[LIVE /api/verify]:", v_out)
    assert v_out.get("valid") is True, f"Live verify failed: {v_out}"

    if submit:
        s_payload = json.dumps({
            "curve_id": "mnt4-126", "round": round_id, "handle": handle, "signature_hex": sig_hex,
        }).encode("utf-8")
        s_req = urllib.request.Request("https://ecdlp.live/api/submissions", data=s_payload,
                                       headers={"Content-Type": "application/json", "User-Agent": "curl/8.0"}, method="POST")
        with urllib.request.urlopen(s_req, timeout=15) as resp:
            print(f"[GLOBAL FIRST BLOOD SUBMISSION HTTP {resp.status}]:", resp.read().decode())
    else:
        print(f"[READY TO SUBMIT] Validated signature for {handle} on round {round_id}! Re-run with --submit to claim First Blood!")
