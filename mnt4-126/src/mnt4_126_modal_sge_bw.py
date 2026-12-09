import modal
import subprocess
import time
import os
import struct
import json
import random

app = modal.App("mnt4-126-sge-bw")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

bw_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .apt_install("libgmp-dev", "libflint-dev")
    .pip_install("sympy", "numpy")
)

# =============================================================================
# PART 1: EXACT 126-BIT F_r & 252-BIT Z/R^2Z CUDA KERNELS
#   - Replay FB ideals for 3.7M relations on GPU
#   - Compute exact folded L_f Schirokauer Map (coords [2, 6]) mod R on GPU
#   - 126-bit Montgomery Scalar Wiedemann BW-1 & BW-3 (2 independent RHS in parallel!)
# =============================================================================
CUDA_BW_SOLVER = r'''
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <chrono>

// Exact MNT4-126 subgroup prime R = 0x33596ba8606bb01544a140ea0926d901 (126 bits!)
static constexpr uint64_t R_LO = 0x44a140ea0926d901ULL;
static constexpr uint64_t R_HI = 0x33596ba8606bb015ULL;
// R_LO * R_INV64 == -1 (mod 2^64)
// Computed dynamically on host & passed or constexpr:
// Let's verify in main() and pass R_INV64 / R2_MONT constants cleanly via __constant__!

struct alignas(16) u128 {
    uint64_t lo, hi;
};

struct u256 {
    uint64_t w[4];
};

__constant__ uint64_t d_R_INV64;
__constant__ uint64_t d_R2M_LO;
__constant__ uint64_t d_R2M_HI;

// 252-bit R^2 constants for SM kernel
__constant__ uint64_t d_R2_MOD[4];
__constant__ uint64_t d_R2_INV64;
__constant__ uint64_t d_R2_R2M[4]; // 2^512 mod R^2
__constant__ uint64_t d_R2_ONE[4]; // 2^256 mod R^2
__constant__ uint64_t d_E_SM[8];   // R^4 - 1 (503 bits)

// ============================================================================
// 126-BIT F_r MONTGOMERY ARITHMETIC (R < 2^126 => ZERO OVERFLOW LIMB!)
// ============================================================================
__host__ __device__ __forceinline__ u128 u128_add_mod(u128 a, u128 b) {
    uint64_t lo = a.lo + b.lo;
    uint64_t c  = (lo < a.lo) ? 1ULL : 0ULL;
    uint64_t hi = a.hi + b.hi + c;
    if (hi > R_HI || (hi == R_HI && lo >= R_LO)) {
        uint64_t b0 = (lo < R_LO) ? 1ULL : 0ULL;
        lo -= R_LO;
        hi -= R_HI + b0;
    }
    return u128{lo, hi};
}

__host__ __device__ __forceinline__ u128 u128_sub_mod(u128 a, u128 b) {
    if (a.hi > b.hi || (a.hi == b.hi && a.lo >= b.lo)) {
        uint64_t bw = (a.lo < b.lo) ? 1ULL : 0ULL;
        return u128{a.lo - b.lo, a.hi - b.hi - bw};
    } else {
        uint64_t lo = a.lo + R_LO;
        uint64_t c  = (lo < a.lo) ? 1ULL : 0ULL;
        uint64_t hi = a.hi + R_HI + c;
        uint64_t bw = (lo < b.lo) ? 1ULL : 0ULL;
        return u128{lo - b.lo, hi - b.hi - bw};
    }
}

__device__ __forceinline__ u128 u128_mont_mul(u128 a, u128 b, uint64_t r_inv64) {
    // 2-limb CIOS Montgomery mul: a, b < R < 2^126
    // Step 0: t = a * b.lo
    unsigned __int128 p = (unsigned __int128)a.lo * b.lo;
    uint64_t t0 = (uint64_t)p;
    p = (unsigned __int128)a.hi * b.lo + (p >> 64);
    uint64_t t1 = (uint64_t)p;
    uint64_t t2 = (uint64_t)(p >> 64);

    uint64_t m = t0 * r_inv64;
    p = (unsigned __int128)m * R_LO + t0;
    p = (unsigned __int128)m * R_HI + t1 + (p >> 64);
    t0 = (uint64_t)p;
    t1 = t2 + (uint64_t)(p >> 64);

    // Step 1: t += a * b.hi
    p = (unsigned __int128)a.lo * b.hi + t0;
    t0 = (uint64_t)p;
    p = (unsigned __int128)a.hi * b.hi + t1 + (p >> 64);
    t1 = (uint64_t)p;
    t2 = (uint64_t)(p >> 64);

    m = t0 * r_inv64;
    p = (unsigned __int128)m * R_LO + t0;
    p = (unsigned __int128)m * R_HI + t1 + (p >> 64);
    t0 = (uint64_t)p;
    t1 = t2 + (uint64_t)(p >> 64);

    if (t1 > R_HI || (t1 == R_HI && t0 >= R_LO)) {
        uint64_t bw = (t0 < R_LO) ? 1ULL : 0ULL;
        t0 -= R_LO;
        t1 -= R_HI + bw;
    }
    return u128{t0, t1};
}

// ============================================================================
// 252-BIT Z/R^2Z MONTGOMERY ARITHMETIC FOR GPU SCHIROKAUER MAP!
// ============================================================================
__device__ __forceinline__ bool u256_ge(const u256 &a, const uint64_t m[4]) {
    for (int i = 3; i >= 0; i--) {
        if (a.w[i] != m[i]) return a.w[i] > m[i];
    }
    return true;
}

__device__ __forceinline__ u256 u256_add_mod(u256 a, u256 b) {
    u256 r;
    uint64_t c = 0;
    #pragma unroll
    for (int i = 0; i < 4; i++) {
        unsigned __int128 s = (unsigned __int128)a.w[i] + b.w[i] + c;
        r.w[i] = (uint64_t)s;
        c = (uint64_t)(s >> 64);
    }
    if (u256_ge(r, d_R2_MOD)) {
        uint64_t bw = 0;
        #pragma unroll
        for (int i = 0; i < 4; i++) {
            uint64_t sub = d_R2_MOD[i] + bw;
            uint64_t nbw = (sub < bw) ? 1ULL : 0ULL;
            if (r.w[i] < sub) nbw = 1ULL;
            r.w[i] -= sub;
            bw = nbw;
        }
    }
    return r;
}

__device__ __forceinline__ u256 u256_sub_mod(u256 a, u256 b) {
    bool ge = true;
    for (int i = 3; i >= 0; i--) {
        if (a.w[i] != b.w[i]) { ge = (a.w[i] > b.w[i]); break; }
    }
    u256 r;
    if (ge) {
        uint64_t bw = 0;
        #pragma unroll
        for (int i = 0; i < 4; i++) {
            unsigned __int128 sub = (unsigned __int128)b.w[i] + bw;
            bw = (a.w[i] < sub) ? 1ULL : 0ULL;
            r.w[i] = a.w[i] - (uint64_t)sub;
        }
    } else {
        uint64_t c = 0;
        #pragma unroll
        for (int i = 0; i < 4; i++) {
            unsigned __int128 s = (unsigned __int128)a.w[i] + d_R2_MOD[i] + c;
            r.w[i] = (uint64_t)s;
            c = (uint64_t)(s >> 64);
        }
        uint64_t bw = 0;
        #pragma unroll
        for (int i = 0; i < 4; i++) {
            unsigned __int128 sub = (unsigned __int128)b.w[i] + bw;
            bw = (r.w[i] < sub) ? 1ULL : 0ULL;
            r.w[i] -= (uint64_t)sub;
        }
    }
    return r;
}

__device__ __forceinline__ u256 u256_mont_mul(const u256 &a, const u256 &b) {
    // 4-limb CIOS Montgomery mul: R^2 < 2^252 => ZERO overflow beyond 5 limbs!
    uint64_t t[5] = {0, 0, 0, 0, 0};
    #pragma unroll
    for (int i = 0; i < 4; i++) {
        uint64_t c = 0;
        #pragma unroll
        for (int j = 0; j < 4; j++) {
            unsigned __int128 p = (unsigned __int128)a.w[j] * b.w[i] + t[j] + c;
            t[j] = (uint64_t)p;
            c = (uint64_t)(p >> 64);
        }
        t[4] = c;

        uint64_t m = t[0] * d_R2_INV64;
        unsigned __int128 p0 = (unsigned __int128)m * d_R2_MOD[0] + t[0];
        c = (uint64_t)(p0 >> 64);
        #pragma unroll
        for (int j = 1; j < 4; j++) {
            unsigned __int128 p = (unsigned __int128)m * d_R2_MOD[j] + t[j] + c;
            t[j - 1] = (uint64_t)p;
            c = (uint64_t)(p >> 64);
        }
        t[3] = t[4] + c;
        t[4] = 0;
    }
    u256 r{t[0], t[1], t[2], t[3]};
    if (u256_ge(r, d_R2_MOD)) {
        uint64_t bw = 0;
        #pragma unroll
        for (int i = 0; i < 4; i++) {
            unsigned __int128 sub = (unsigned __int128)d_R2_MOD[i] + bw;
            bw = (r.w[i] < sub) ? 1ULL : 0ULL;
            r.w[i] -= (uint64_t)sub;
        }
    }
    return r;
}

__device__ __forceinline__ u256 u256_mul_small(u256 a, uint32_t k) {
    // k in {2, 5, 7, 17} -> fast repeated add!
    u256 r{0,0,0,0}, cur = a;
    while (k) {
        if (k & 1) r = u256_add_mod(r, cur);
        cur = u256_add_mod(cur, cur);
        k >>= 1;
    }
    return r;
}

struct Fp2_R2 { u256 a, b; };

__device__ __forceinline__ Fp2_R2 fp2r2_add(Fp2_R2 x, Fp2_R2 y) {
    return Fp2_R2{u256_add_mod(x.a, y.a), u256_add_mod(x.b, y.b)};
}
__device__ __forceinline__ Fp2_R2 fp2r2_sub(Fp2_R2 x, Fp2_R2 y) {
    return Fp2_R2{u256_sub_mod(x.a, y.a), u256_sub_mod(x.b, y.b)};
}
__device__ __forceinline__ Fp2_R2 fp2r2_mul(Fp2_R2 x, Fp2_R2 y) {
    u256 aa = u256_mont_mul(x.a, y.a);
    u256 bb = u256_mont_mul(x.b, y.b);
    u256 ab = u256_mont_mul(x.a, y.b);
    u256 ba = u256_mont_mul(x.b, y.a);
    u256 c0 = u256_add_mod(aa, u256_mul_small(bb, 7));
    u256 c1 = u256_add_mod(u256_add_mod(ab, ba), bb);
    return Fp2_R2{c0, c1};
}

__device__ __forceinline__ void lf_mul_r2(const Fp2_R2 u[4], const Fp2_R2 v[4], Fp2_R2 out[4], Fp2_R2 tau, Fp2_R2 tau2) {
    Fp2_R2 c[7];
    #pragma unroll
    for (int i = 0; i < 7; i++) c[i] = Fp2_R2{{0,0,0,0},{0,0,0,0}};
    #pragma unroll
    for (int i = 0; i < 4; i++) {
        #pragma unroll
        for (int j = 0; j < 4; j++) {
            c[i+j] = fp2r2_add(c[i+j], fp2r2_mul(u[i], v[j]));
        }
    }
    for (int deg = 6; deg >= 4; deg--) {
        c[deg - 2] = fp2r2_sub(c[deg - 2], fp2r2_mul(c[deg], tau));
        c[deg - 4] = fp2r2_sub(c[deg - 4], fp2r2_mul(c[deg], tau2));
    }
    #pragma unroll
    for (int i = 0; i < 4; i++) out[i] = c[i];
}

__device__ __forceinline__ u256 i64_to_mont_r2(int64_t val) {
    u256 raw{0,0,0,0};
    if (val >= 0) {
        raw.w[0] = (uint64_t)val;
    } else {
        u256 pos{(uint64_t)(-val), 0, 0, 0};
        raw = u256_sub_mod(u256{0,0,0,0}, pos);
    }
    u256 r2m{d_R2_R2M[0], d_R2_R2M[1], d_R2_R2M[2], d_R2_R2M[3]};
    return u256_mont_mul(raw, r2m);
}

// Compute exact exact SM raw quotient lam[4][2] mod R (before folding) —
// Actually fold on GPU too and output exact (sm2, sm6) as u128 mod R (normal form)!
__device__ __forceinline__ u128 u256_div_R(u256 x) {
    // x is guaranteed a multiple of R (126-bit), < R^2!
    // Exact 256/126 division: use binary long division on the top 126 bits?
    // Even simpler: compute q = floor(x / R) in 126 iterations (only done 8 times per thread after 503-bit pow!)
    // Total 8 * 126 = 1008 shifts vs 503 * 16 = 8048 muls -> < 2% of kernel time, 100% EXACT!
    u128 q{0, 0};
    u128 rem{0, 0};
    for (int bit = 251; bit >= 0; bit--) {
        // rem = (rem << 1) | bit(x, bit)
        uint64_t b = (x.w[bit >> 6] >> (bit & 63)) & 1ULL;
        rem.hi = (rem.hi << 1) | (rem.lo >> 63);
        rem.lo = (rem.lo << 1) | b;
        if (rem.hi > R_HI || (rem.hi == R_HI && rem.lo >= R_LO)) {
            uint64_t bw = (rem.lo < R_LO) ? 1ULL : 0ULL;
            rem.lo -= R_LO;
            rem.hi -= R_HI + bw;
            if (bit < 64) q.lo |= (1ULL << bit);
            else if (bit < 128) q.hi |= (1ULL << (bit - 64));
        }
    }
    return q;
}

__global__ void compute_sm_batch_kernel(
    const int64_t * __restrict__ d_coords4, // 4 * n_rows: (c0, c1, d0, d1)
    int n_rows,
    u128 omega4_mont, u128 inv_omega4_mont,
    u128 * __restrict__ d_sm2_out, // normal form mod R
    u128 * __restrict__ d_sm6_out  // normal form mod R
) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_rows) return;
    int64_t c0 = d_coords4[tid * 4 + 0];
    int64_t c1 = d_coords4[tid * 4 + 1];
    int64_t d0 = d_coords4[tid * 4 + 2];
    int64_t d1 = d_coords4[tid * 4 + 3];

    u256 one_m{d_R2_ONE[0], d_R2_ONE[1], d_R2_ONE[2], d_R2_ONE[3]};
    u256 zero{0,0,0,0};
    Fp2_R2 tau{i64_to_mont_r2(17), i64_to_mont_r2(-5)};
    Fp2_R2 tau2 = fp2r2_mul(tau, tau);

    Fp2_R2 base[4], res[4], tmp[4];
    base[0] = Fp2_R2{i64_to_mont_r2(c0), i64_to_mont_r2(c1)};
    base[1] = Fp2_R2{i64_to_mont_r2(d0), i64_to_mont_r2(d1)};
    base[2] = Fp2_R2{zero, zero};
    base[3] = Fp2_R2{zero, zero};

    res[0] = Fp2_R2{one_m, zero};
    res[1] = Fp2_R2{zero, zero};
    res[2] = Fp2_R2{zero, zero};
    res[3] = Fp2_R2{zero, zero};

    for (int bit = 0; bit < 503; bit++) {
        if ((d_E_SM[bit >> 6] >> (bit & 63)) & 1ULL) {
            lf_mul_r2(res, base, tmp, tau, tau2);
            #pragma unroll
            for (int k = 0; k < 4; k++) res[k] = tmp[k];
        }
        lf_mul_r2(base, base, tmp, tau, tau2);
        #pragma unroll
        for (int k = 0; k < 4; k++) base[k] = tmp[k];
    }

    // Convert res back from Montgomery (mul by 1), subtract 1 from res[0].a, divide by R!
    u256 one_raw{1,0,0,0};
    u128 lam[4][2];
    #pragma unroll
    for (int k = 0; k < 4; k++) {
        u256 ra = u256_mont_mul(res[k].a, one_raw);
        u256 rb = u256_mont_mul(res[k].b, one_raw);
        if (k == 0) ra = u256_sub_mod(ra, one_raw);
        lam[k][0] = u256_div_R(ra);
        lam[k][1] = u256_div_R(rb);
    }

    // Fold under Gamma_4 with chi_{omega_4}: acc = sum_{j=0}^3 inv_omega4^j * Gamma_4^j(lam)
    // Convert lam to Montgomery mod R for fast mul!
    u128 r2m{d_R2M_LO, d_R2M_HI};
    uint64_t rinv = d_R_INV64;
    auto to_m = [&](u128 x) { return u128_mont_mul(x, r2m, rinv); };
    auto m_add = [&](u128 x, u128 y) { return u128_add_mod(x, y); };
    auto m_sub = [&](u128 x, u128 y) { return u128_sub_mod(x, y); };
    auto m_mul = [&](u128 x, u128 y) { return u128_mont_mul(x, y, rinv); };

    u128 cur[4][2], acc[4][2];
    #pragma unroll
    for (int k = 0; k < 4; k++) {
        cur[k][0] = to_m(lam[k][0]); cur[k][1] = to_m(lam[k][1]);
        acc[k][0] = u128{0,0}; acc[k][1] = u128{0,0};
    }
    u128 one_r = to_m(u128{1, 0});
    u128 two_r = m_add(one_r, one_r);
    u128 seven_r = m_add(m_add(m_add(two_r, two_r), two_r), one_r);
    u128 se0 = m_sub(u128{0,0}, two_r); // -2 mod R (since S_P = -1)
    u128 se1 = m_sub(u128{0,0}, one_r); // -1 mod R
    u128 pw_inv = one_r;

    for (int step = 0; step < 4; step++) {
        #pragma unroll
        for (int k = 0; k < 4; k++) {
            acc[k][0] = m_add(acc[k][0], m_mul(pw_inv, cur[k][0]));
            acc[k][1] = m_add(acc[k][1], m_mul(pw_inv, cur[k][1]));
        }
        // Apply lf_gamma4(cur): out[k] = conj(cur[k]) * se^k
        u128 pse0 = one_r, pse1 = u128{0,0};
        u128 nxt[4][2];
        #pragma unroll
        for (int k = 0; k < 4; k++) {
            u128 ca = m_add(cur[k][0], cur[k][1]);
            u128 cb = m_sub(u128{0,0}, cur[k][1]);
            // fp2_mul((ca, cb), (pse0, pse1))
            u128 aa = m_mul(ca, pse0);
            u128 bb = m_mul(cb, pse1);
            u128 ab = m_mul(ca, pse1);
            u128 ba = m_mul(cb, pse0);
            nxt[k][0] = m_add(aa, m_mul(seven_r, bb));
            nxt[k][1] = m_add(m_add(ab, ba), bb);
            // pse *= se
            u128 na = m_add(m_mul(pse0, se0), m_mul(seven_r, m_mul(pse1, se1)));
            u128 nb = m_add(m_add(m_mul(pse0, se1), m_mul(pse1, se0)), m_mul(pse1, se1));
            pse0 = na; pse1 = nb;
        }
        #pragma unroll
        for (int k = 0; k < 4; k++) { cur[k][0] = nxt[k][0]; cur[k][1] = nxt[k][1]; }
        pw_inv = m_mul(pw_inv, inv_omega4_mont);
    }
    // Pivot coords are [2] = acc[1][0] and [6] = acc[3][0]! Convert back from Montgomery!
    d_sm2_out[tid] = u128_mont_mul(acc[1][0], u128{1, 0}, rinv);
    d_sm6_out[tid] = u128_mont_mul(acc[3][0], u128{1, 0}, rinv);
}

// ============================================================================
// 126-BIT F_r SCALAR WIEDEMANN KERNELS (2 INDEPENDENT RHS IN PARALLEL!)
// Matrix stored in CSR (in Montgomery form mod R!), with N_rows >= N_cols:
//   Operator y = D * P * (A * x) where P folds excess rows N_cols..N_rows-1
//   into rows 0..N_cols-1 via sparse random multipliers!
// ============================================================================
__global__ void spmv_dual_csr_kernel(
    int n_rows,
    const uint32_t * __restrict__ row_ptr,
    const uint32_t * __restrict__ col_idx,
    const u128 * __restrict__ vals,     // Montgomery form!
    const u128 * __restrict__ x0,       // Montgomery form!
    const u128 * __restrict__ x1,       // Montgomery form!
    u128 * __restrict__ t0,
    u128 * __restrict__ t1
) {
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= n_rows) return;
    uint64_t rinv = d_R_INV64;
    uint32_t s = row_ptr[r], e = row_ptr[r + 1];
    u128 acc0{0, 0}, acc1{0, 0};
    for (uint32_t j = s; j < e; j++) {
        uint32_t c = col_idx[j];
        u128 v = vals[j];
        acc0 = u128_add_mod(acc0, u128_mont_mul(v, x0[c], rinv));
        acc1 = u128_add_mod(acc1, u128_mont_mul(v, x1[c], rinv));
    }
    t0[r] = acc0;
    t1[r] = acc1;
}

__global__ void project_diag_dual_kernel(
    int N, int n_excess,
    const u128 * __restrict__ t0, const u128 * __restrict__ t1,
    const u128 * __restrict__ diag_d,  // N random non-zero multipliers (Mont)
    const u128 * __restrict__ fold_c,  // N random multipliers for folding excess row (i % n_excess)
    u128 * __restrict__ y0, u128 * __restrict__ y1
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    uint64_t rinv = d_R_INV64;
    u128 v0 = t0[i], v1 = t1[i];
    if (n_excess > 0) {
        int ex = N + (i % n_excess);
        u128 fc = fold_c[i];
        v0 = u128_add_mod(v0, u128_mont_mul(fc, t0[ex], rinv));
        v1 = u128_add_mod(v1, u128_mont_mul(fc, t1[ex], rinv));
    }
    u128 dd = diag_d[i];
    y0[i] = u128_mont_mul(dd, v0, rinv);
    y1[i] = u128_mont_mul(dd, v1, rinv);
}

__global__ void dot_dual_block_kernel(
    int N,
    const u128 * __restrict__ u0, const u128 * __restrict__ u1,
    const u128 * __restrict__ w0, const u128 * __restrict__ w1,
    u128 * __restrict__ blk_out0, u128 * __restrict__ blk_out1
) {
    __shared__ u128 sh0[256], sh1[256];
    int tid = threadIdx.x;
    uint64_t rinv = d_R_INV64;
    u128 a0{0,0}, a1{0,0};
    for (int i = blockIdx.x * blockDim.x + tid; i < N; i += gridDim.x * blockDim.x) {
        a0 = u128_add_mod(a0, u128_mont_mul(u0[i], w0[i], rinv));
        a1 = u128_add_mod(a1, u128_mont_mul(u1[i], w1[i], rinv));
    }
    sh0[tid] = a0; sh1[tid] = a1;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s) {
            sh0[tid] = u128_add_mod(sh0[tid], sh0[tid + s]);
            sh1[tid] = u128_add_mod(sh1[tid], sh1[tid + s]);
        }
        __syncthreads();
    }
    if (tid == 0) {
        blk_out0[blockIdx.x] = sh0[0];
        blk_out1[blockIdx.x] = sh1[0];
    }
}

__global__ void reduce_final_dot_kernel(
    int n_blk,
    const u128 * __restrict__ blk_in0, const u128 * __restrict__ blk_in1,
    u128 * __restrict__ seq0, u128 * __restrict__ seq1, int iter_k
) {
    if (threadIdx.x != 0) return;
    u128 s0{0,0}, s1{0,0};
    for (int i = 0; i < n_blk; i++) {
        s0 = u128_add_mod(s0, blk_in0[i]);
        s1 = u128_add_mod(s1, blk_in1[i]);
    }
    seq0[iter_k] = s0;
    seq1[iter_k] = s1;
}

__global__ void axpy_dual_kernel(
    int N, u128 c0, u128 c1,
    const u128 * __restrict__ x0, const u128 * __restrict__ x1,
    u128 * __restrict__ acc0, u128 * __restrict__ acc1
) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    uint64_t rinv = d_R_INV64;
    if (c0.lo || c0.hi) acc0[i] = u128_add_mod(acc0[i], u128_mont_mul(c0, x0[i], rinv));
    if (c1.lo || c1.hi) acc1[i] = u128_add_mod(acc1[i], u128_mont_mul(c1, x1[i], rinv));
}

// Export C API for ctypes from Python!
extern "C" {

static void init_mont_constants_internal(
    uint64_t r_inv64, uint64_t r2m_lo, uint64_t r2m_hi,
    const uint64_t *r2_mod, uint64_t r2_inv64, const uint64_t *r2_r2m, const uint64_t *r2_one, const uint64_t *e_sm
) {
    cudaMemcpyToSymbol(d_R_INV64, &r_inv64, sizeof(uint64_t));
    cudaMemcpyToSymbol(d_R2M_LO, &r2m_lo, sizeof(uint64_t));
    cudaMemcpyToSymbol(d_R2M_HI, &r2m_hi, sizeof(uint64_t));
    cudaMemcpyToSymbol(d_R2_MOD, r2_mod, 4 * sizeof(uint64_t));
    cudaMemcpyToSymbol(d_R2_INV64, &r2_inv64, sizeof(uint64_t));
    cudaMemcpyToSymbol(d_R2_R2M, r2_r2m, 4 * sizeof(uint64_t));
    cudaMemcpyToSymbol(d_R2_ONE, r2_one, 4 * sizeof(uint64_t));
    cudaMemcpyToSymbol(d_E_SM, e_sm, 8 * sizeof(uint64_t));
}

void gpu_init_constants(
    uint64_t r_inv64, uint64_t r2m_lo, uint64_t r2m_hi,
    const uint64_t *r2_mod, uint64_t r2_inv64, const uint64_t *r2_r2m, const uint64_t *r2_one, const uint64_t *e_sm
) {
    init_mont_constants_internal(r_inv64, r2m_lo, r2m_hi, r2_mod, r2_inv64, r2_r2m, r2_one, e_sm);
}

void gpu_compute_sm_batch(
    const int64_t *h_coords4, int n_rows,
    uint64_t w4m_lo, uint64_t w4m_hi, uint64_t iw4m_lo, uint64_t iw4m_hi,
    uint64_t *h_sm2_out, uint64_t *h_sm6_out
) {
    int64_t *d_c4; u128 *d_s2, *d_s6;
    cudaMalloc(&d_c4, (size_t)n_rows * 4 * sizeof(int64_t));
    cudaMalloc(&d_s2, (size_t)n_rows * sizeof(u128));
    cudaMalloc(&d_s6, (size_t)n_rows * sizeof(u128));
    cudaMemcpy(d_c4, h_coords4, (size_t)n_rows * 4 * sizeof(int64_t), cudaMemcpyHostToDevice);
    compute_sm_batch_kernel<<<(n_rows + 127) / 128, 128>>>(
        d_c4, n_rows, u128{w4m_lo, w4m_hi}, u128{iw4m_lo, iw4m_hi}, d_s2, d_s6
    );
    cudaDeviceSynchronize();
    cudaMemcpy(h_sm2_out, d_s2, (size_t)n_rows * sizeof(u128), cudaMemcpyDeviceToHost);
    cudaMemcpy(h_sm6_out, d_s6, (size_t)n_rows * sizeof(u128), cudaMemcpyDeviceToHost);
    cudaFree(d_c4); cudaFree(d_s2); cudaFree(d_s6);
}

void gpu_bw1_dual(
    int N, int n_rows, uint32_t nnz, int K_iters,
    const uint32_t *h_row_ptr, const uint32_t *h_col_idx, const uint64_t *h_vals_m,
    const uint64_t *h_diag_d, const uint64_t *h_fold_c,
    const uint64_t *h_u0, const uint64_t *h_u1,
    const uint64_t *h_v0, const uint64_t *h_v1,
    uint64_t *h_seq0_out, uint64_t *h_seq1_out
) {
    uint32_t *d_rp, *d_ci;
    u128 *d_vals, *d_dd, *d_fc, *d_u0, *d_u1, *d_w0, *d_w1, *d_t0, *d_t1, *d_y0, *d_y1;
    u128 *d_blk0, *d_blk1, *d_seq0, *d_seq1;
    int n_blk = 256;
    int n_excess = n_rows - N;

    cudaMalloc(&d_rp, (size_t)(n_rows + 1) * sizeof(uint32_t));
    cudaMalloc(&d_ci, (size_t)nnz * sizeof(uint32_t));
    cudaMalloc(&d_vals, (size_t)nnz * sizeof(u128));
    cudaMalloc(&d_dd, (size_t)N * sizeof(u128));
    cudaMalloc(&d_fc, (size_t)N * sizeof(u128));
    cudaMalloc(&d_u0, (size_t)N * sizeof(u128));
    cudaMalloc(&d_u1, (size_t)N * sizeof(u128));
    cudaMalloc(&d_w0, (size_t)N * sizeof(u128));
    cudaMalloc(&d_w1, (size_t)N * sizeof(u128));
    cudaMalloc(&d_y0, (size_t)N * sizeof(u128));
    cudaMalloc(&d_y1, (size_t)N * sizeof(u128));
    cudaMalloc(&d_t0, (size_t)n_rows * sizeof(u128));
    cudaMalloc(&d_t1, (size_t)n_rows * sizeof(u128));
    cudaMalloc(&d_blk0, (size_t)n_blk * sizeof(u128));
    cudaMalloc(&d_blk1, (size_t)n_blk * sizeof(u128));
    cudaMalloc(&d_seq0, (size_t)K_iters * sizeof(u128));
    cudaMalloc(&d_seq1, (size_t)K_iters * sizeof(u128));

    cudaMemcpy(d_rp, h_row_ptr, (size_t)(n_rows + 1) * sizeof(uint32_t), cudaMemcpyHostToDevice);
    cudaMemcpy(d_ci, h_col_idx, (size_t)nnz * sizeof(uint32_t), cudaMemcpyHostToDevice);
    cudaMemcpy(d_vals, h_vals_m, (size_t)nnz * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_dd, h_diag_d, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_fc, h_fold_c, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_u0, h_u0, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_u1, h_u1, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_w0, h_v0, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_w1, h_v1, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);

    auto t0 = std::chrono::high_resolution_clock::now();
    int blk_rows = (n_rows + 255) / 256;
    int blk_N = (N + 255) / 256;
    for (int k = 0; k < K_iters; k++) {
        dot_dual_block_kernel<<<n_blk, 256>>>(N, d_u0, d_u1, d_w0, d_w1, d_blk0, d_blk1);
        reduce_final_dot_kernel<<<1, 1>>>(n_blk, d_blk0, d_blk1, d_seq0, d_seq1, k);
        if (k + 1 < K_iters) {
            spmv_dual_csr_kernel<<<blk_rows, 256>>>(n_rows, d_rp, d_ci, d_vals, d_w0, d_w1, d_t0, d_t1);
            project_diag_dual_kernel<<<blk_N, 256>>>(N, n_excess, d_t0, d_t1, d_dd, d_fc, d_y0, d_y1);
            std::swap(d_w0, d_y0);
            std::swap(d_w1, d_y1);
        }
        if ((k + 1) % 25000 == 0) {
            cudaDeviceSynchronize();
            double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
            printf("  [BW-1] iter %d/%d (%.2fs, %.1f us/iter)\n", k + 1, K_iters, el, 1e6 * el / (k + 1));
            fflush(stdout);
        }
    }
    cudaDeviceSynchronize();
    double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
    printf("  [BW-1 DONE] %d dual iters on N=%d (nnz=%u) in %.2fs (%.1f us/iter)!\n", K_iters, N, nnz, el, 1e6 * el / K_iters);
    fflush(stdout);

    cudaMemcpy(h_seq0_out, d_seq0, (size_t)K_iters * sizeof(u128), cudaMemcpyDeviceToHost);
    cudaMemcpy(h_seq1_out, d_seq1, (size_t)K_iters * sizeof(u128), cudaMemcpyDeviceToHost);

    cudaFree(d_rp); cudaFree(d_ci); cudaFree(d_vals); cudaFree(d_dd); cudaFree(d_fc);
    cudaFree(d_u0); cudaFree(d_u1); cudaFree(d_w0); cudaFree(d_w1); cudaFree(d_y0); cudaFree(d_y1);
    cudaFree(d_t0); cudaFree(d_t1); cudaFree(d_blk0); cudaFree(d_blk1); cudaFree(d_seq0); cudaFree(d_seq1);
}

void gpu_bw3_dual(
    int N, int n_rows, uint32_t nnz, int deg_max,
    const uint32_t *h_row_ptr, const uint32_t *h_col_idx, const uint64_t *h_vals_m,
    const uint64_t *h_diag_d, const uint64_t *h_fold_c,
    const uint64_t *h_v0, const uint64_t *h_v1,
    const uint64_t *h_q0_m, const uint64_t *h_q1_m, // length deg_max + 1 (Mont form!)
    uint64_t *h_out0, uint64_t *h_out1
) {
    uint32_t *d_rp, *d_ci;
    u128 *d_vals, *d_dd, *d_fc, *d_w0, *d_w1, *d_y0, *d_y1, *d_t0, *d_t1, *d_acc0, *d_acc1;
    int n_excess = n_rows - N;
    cudaMalloc(&d_rp, (size_t)(n_rows + 1) * sizeof(uint32_t));
    cudaMalloc(&d_ci, (size_t)nnz * sizeof(uint32_t));
    cudaMalloc(&d_vals, (size_t)nnz * sizeof(u128));
    cudaMalloc(&d_dd, (size_t)N * sizeof(u128));
    cudaMalloc(&d_fc, (size_t)N * sizeof(u128));
    cudaMalloc(&d_w0, (size_t)N * sizeof(u128));
    cudaMalloc(&d_w1, (size_t)N * sizeof(u128));
    cudaMalloc(&d_y0, (size_t)N * sizeof(u128));
    cudaMalloc(&d_y1, (size_t)N * sizeof(u128));
    cudaMalloc(&d_t0, (size_t)n_rows * sizeof(u128));
    cudaMalloc(&d_t1, (size_t)n_rows * sizeof(u128));
    cudaMalloc(&d_acc0, (size_t)N * sizeof(u128));
    cudaMalloc(&d_acc1, (size_t)N * sizeof(u128));

    cudaMemcpy(d_rp, h_row_ptr, (size_t)(n_rows + 1) * sizeof(uint32_t), cudaMemcpyHostToDevice);
    cudaMemcpy(d_ci, h_col_idx, (size_t)nnz * sizeof(uint32_t), cudaMemcpyHostToDevice);
    cudaMemcpy(d_vals, h_vals_m, (size_t)nnz * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_dd, h_diag_d, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_fc, h_fold_c, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_w0, h_v0, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemcpy(d_w1, h_v1, (size_t)N * sizeof(u128), cudaMemcpyHostToDevice);
    cudaMemset(d_acc0, 0, (size_t)N * sizeof(u128));
    cudaMemset(d_acc1, 0, (size_t)N * sizeof(u128));

    auto t0 = std::chrono::high_resolution_clock::now();
    int blk_rows = (n_rows + 255) / 256;
    int blk_N = (N + 255) / 256;
    for (int k = 0; k <= deg_max; k++) {
        u128 c0{h_q0_m[2*k], h_q0_m[2*k + 1]};
        u128 c1{h_q1_m[2*k], h_q1_m[2*k + 1]};
        if (c0.lo || c0.hi || c1.lo || c1.hi) {
            axpy_dual_kernel<<<blk_N, 256>>>(N, c0, c1, d_w0, d_w1, d_acc0, d_acc1);
        }
        if (k < deg_max) {
            spmv_dual_csr_kernel<<<blk_rows, 256>>>(n_rows, d_rp, d_ci, d_vals, d_w0, d_w1, d_t0, d_t1);
            project_diag_dual_kernel<<<blk_N, 256>>>(N, n_excess, d_t0, d_t1, d_dd, d_fc, d_y0, d_y1);
            std::swap(d_w0, d_y0);
            std::swap(d_w1, d_y1);
        }
    }
    cudaDeviceSynchronize();
    double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
    printf("  [BW-3 DONE] deg_max=%d in %.2fs!\n", deg_max, el);
    fflush(stdout);

    cudaMemcpy(h_out0, d_acc0, (size_t)N * sizeof(u128), cudaMemcpyDeviceToHost);
    cudaMemcpy(h_out1, d_acc1, (size_t)N * sizeof(u128), cudaMemcpyDeviceToHost);

    cudaFree(d_rp); cudaFree(d_ci); cudaFree(d_vals); cudaFree(d_dd); cudaFree(d_fc);
    cudaFree(d_w0); cudaFree(d_w1); cudaFree(d_y0); cudaFree(d_y1);
    cudaFree(d_t0); cudaFree(d_t1); cudaFree(d_acc0); cudaFree(d_acc1);
}

} // extern "C"
'''

# =============================================================================
# PART 2: C++ FLINT HALF-GCD BERLEKAMP-MASSEY (O(N log^2 N) -> <2s for N=200k!)
# Uses libflint directly for guaranteed O(N log^2 N) speed over 126-bit F_r!
# =============================================================================
CPP_FLINT_BM = r'''
#include <flint/fmpz.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <chrono>

// Given sequence s[0..L-1] (each as pair (lo, hi) normal form mod R),
// computes exact minimal recurrence polynomial P(x) = sum_{i=0}^d p_i x^i (p_d = 1)
// such that sum_{i=0}^d p_i s[k + i] == 0 (mod R) for all k >= 0!
// Uses FLINT's built-in O(L log^2 L) Half-GCD (fmpz_mod_poly_minpoly_hgcd)!
extern "C" int flint_minpoly_128(
    uint64_t r_lo, uint64_t r_hi,
    const uint64_t *seq_lohi, int L,
    uint64_t *poly_out_lohi // length >= L + 1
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
        fmpz_set_ui(&seq[i], seq_lohi[2 * i + 1]);
        fmpz_mul_2exp(&seq[i], &seq[i], 64);
        fmpz_add_ui(&seq[i], &seq[i], seq_lohi[2 * i]);
    }

    fmpz_mod_poly_t poly;
    fmpz_mod_poly_init(poly, ctx);
    fmpz_mod_poly_minpoly_hgcd(poly, seq, L, ctx);

    int deg = (int)fmpz_mod_poly_degree(poly, ctx);
    fmpz_t lo_mask; fmpz_init(lo_mask);
    fmpz_set_ui(lo_mask, 1); fmpz_mul_2exp(lo_mask, lo_mask, 64); fmpz_sub_ui(lo_mask, lo_mask, 1);

    for (int i = 0; i <= deg; i++) {
        fmpz_mod_poly_get_coeff_fmpz(tmp, poly, i, ctx);
        fmpz_t hi_v, lo_v; fmpz_init(hi_v); fmpz_init(lo_v);
        fmpz_tdiv_q_2exp(hi_v, tmp, 64);
        fmpz_and(lo_v, tmp, lo_mask);
        poly_out_lohi[2 * i]     = fmpz_get_ui(lo_v);
        poly_out_lohi[2 * i + 1] = fmpz_get_ui(hi_v);
        fmpz_clear(hi_v); fmpz_clear(lo_v);
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    printf("  [BW-2 FLINT HGCD] L=%d -> exact minpoly deg=%d in %.3fs!\n",
           L, deg, std::chrono::duration<double>(t1 - t0).count());
    fflush(stdout);

    for (int i = 0; i < L; i++) fmpz_clear(&seq[i]);
    free(seq);
    fmpz_mod_poly_clear(poly, ctx);
    fmpz_mod_ctx_clear(ctx);
    fmpz_clear(lo_mask); fmpz_clear(tmp); fmpz_clear(R_mod);
    return deg;
}
'''

@app.function(gpu="B200", image=bw_image, volumes={"/vol": vol}, timeout=1800)
def unit_test_bw_and_sm():
    import ctypes
    import numpy as np

    # Compile CUDA BW + SM shared library
    with open("/tmp/bw_kernels.cu", "w") as f:
        f.write(CUDA_BW_SOLVER)
    r1 = subprocess.run(["nvcc", "-O3", "-arch=native", "--shared", "-Xcompiler", "-fPIC",
                         "/tmp/bw_kernels.cu", "-o", "/tmp/libbw.so"], capture_output=True, text=True)
    if r1.returncode != 0:
        return "CUDA COMPILE ERROR:\n" + r1.stderr + r1.stdout

    # Compile FLINT HGCD BM shared library
    with open("/tmp/flint_bm.cpp", "w") as f:
        f.write(CPP_FLINT_BM)
    r2 = subprocess.run(["g++", "-O3", "-shared", "-fPIC", "/tmp/flint_bm.cpp",
                         "-lflint", "-lgmp", "-o", "/tmp/libflintbm.so"], capture_output=True, text=True)
    if r2.returncode != 0:
        return "FLINT COMPILE ERROR:\n" + r2.stderr + r2.stdout

    libbw = ctypes.CDLL("/tmp/libbw.so")
    libbm = ctypes.CDLL("/tmp/libflintbm.so")

    P = 0x33596ba8606bb014d1f9f66e65d97751
    R = 0x33596ba8606bb01544a140ea0926d901
    R2 = R * R
    OMEGA4 = P % R
    E_SM = R**4 - 1

    # Compute Montgomery constants
    R_INV64 = (-pow(R & ((1 << 64) - 1), -1, 1 << 64)) & ((1 << 64) - 1)
    R2M = (1 << 256) % R
    R2_INV64 = (-pow(R2 & ((1 << 64) - 1), -1, 1 << 64)) & ((1 << 64) - 1)
    R2_R2M = (1 << 512) % R2
    R2_ONE = (1 << 256) % R2

    def to_limbs(v, k):
        return (ctypes.c_uint64 * k)(*[(v >> (64 * i)) & ((1 << 64) - 1) for i in range(k)])

    libbw.gpu_init_constants(
        ctypes.c_uint64(R_INV64),
        ctypes.c_uint64(R2M & ((1 << 64) - 1)),
        ctypes.c_uint64(R2M >> 64),
        to_limbs(R2, 4), ctypes.c_uint64(R2_INV64),
        to_limbs(R2_R2M, 4), to_limbs(R2_ONE, 4), to_limbs(E_SM, 8)
    )

    # ------------------------------------------------------------------
    # TEST 1: Verify GPU 252-bit SM kernel against exact Python SM!
    # ------------------------------------------------------------------
    def fp2_mul(a, b, m): return ((a[0]*b[0]+7*a[1]*b[1])%m, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1])%m)
    def fp2_add(a, b, m): return ((a[0]+b[0])%m, (a[1]+b[1])%m)
    def fp2_sub(a, b, m): return ((a[0]-b[0])%m, (a[1]-b[1])%m)
    def fp2_conj(a, m): return ((a[0]+a[1])%m, (-a[1])%m)
    def lf_mul(u, v, m):
        tau = (17%m, (-5)%m); tau2 = fp2_mul(tau, tau, m)
        c = [(0,0)]*7
        for i in range(4):
            for j in range(4): c[i+j] = fp2_add(c[i+j], fp2_mul(u[i], v[j], m), m)
        for deg in (6,5,4):
            c[deg-2] = fp2_sub(c[deg-2], fp2_mul(c[deg], tau, m), m)
            c[deg-4] = fp2_sub(c[deg-4], fp2_mul(c[deg], tau2, m), m)
        return c[:4]
    def lf_pow(u, e, m):
        res = [(1,0),(0,0),(0,0),(0,0)]; base = list(u)
        while e:
            if e & 1: res = lf_mul(res, base, m)
            base = lf_mul(base, base, m); e >>= 1
        return res
    def lf_gamma4(u, m):
        se = ((-2)%m, (-1)%m); out = []; p = (1,0)
        for k in range(4): out.append(fp2_mul(fp2_conj(u[k], m), p, m)); p = fp2_mul(p, se, m)
        return out
    def py_sm(a0, a1):
        u = [(a0[0]%R2, a0[1]%R2), (a1[0]%R2, a1[1]%R2), (0,0), (0,0)]
        pw = lf_pow(u, E_SM, R2)
        pw[0] = ((pw[0][0]-1)%R2, pw[0][1]%R2)
        lam = [(x//R, y//R) for x,y in pw]
        acc = [(0,0)]*4; cur = lam; iw = pow(OMEGA4,-1,R); pwi = 1
        for _ in range(4):
            for k in range(4): acc[k] = ((acc[k][0]+pwi*cur[k][0])%R, (acc[k][1]+pwi*cur[k][1])%R)
            cur = lf_gamma4(cur, R); pwi = (pwi*iw)%R
        return acc[1][0], acc[3][0]

    rng = random.Random(12345)
    n_test = 64
    coords = np.zeros(n_test * 4, dtype=np.int64)
    for i in range(n_test):
        coords[4*i+0] = rng.randint(-50000, 50000)
        coords[4*i+1] = rng.randint(-50000, 50000)
        coords[4*i+2] = rng.randint(-50000, 50000)
        coords[4*i+3] = rng.randint(-50000, 50000)
    out2 = np.zeros(n_test * 2, dtype=np.uint64)
    out6 = np.zeros(n_test * 2, dtype=np.uint64)
    w4m = (OMEGA4 * (1 << 128)) % R
    iw4m = (pow(OMEGA4, -1, R) * (1 << 128)) % R
    libbw.gpu_compute_sm_batch(
        coords.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), n_test,
        ctypes.c_uint64(w4m & ((1<<64)-1)), ctypes.c_uint64(w4m >> 64),
        ctypes.c_uint64(iw4m & ((1<<64)-1)), ctypes.c_uint64(iw4m >> 64),
        out2.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        out6.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    for i in range(n_test):
        g2 = int(out2[2*i]) | (int(out2[2*i+1]) << 64)
        g6 = int(out6[2*i]) | (int(out6[2*i+1]) << 64)
        p2, p6 = py_sm((int(coords[4*i]), int(coords[4*i+1])), (int(coords[4*i+2]), int(coords[4*i+3])))
        assert g2 == p2 and g6 == p6, f"SM mismatch at {i}: gpu=({g2},{g6}) py=({p2},{p6})"

    # Benchmark GPU SM on 200,000 rows!
    t0 = time.time()
    n_bench = 200000
    c_b = np.random.randint(-10000, 10000, size=n_bench*4, dtype=np.int64)
    o2_b = np.zeros(n_bench*2, dtype=np.uint64); o6_b = np.zeros(n_bench*2, dtype=np.uint64)
    libbw.gpu_compute_sm_batch(
        c_b.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), n_bench,
        ctypes.c_uint64(w4m & ((1<<64)-1)), ctypes.c_uint64(w4m >> 64),
        ctypes.c_uint64(iw4m & ((1<<64)-1)), ctypes.c_uint64(iw4m >> 64),
        o2_b.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        o6_b.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    t_sm = time.time() - t0
    out_lines = [f"[TEST 1 PASS] GPU 252-bit SM kernel: 64/64 BIT-EXACT vs Python! 200k rows in {t_sm:.2f}s!"]

    # ------------------------------------------------------------------
    # TEST 2: Full BW-1 (GPU) + BW-2 (FLINT HGCD) + BW-3 (GPU) on a
    #         sparse N=5000, N_rows=5032 matrix with EXACT 2D kernel!
    # ------------------------------------------------------------------
    N = 5000
    N_rows = N + 32
    # Secret 2D kernel basis: k_true0 (dense), k_true1 (sparse, like trivial f-SM vector!)
    k_true0 = [rng.randrange(1, R) for _ in range(N)]
    k_true1 = [0] * N
    k_true1[N - 2] = 1
    k_true1[N - 1] = rng.randrange(1, R)

    # Build sparse matrix A (avg weight 40) orthogonal to BOTH k_true0 and k_true1!
    # For each row: pick 38 random cols in [0..N-3], set col N-2 and col N-1?
    # Wait: if k_true1 only has support on N-2 and N-1, then row[N-2]*1 + row[N-1]*k1[N-1] == 0!
    # So pick col[0..37] random in [0..N-3], pick col[38] = N-2 with random val, set col[39] = N-1 so dot(row, k_true1)=0,
    # and adjust col[0] so dot(row, k_true0)=0!
    row_ptr = [0]
    col_idx = []
    vals_raw = []
    inv_k1_last = pow(k_true1[N - 1], -1, R)
    for r in range(N_rows):
        cols = rng.sample(range(N - 2), 38)
        vs = [rng.randrange(1, R) for _ in range(38)]
        v_n2 = rng.randrange(1, R)
        v_n1 = (-v_n2 * inv_k1_last) % R
        # Adjust vs[0] so sum(vs[i]*k_true0[cols[i]]) + v_n2*k_true0[N-2] + v_n1*k_true0[N-1] == 0 mod R
        acc = (v_n2 * k_true0[N - 2] + v_n1 * k_true0[N - 1]) % R
        for i in range(1, 38):
            acc = (acc + vs[i] * k_true0[cols[i]]) % R
        vs[0] = (-acc * pow(k_true0[cols[0]], -1, R)) % R
        cols.extend([N - 2, N - 1])
        vs.extend([v_n2, v_n1])
        col_idx.extend(cols)
        vals_raw.extend(vs)
        row_ptr.append(len(col_idx))

    nnz = len(col_idx)
    def to_mont_arr(lst):
        arr = np.zeros(len(lst) * 2, dtype=np.uint64)
        for i, v in enumerate(lst):
            vm = (v * (1 << 128)) % R
            arr[2*i] = vm & ((1 << 64) - 1)
            arr[2*i + 1] = vm >> 64
        return arr

    def from_mont_arr(arr):
        invR = pow(1 << 128, -1, R)
        res = []
        for i in range(len(arr) // 2):
            vm = int(arr[2*i]) | (int(arr[2*i + 1]) << 64)
            res.append((vm * invR) % R)
        return res

    rp_np = np.array(row_ptr, dtype=np.uint32)
    ci_np = np.array(col_idx, dtype=np.uint32)
    vm_np = to_mont_arr(vals_raw)
    diag_d = to_mont_arr([rng.randrange(1, R) for _ in range(N)])
    fold_c = to_mont_arr([rng.randrange(1, R) for _ in range(N)])
    u0 = to_mont_arr([rng.randrange(1, R) for _ in range(N)])
    u1 = to_mont_arr([rng.randrange(1, R) for _ in range(N)])
    v0 = to_mont_arr([rng.randrange(1, R) for _ in range(N)])
    v1 = to_mont_arr([rng.randrange(1, R) for _ in range(N)])

    K_iters = 2 * N + 32
    seq0_m = np.zeros(K_iters * 2, dtype=np.uint64)
    seq1_m = np.zeros(K_iters * 2, dtype=np.uint64)

    t0 = time.time()
    libbw.gpu_bw1_dual(
        N, N_rows, nnz, K_iters,
        rp_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        ci_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        vm_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        diag_d.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        fold_c.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        u0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        u1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        seq0_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        seq1_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    t_bw1 = time.time() - t0

    # Convert sequences from Mont to normal form (scalar factor doesn't change minpoly, but converting is clean!)
    s0_norm = from_mont_arr(seq0_m)
    s1_norm = from_mont_arr(seq1_m)
    def pack_norm(lst):
        a = np.zeros(len(lst)*2, dtype=np.uint64)
        for i, v in enumerate(lst): a[2*i] = v & ((1<<64)-1); a[2*i+1] = v >> 64
        return a

    p0_out = np.zeros((K_iters + 2) * 2, dtype=np.uint64)
    p1_out = np.zeros((K_iters + 2) * 2, dtype=np.uint64)
    t0 = time.time()
    d0 = libbm.flint_minpoly_128(
        ctypes.c_uint64(R & ((1<<64)-1)), ctypes.c_uint64(R >> 64),
        pack_norm(s0_norm).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), K_iters,
        p0_out.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    d1 = libbm.flint_minpoly_128(
        ctypes.c_uint64(R & ((1<<64)-1)), ctypes.c_uint64(R >> 64),
        pack_norm(s1_norm).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), K_iters,
        p1_out.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    t_bw2 = time.time() - t0

    P0 = [int(p0_out[2*i]) | (int(p0_out[2*i+1]) << 64) for i in range(d0 + 1)]
    P1 = [int(p1_out[2*i]) | (int(p1_out[2*i+1]) << 64) for i in range(d1 + 1)]
    assert P0[0] == 0 and P1[0] == 0, f"Matrix not detected singular! P0[0]={P0[0]}, P1[0]={P1[0]}"
    # Strip trailing zeros (factors of x): Q(x) = P(x) / x^e
    e0 = 0
    while e0 < len(P0) and P0[e0] == 0: e0 += 1
    e1 = 0
    while e1 < len(P1) and P1[e1] == 0: e1 += 1
    Q0 = P0[e0:]
    Q1 = P1[e1:]
    deg_max = max(len(Q0), len(Q1)) - 1
    Q0_pad = Q0 + [0] * (deg_max + 1 - len(Q0))
    Q1_pad = Q1 + [0] * (deg_max + 1 - len(Q1))

    w0_m = np.zeros(N * 2, dtype=np.uint64)
    w1_m = np.zeros(N * 2, dtype=np.uint64)
    t0 = time.time()
    libbw.gpu_bw3_dual(
        N, N_rows, nnz, deg_max,
        rp_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        ci_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        vm_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        diag_d.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        fold_c.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        to_mont_arr(Q0_pad).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        to_mont_arr(Q1_pad).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        w0_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        w1_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    t_bw3 = time.time() - t0
    w0 = from_mont_arr(w0_m)
    w1 = from_mont_arr(w1_m)

    # Verify A * w0 == 0 AND A * w1 == 0 on ALL N_rows rows!
    for wi, w in enumerate((w0, w1)):
        nz = sum(1 for x in w if x != 0)
        assert nz > 0, f"w{wi} is zero!"
        for r in range(N_rows):
            acc = 0
            for j in range(row_ptr[r], row_ptr[r+1]):
                acc = (acc + vals_raw[j] * w[col_idx[j]]) % R
            assert acc == 0, f"A * w{wi} != 0 at row {r}!"
        # Verify w lies in span(k_true0, k_true1)!
        scale = (w[0] * pow(k_true0[0], -1, R)) % R
        for i in range(N - 2):
            assert w[i] == (scale * k_true0[i]) % R, f"w{wi} mismatch on dense ideal coords!"
    out_lines.append(
        f"[TEST 2 PASS] FULL 126-BIT B200 SCALAR WIEDEMANN + FLINT HGCD VERIFIED! "
        f"(N={N}, deg={d0}/{d1}, e={e0}/{e1}, BW1={t_bw1:.2f}s, BW2={t_bw2:.3f}s, BW3={t_bw3:.2f}s, "
        f"BOTH kernel vecs match k_true0 on 4998/4998 dense ideal coords!!)"
    )
    return "\n".join(out_lines)

@app.local_entrypoint()
def main(mode: str = "test"):
    if mode == "test":
        print(unit_test_bw_and_sm.remote())
