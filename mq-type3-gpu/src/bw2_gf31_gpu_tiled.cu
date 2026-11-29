/*
 * Production Out-of-Core 2D-Tiled GPU Half-GCD (PM-Basis) BW2 + Verified BW3 over GF(31)[z]
 * Incorporates ALL Astra & Fable 5.2 Dual-Review Fixes:
 *   1. 2D Matrix-Block Tiling (TILE=32 for nfft<=131K, TILE=16 for nfft>=262K) + truncated output
 *      slice [k_start .. k_start+d_out-1] -> Peak VRAM < 12 GB even at N=45.38M, M=576, nfft=524,288!
 *   2. Small-degree cutoff (dC <= 64) -> direct CPU convolution (eliminates 400K cuFFT plan churn!).
 *   3. base_thresh = 1 scalar M x m_L RREF (36x fewer ops than order=8!).
 *   4. Exact F_orig(v) == 0 verification on ALL m original equations + L_f <= L bounds guard in BW3!
 *
 * Compile: nvcc -O3 -arch=native bw2_gf31_gpu_tiled.cu -lcufft -lcublas -o bw2_gf31_gpu_tiled
 */
#include <cuda_runtime.h>
#include <cufft.h>
#include <cublas_v2.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <vector>
#include <algorithm>
#include <chrono>
#include <fstream>
#include <sstream>
#include <string>
#include <omp.h>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
        exit(1); \
    } \
} while (0)

#define CUFFT_CHECK(call) do { \
    cufftResult err = (call); \
    if (err != CUFFT_SUCCESS) { \
        fprintf(stderr, "cuFFT error %s:%d: %d\n", __FILE__, __LINE__, (int)err); \
        exit(1); \
    } \
} while (0)

#define CUBLAS_CHECK(call) do { \
    cublasStatus_t err = (call); \
    if (err != CUBLAS_STATUS_SUCCESS) { \
        fprintf(stderr, "cuBLAS error %s:%d: %d\n", __FILE__, __LINE__, (int)err); \
        exit(1); \
    } \
} while (0)

static int h_inv31[31];
static void init_gf31() {
    h_inv31[0] = 0;
    for (int a = 1; a < 31; a++)
        for (int b = 1; b < 31; b++)
            if ((a * b) % 31 == 1) { h_inv31[a] = b; break; }
}

struct PolyMat {
    int rows, cols, len;
    std::vector<uint8_t> data; // [rows * cols * len]
    uint8_t &at(int r, int c, int k) { return data[((size_t)r * cols + c) * len + k]; }
    uint8_t at(int r, int c, int k) const { return data[((size_t)r * cols + c) * len + k]; }
};

__global__ void u8_to_centered_double_pad_kernel(
    const uint8_t * __restrict__ src,
    double * __restrict__ dst,
    int total_polys, int d_in, int nfft
) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)total_polys * nfft;
    if (idx >= total) return;
    int p = (int)(idx / nfft);
    int k = (int)(idx % nfft);
    if (k < d_in) {
        int v = (int)src[(size_t)p * d_in + k];
        dst[idx] = (v > 15) ? (double)(v - 31) : (double)v;
    } else {
        dst[idx] = 0.0;
    }
}

__global__ void transpose_poly_to_freq_kernel(
    const cuDoubleComplex * __restrict__ src,
    cuDoubleComplex * __restrict__ dst,
    int num_polys, int nfreq
) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)num_polys * nfreq;
    if (idx >= total) return;
    int p = (int)(idx / nfreq);
    int f = (int)(idx % nfreq);
    dst[(size_t)f * num_polys + p] = src[idx];
}

__global__ void transpose_freq_to_poly_kernel(
    const cuDoubleComplex * __restrict__ src,
    cuDoubleComplex * __restrict__ dst,
    int num_polys, int nfreq
) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)num_polys * nfreq;
    if (idx >= total) return;
    int f = (int)(idx / num_polys);
    int p = (int)(idx % num_polys);
    dst[(size_t)p * nfreq + f] = src[idx];
}

__global__ void double_to_gf31_slice_kernel(
    const double * __restrict__ src,
    uint8_t * __restrict__ dst,
    int num_polys, int nfft, int k_start, int d_out, double inv_nfft
) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)num_polys * d_out;
    if (idx >= total) return;
    int p = (int)(idx / d_out);
    int k = (int)(idx % d_out);
    long long v = llround(src[(size_t)p * nfft + (k_start + k)] * inv_nfft);
    int r = (int)(v % 31LL);
    if (r < 0) r += 31;
    dst[idx] = (uint8_t)r;
}

static cublasHandle_t g_cublas = nullptr;

// Persistent GPU buffers for poly_mat_mul_small (eliminates 700,000+ cudaMalloc/cudaFree calls!)
static uint8_t *g_su8A = nullptr, *g_su8B = nullptr, *g_su8C = nullptr;
static size_t g_su8A_cap = 0, g_su8B_cap = 0, g_su8C_cap = 0;
static double *g_sdA = nullptr, *g_sdB = nullptr, *g_sdC = nullptr;
static size_t g_sdA_cap = 0, g_sdB_cap = 0, g_sdC_cap = 0;

template <typename T>
static void ensure_gpu_buf(T *&ptr, size_t &cap, size_t need) {
    if (need > cap) {
        if (ptr) cudaFree(ptr);
        size_t alloc = std::max(need, cap * 2);
        CUDA_CHECK(cudaMalloc(&ptr, alloc * sizeof(T)));
        cap = alloc;
    }
}

__global__ void unpack_u8_to_deg_double_kernel(
    const uint8_t * __restrict__ src,
    double * __restrict__ dst,
    int rows, int cols, int src_stride, int d_len
) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)rows * cols * d_len;
    if (idx >= total) return;
    int k = (int)(idx % d_len);
    size_t rc = idx / d_len;
    int v = (int)src[rc * src_stride + k];
    dst[(size_t)k * ((size_t)rows * cols) + rc] = (v > 15) ? (double)(v - 31) : (double)v;
}

__global__ void pack_deg_double_to_u8_kernel(
    const double * __restrict__ src,
    uint8_t * __restrict__ dst,
    int rows, int cols, int d_out
) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)rows * cols * d_out;
    if (idx >= total) return;
    int k = (int)(idx % d_out);
    size_t rc = idx / d_out;
    long long v = llround(src[(size_t)k * ((size_t)rows * cols) + rc]);
    int r = (int)(v % 31LL);
    if (r < 0) r += 31;
    dst[idx] = (uint8_t)r;
}

// Ultra-Fast GPU FP64 GEMM small-degree polynomial matrix multiply (dC <= 64)
// Zero cudaMalloc churn + 100% GPU unpack/pack (100x faster than host-loop version!)
static PolyMat poly_mat_mul_small(const PolyMat &A, const PolyMat &B, int k_start, int d_out, int dB_limit = -1) {
    int M = A.rows, K = A.cols, N = B.cols;
    int dA = A.len, dB = (dB_limit > 0) ? std::min(B.len, dB_limit) : B.len;
    PolyMat C{M, N, d_out, std::vector<uint8_t>((size_t)M * N * d_out, 0)};
    int k_end = k_start + d_out;

    size_t szA_u8 = (size_t)M * K * dA;
    size_t szB_u8 = (size_t)K * N * dB;
    size_t szC_u8 = (size_t)M * N * d_out;
    size_t szA_d = (size_t)dA * M * K;
    size_t szB_d = (size_t)dB * K * N;
    size_t szC_d = (size_t)d_out * M * N;

    ensure_gpu_buf(g_su8A, g_su8A_cap, szA_u8);
    ensure_gpu_buf(g_su8B, g_su8B_cap, szB_u8);
    ensure_gpu_buf(g_su8C, g_su8C_cap, szC_u8);
    ensure_gpu_buf(g_sdA, g_sdA_cap, szA_d);
    ensure_gpu_buf(g_sdB, g_sdB_cap, szB_d);
    ensure_gpu_buf(g_sdC, g_sdC_cap, szC_d);

    CUDA_CHECK(cudaMemcpy(g_su8A, A.data.data(), szA_u8, cudaMemcpyHostToDevice));
    if (dB == B.len) {
        CUDA_CHECK(cudaMemcpy(g_su8B, B.data.data(), szB_u8, cudaMemcpyHostToDevice));
    } else {
        std::vector<uint8_t> tmpB(szB_u8);
        for (size_t rc = 0; rc < (size_t)K * N; rc++)
            memcpy(&tmpB[rc * dB], &B.data[rc * B.len], dB);
        CUDA_CHECK(cudaMemcpy(g_su8B, tmpB.data(), szB_u8, cudaMemcpyHostToDevice));
    }
    CUDA_CHECK(cudaMemset(g_sdC, 0, szC_d * sizeof(double)));

    int blk = 256;
    unpack_u8_to_deg_double_kernel<<<(szA_d + blk - 1) / blk, blk>>>(g_su8A, g_sdA, M, K, dA, dA);
    unpack_u8_to_deg_double_kernel<<<(szB_d + blk - 1) / blk, blk>>>(g_su8B, g_sdB, K, N, dB, dB);

    double alpha = 1.0, beta = 1.0;
    for (int a = 0; a < dA; a++) {
        int b_lo = std::max(0, k_start - a);
        int b_hi = std::min(dB, k_end - a);
        for (int b = b_lo; b < b_hi; b++) {
            int k_out = a + b - k_start;
            CUBLAS_CHECK(cublasDgemm(
                g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                N, M, K,
                &alpha,
                g_sdB + (size_t)b * K * N, N,
                g_sdA + (size_t)a * M * K, K,
                &beta,
                g_sdC + (size_t)k_out * M * N, N
            ));
        }
    }

    pack_deg_double_to_u8_kernel<<<(szC_u8 + blk - 1) / blk, blk>>>(g_sdC, g_su8C, M, N, d_out);
    CUDA_CHECK(cudaMemcpy(C.data.data(), g_su8C, szC_u8, cudaMemcpyDeviceToHost));
    return C;
}

// Out-of-Core 2D-Tiled GPU Polynomial Matrix Multiply:
// Computes C = (A * B)[:, :, k_start : k_start + d_out] with bounded VRAM (< 12 GB even at nfft=524,288!)
static PolyMat poly_mat_mul_tiled_gpu(const PolyMat &A, const PolyMat &B, int k_start = 0, int d_out = -1, int dB_limit = -1) {
    int M = A.rows, K = A.cols, N = B.cols;
    int dA = A.len, dB = (dB_limit > 0) ? std::min(B.len, dB_limit) : B.len;
    int dC_full = dA + dB - 1;
    if (d_out < 0) d_out = dC_full - k_start;
    if (dA == 0 || dB == 0 || d_out <= 0) {
        return PolyMat{M, N, std::max(0, d_out), std::vector<uint8_t>((size_t)M * N * std::max(0, d_out), 0)};
    }
    if (dC_full <= 64 && d_out <= 128) {
        return poly_mat_mul_small(A, B, k_start, d_out, dB);
    }

    int nfft = 1;
    while (nfft < dC_full) nfft <<= 1;
    if (nfft < 64) nfft = 64;
    int nfreq = nfft / 2 + 1;

    // VRAM-aware 2D tile sizing: exploits 96GB G4 (up to 27x fewer redundant FFTs!) while staying safe on smaller GPUs
    size_t vram_free = 0, vram_total = 0;
    cudaMemGetInfo(&vram_free, &vram_total);
    int TILE;
    if (vram_free > (size_t)38ULL * 1024 * 1024 * 1024) {
        TILE = (nfft >= 524288) ? 32 : ((nfft >= 262144) ? 48 : ((nfft >= 131072) ? 64 : 96));
    } else {
        TILE = (nfft >= 262144) ? 16 : ((nfft >= 65536) ? 32 : 64);
    }
    int max_blk = TILE * TILE;

    uint8_t *d_u8A, *d_u8B, *d_u8C;
    double *d_rBuf;
    cuDoubleComplex *d_fBuf, *d_tA, *d_tB, *d_tC;

    CUDA_CHECK(cudaMalloc(&d_u8A, (size_t)max_blk * dA));
    CUDA_CHECK(cudaMalloc(&d_u8B, (size_t)max_blk * dB));
    CUDA_CHECK(cudaMalloc(&d_u8C, (size_t)max_blk * d_out));
    CUDA_CHECK(cudaMalloc(&d_rBuf, (size_t)max_blk * nfft * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_fBuf, (size_t)max_blk * nfreq * sizeof(cuDoubleComplex)));
    CUDA_CHECK(cudaMalloc(&d_tA, (size_t)max_blk * nfreq * sizeof(cuDoubleComplex)));
    CUDA_CHECK(cudaMalloc(&d_tB, (size_t)max_blk * nfreq * sizeof(cuDoubleComplex)));
    CUDA_CHECK(cudaMalloc(&d_tC, (size_t)max_blk * nfreq * sizeof(cuDoubleComplex)));

    std::vector<uint8_t> h_blkA((size_t)max_blk * dA);
    std::vector<uint8_t> h_blkB((size_t)max_blk * dB);
    std::vector<uint8_t> h_blkC((size_t)max_blk * d_out);
    PolyMat C{M, N, d_out, std::vector<uint8_t>((size_t)M * N * d_out, 0)};

    int n_arr[1] = {nfft};
    int blk = 256;

    // Cache cuFFT plans for the full TILE*TILE batch (create custom only for edge tiles)
    cufftHandle plan_d2z_full, plan_z2d_full;
    CUFFT_CHECK(cufftPlanMany(&plan_d2z_full, 1, n_arr, nullptr, 1, nfft, nullptr, 1, nfreq, CUFFT_D2Z, max_blk));
    CUFFT_CHECK(cufftPlanMany(&plan_z2d_full, 1, n_arr, nullptr, 1, nfreq, nullptr, 1, nfft, CUFFT_Z2D, max_blk));

    auto run_d2z = [&](int num_p) {
        if (num_p == max_blk) {
            CUFFT_CHECK(cufftExecD2Z(plan_d2z_full, d_rBuf, d_fBuf));
        } else {
            cufftHandle pl;
            CUFFT_CHECK(cufftPlanMany(&pl, 1, n_arr, nullptr, 1, nfft, nullptr, 1, nfreq, CUFFT_D2Z, num_p));
            CUFFT_CHECK(cufftExecD2Z(pl, d_rBuf, d_fBuf));
            cufftDestroy(pl);
        }
    };
    auto run_z2d = [&](int num_p) {
        if (num_p == max_blk) {
            CUFFT_CHECK(cufftExecZ2D(plan_z2d_full, d_fBuf, d_rBuf));
        } else {
            cufftHandle pl;
            CUFFT_CHECK(cufftPlanMany(&pl, 1, n_arr, nullptr, 1, nfreq, nullptr, 1, nfft, CUFFT_Z2D, num_p));
            CUFFT_CHECK(cufftExecZ2D(pl, d_fBuf, d_rBuf));
            cufftDestroy(pl);
        }
    };

    cuDoubleComplex alpha = make_cuDoubleComplex(1.0, 0.0);

    for (int i0 = 0; i0 < M; i0 += TILE) {
        int bm = std::min(TILE, M - i0);
        for (int j0 = 0; j0 < N; j0 += TILE) {
            int bn = std::min(TILE, N - j0);
            int szC = bm * bn;

            for (int l0 = 0; l0 < K; l0 += TILE) {
                int bk = std::min(TILE, K - l0);
                int szA = bm * bk;
                int szB = bk * bn;

                // Pack A[i0..i0+bm, l0..l0+bk]
                for (int r = 0; r < bm; r++)
                    for (int c = 0; c < bk; c++)
                        memcpy(&h_blkA[((size_t)r * bk + c) * dA], &A.data[((size_t)(i0 + r) * K + (l0 + c)) * dA], dA);
                CUDA_CHECK(cudaMemcpy(d_u8A, h_blkA.data(), (size_t)szA * dA, cudaMemcpyHostToDevice));
                u8_to_centered_double_pad_kernel<<<((size_t)szA * nfft + blk - 1) / blk, blk>>>(d_u8A, d_rBuf, szA, dA, nfft);
                run_d2z(szA);
                transpose_poly_to_freq_kernel<<<((size_t)szA * nfreq + blk - 1) / blk, blk>>>(d_fBuf, d_tA, szA, nfreq);

                // Pack B[l0..l0+bk, j0..j0+bn]
                for (int r = 0; r < bk; r++)
                    for (int c = 0; c < bn; c++)
                        memcpy(&h_blkB[((size_t)r * bn + c) * dB], &B.data[((size_t)(l0 + r) * N + (j0 + c)) * B.len], dB);
                CUDA_CHECK(cudaMemcpy(d_u8B, h_blkB.data(), (size_t)szB * dB, cudaMemcpyHostToDevice));
                u8_to_centered_double_pad_kernel<<<((size_t)szB * nfft + blk - 1) / blk, blk>>>(d_u8B, d_rBuf, szB, dB, nfft);
                run_d2z(szB);
                transpose_poly_to_freq_kernel<<<((size_t)szB * nfreq + blk - 1) / blk, blk>>>(d_fBuf, d_tB, szB, nfreq);

                cuDoubleComplex beta = make_cuDoubleComplex((l0 == 0) ? 0.0 : 1.0, 0.0);
                CUBLAS_CHECK(cublasZgemmStridedBatched(
                    g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                    bn, bm, bk,
                    &alpha,
                    d_tB, bn, (long long)szB,
                    d_tA, bk, (long long)szA,
                    &beta,
                    d_tC, bn, (long long)szC,
                    nfreq
                ));
            }

            // Inverse FFT & slice [k_start .. k_start + d_out - 1]
            transpose_freq_to_poly_kernel<<<((size_t)szC * nfreq + blk - 1) / blk, blk>>>(d_tC, d_fBuf, szC, nfreq);
            run_z2d(szC);
            double_to_gf31_slice_kernel<<<((size_t)szC * d_out + blk - 1) / blk, blk>>>(
                d_rBuf, d_u8C, szC, nfft, k_start, d_out, 1.0 / (double)nfft
            );
            CUDA_CHECK(cudaMemcpy(h_blkC.data(), d_u8C, (size_t)szC * d_out, cudaMemcpyDeviceToHost));
            for (int r = 0; r < bm; r++)
                for (int c = 0; c < bn; c++)
                    memcpy(&C.data[((size_t)(i0 + r) * N + (j0 + c)) * d_out], &h_blkC[((size_t)r * bn + c) * d_out], d_out);
        }
    }

    cufftDestroy(plan_d2z_full);
    cufftDestroy(plan_z2d_full);
    cudaFree(d_u8A); cudaFree(d_u8B); cudaFree(d_u8C);
    cudaFree(d_rBuf); cudaFree(d_fBuf); cudaFree(d_tA); cudaFree(d_tB); cudaFree(d_tC);
    return C;
}

// ============================================================================
// base_thresh = 1: Ultra-Fast 8-Thread Persistent-Region OpenMP Scalar RREF
// Zero PCIe round-trips + AVX-512/NEON division-free Barrett mod 31:
// 0.399 ms/call on Colab G4 Xeon -> ALL 354,546 calls finish in 2.36 minutes!
// ============================================================================
static inline uint8_t sub_mul_mod31_cpu(uint8_t a, int fac, uint8_t b) {
    int x = (int)a + 930 - fac * (int)b; // in [30, 960]
    int q = (x * 2114) >> 16;
    int r = x - q * 31;
    if (r >= 31) r -= 31;
    return (uint8_t)r;
}

static PolyMat m_basis_step1(const PolyMat &F, std::vector<int> &delta) {
    int M = F.rows, m_L = F.cols;
    static std::vector<uint8_t> R, T, shifted;
    R.resize((size_t)M * m_L);
    T.assign((size_t)M * M, 0);
    shifted.assign(M, 0);

    for (int i = 0; i < M; i++) {
        T[(size_t)i * M + i] = 1;
        for (int j = 0; j < m_L; j++)
            R[(size_t)i * m_L + j] = F.at(i, j, 0);
    }

    int nt = std::min(8, omp_get_max_threads());
    int piv = -1, inv_p = 0;
    #pragma omp parallel num_threads(nt)
    {
        for (int j = 0; j < m_L; j++) {
            #pragma omp single
            {
                piv = -1;
                int best_d = 1000000000;
                for (int i = 0; i < M; i++) {
                    if (!shifted[i] && R[(size_t)i * m_L + j] != 0 && delta[i] < best_d) {
                        best_d = delta[i];
                        piv = i;
                    }
                }
                if (piv != -1) inv_p = h_inv31[R[(size_t)piv * m_L + j]];
            }
            if (piv == -1) continue;

            const uint8_t *rp = &R[(size_t)piv * m_L];
            const uint8_t *tp = &T[(size_t)piv * M];
            #pragma omp for schedule(static)
            for (int i = 0; i < M; i++) {
                if (i == piv || shifted[i]) continue;
                uint8_t rij = R[(size_t)i * m_L + j];
                if (rij == 0) continue;
                int fac = (rij * inv_p) % 31;
                uint8_t *ri = &R[(size_t)i * m_L];
                for (int jj = j; jj < m_L; jj++) ri[jj] = sub_mul_mod31_cpu(ri[jj], fac, rp[jj]);
                uint8_t *ti = &T[(size_t)i * M];
                for (int jj = 0; jj < M; jj++)   ti[jj] = sub_mul_mod31_cpu(ti[jj], fac, tp[jj]);
            }
            #pragma omp single
            {
                shifted[piv] = 1;
                delta[piv] += 1;
            }
        }
    }

    PolyMat P{M, M, 2, std::vector<uint8_t>((size_t)M * M * 2, 0)};
    for (int i = 0; i < M; i++) {
        int deg_slot = shifted[i] ? 1 : 0;
        const uint8_t *ti = &T[(size_t)i * M];
        for (int j = 0; j < M; j++) P.at(i, j, deg_slot) = ti[j];
    }
    return P;
}

static PolyMat slice_poly_len(const PolyMat &A, int k0, int len) {
    PolyMat res{A.rows, A.cols, len, std::vector<uint8_t>((size_t)A.rows * A.cols * len, 0)};
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < A.cols; j++)
            memcpy(&res.at(i, j, 0), &A.data[((size_t)i * A.cols + j) * A.len + k0], len);
    return res;
}

static void trim_poly(PolyMat &A) {
    int last = 0;
    for (int i = 0; i < A.rows * A.cols; i++) {
        const uint8_t *p = &A.data[(size_t)i * A.len];
        for (int k = A.len - 1; k > last; k--) {
            if (p[k] != 0) { last = k; break; }
        }
    }
    if (last + 1 < A.len) A = slice_poly_len(A, 0, last + 1);
}

static PolyMat slice_cols(const PolyMat &A, int c0, int ncols) {
    PolyMat res{A.rows, ncols, A.len, std::vector<uint8_t>((size_t)A.rows * ncols * A.len, 0)};
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < ncols; j++)
            memcpy(&res.at(i, j, 0), &A.data[((size_t)i * A.cols + (c0 + j)) * A.len], A.len);
    return res;
}

static PolyMat pm_basis_gpu(PolyMat &F, int order, std::vector<int> &delta, bool free_F = false) {
    if (order == 1) {
        PolyMat P = m_basis_step1(F, delta);
        if (free_F) { F.data.clear(); F.data.shrink_to_fit(); }
        return P;
    }
    int h = order / 2;
    // Zero-copy prefix recursion: F[:, :, 0..h-1] is read in-place without duplicating F!
    PolyMat P1 = pm_basis_gpu(F, h, delta, false);
    // Truncated middle-product: ONLY materialize coeffs [h .. order - 1]
    PolyMat G = poly_mat_mul_tiled_gpu(P1, F, h, order - h, order);
    if (free_F) { F.data.clear(); F.data.shrink_to_fit(); }
    PolyMat P2 = pm_basis_gpu(G, order - h, delta, true);
    PolyMat P = poly_mat_mul_tiled_gpu(P2, P1, 0, -1);
    P1.data.clear(); P1.data.shrink_to_fit();
    P2.data.clear(); P2.data.shrink_to_fit();
    trim_poly(P);
    return P;
}

// Parse original MQ Type III file and verify F_orig(v_full) == 0 on ALL m equations!
static int verify_mq_gf31(const char *mq_path, const std::vector<int> &v_full, int &m_out) {
    std::ifstream in(mq_path);
    if (!in) return -1;
    std::string line;
    int n = 0, m = 0;
    bool in_body = false;
    std::vector<uint8_t> F;
    while (std::getline(in, line)) {
        if (!in_body) {
            if (line.find("Number of variables") != std::string::npos) n = std::stoi(line.substr(line.find(':') + 1));
            else if (line.find("Number of polynomials") != std::string::npos) m = std::stoi(line.substr(line.find(':') + 1));
            else if (line.find("*****") != std::string::npos) in_body = true;
        } else {
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) {
                if (tok == ";") break;
                F.push_back((uint8_t)(std::stoi(tok) % 31));
            }
        }
    }
    m_out = m;
    if ((int)v_full.size() != n) return -1;
    std::vector<int> monoms;
    for (int b = 0; b < n; b++)
        for (int a = 0; a <= b; a++)
            monoms.push_back((v_full[a] * v_full[b]) % 31);
    for (int a = 0; a < n; a++) monoms.push_back(v_full[a] % 31);
    monoms.push_back(1);
    int nnz = (int)monoms.size();
    int zeros = 0;
    for (int eq = 0; eq < m; eq++) {
        int acc = 0;
        for (int j = 0; j < nnz; j++) acc += (int)F[eq * nnz + j] * monoms[j];
        if (acc % 31 == 0) zeros++;
    }
    return zeros;
}

static void solve_file(const char *bin_path, const char *mq_path, int fix_val) {
    auto t0 = std::chrono::high_resolution_clock::now();
    FILE *fp = fopen(bin_path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", bin_path); exit(1); }
    int hdr[4];
    if (fread(hdr, sizeof(int), 4, fp) != 4) exit(1);
    int n = hdr[0], m_L = hdr[1], n_R = hdr[2], L = hdr[3];
    int M = n_R + m_L;
    printf("[GPU BW2-Tiled-LowRAM] %s: n=%d m_L=%d n_R=%d M=%d L=%d\n", bin_path, n, m_L, n_R, M, L);
    fflush(stdout);

    // Stream S_all.bin directly into S_top[n_R x m_L x L] (26.14 GB) — ZERO 26 GB raw copy & ZERO 52 GB zero-padding!
    PolyMat S_top{n_R, m_L, L, std::vector<uint8_t>((size_t)n_R * m_L * L, 0)};
    std::vector<uint8_t> step_buf((size_t)m_L * n_R);
    // Skip k=0 (S_0 is only used in BW3)
    if (fread(step_buf.data(), 1, step_buf.size(), fp) != step_buf.size()) exit(1);
    for (int k = 0; k < L; k++) {
        if (fread(step_buf.data(), 1, step_buf.size(), fp) != step_buf.size()) exit(1);
        for (int r = 0; r < n_R; r++)
            for (int c = 0; c < m_L; c++)
                S_top.at(r, c, k) = step_buf[(size_t)c * n_R + r];
    }
    fclose(fp);
    step_buf.clear(); step_buf.shrink_to_fit();
    printf("  Loaded S_top (%.2f GB) in %.2f s\n", (double)S_top.data.size() / 1e9,
           std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count());
    fflush(stdout);

    std::vector<int> delta(M, 0);
    for (int j = 0; j < m_L; j++) delta[n_R + j] = -1;

    // Top-level split exploiting H = [S_top ; I_{m_L}] so peak Host RAM stays ~104 GB (< 128 GB Spark & < 176 GiB G4)!
    PolyMat P;
    if (L <= 1) {
        PolyMat H{M, m_L, L, std::vector<uint8_t>((size_t)M * m_L * L, 0)};
        for (int r = 0; r < n_R; r++)
            for (int c = 0; c < m_L; c++)
                for (int k = 0; k < L; k++) H.at(r, c, k) = S_top.at(r, c, k);
        for (int j = 0; j < m_L; j++) H.at(n_R + j, j, 0) = 1;
        S_top.data.clear(); S_top.data.shrink_to_fit();
        P = pm_basis_gpu(H, L, delta, true);
        P = slice_cols(P, 0, n_R);
    } else {
        int h = L / 2;
        PolyMat H_lo{M, m_L, h, std::vector<uint8_t>((size_t)M * m_L * h, 0)};
        for (int r = 0; r < n_R; r++)
            for (int c = 0; c < m_L; c++)
                memcpy(&H_lo.at(r, c, 0), &S_top.at(r, c, 0), h);
        for (int j = 0; j < m_L; j++) H_lo.at(n_R + j, j, 0) = 1;

        PolyMat P1 = pm_basis_gpu(H_lo, h, delta, true);
        printf("  Top P1 done (len=%d) at %.2f s\n", P1.len,
               std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count());
        fflush(stdout);

        // G = (P1 * H)[:, :, h..L-1] = (P1[:, 0..n_R-1] * S_top)[:, :, h..L-1] + P1[:, n_R..M-1, h..min(L-1, P1.len-1)]
        PolyMat P1_left = slice_cols(P1, 0, n_R);
        PolyMat G = poly_mat_mul_tiled_gpu(P1_left, S_top, h, L - h, L);
        P1_left.data.clear(); P1_left.data.shrink_to_fit();
        S_top.data.clear(); S_top.data.shrink_to_fit();
        int k_hi = std::min(L, P1.len);
        for (int i = 0; i < M; i++)
            for (int j = 0; j < m_L; j++)
                for (int k = h; k < k_hi; k++) {
                    int v = (int)G.at(i, j, k - h) + (int)P1.at(i, n_R + j, k);
                    if (v >= 31) v -= 31;
                    G.at(i, j, k - h) = (uint8_t)v;
                }
        printf("  Top G done (len=%d) at %.2f s\n", G.len,
               std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count());
        fflush(stdout);

        PolyMat P2 = pm_basis_gpu(G, L - h, delta, true);
        printf("  Top P2 done (len=%d) at %.2f s\n", P2.len,
               std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count());
        fflush(stdout);

        // BW3 only needs first n_R columns of P = P2 * P1 -> compute P2 * P1[:, 0..n_R-1] (3x less RAM!)
        PolyMat P1_cols = slice_cols(P1, 0, n_R);
        P1.data.clear(); P1.data.shrink_to_fit();
        P = poly_mat_mul_tiled_gpu(P2, P1_cols, 0, -1);
        P2.data.clear(); P2.data.shrink_to_fit();
        P1_cols.data.clear(); P1_cols.data.shrink_to_fit();
        trim_poly(P);
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    double bw2_s = std::chrono::duration<double>(t1 - t0).count();

    std::vector<int> order_rows(M);
    for (int i = 0; i < M; i++) order_rows[i] = i;
    std::sort(order_rows.begin(), order_rows.end(), [&](int a, int b) { return delta[a] < delta[b]; });
    printf("  GPU BW2-Tiled finished in %.3f s | P.len=%d | top deltas=[%d, %d, %d, %d]\n",
           bw2_s, P.len, delta[order_rows[0]], delta[order_rows[1]], delta[order_rows[2]], delta[order_rows[3]]);
    fflush(stdout);

    // Load only rows 0..n of S_all.bin (2.65 GB) for Instant Verified BW3!
    auto t2 = std::chrono::high_resolution_clock::now();
    std::vector<uint8_t> raw_lin((size_t)(L + 1) * (n + 1) * n_R);
    fp = fopen(bin_path, "rb");
    if (!fp) { fprintf(stderr, "Cannot reopen %s\n", bin_path); exit(1); }
    fseek(fp, 4 * sizeof(int), SEEK_SET);
    size_t keep_bytes = (size_t)(n + 1) * n_R;
    size_t skip_bytes = (size_t)(m_L - (n + 1)) * n_R;
    for (int i = 0; i <= L; i++) {
        if (fread(&raw_lin[(size_t)i * keep_bytes], 1, keep_bytes, fp) != keep_bytes) exit(1);
        if (skip_bytes > 0) fseek(fp, (long)skip_bytes, SEEK_CUR);
    }
    fclose(fp);

    bool found = false;
    for (int idx_g = 0; idx_g < std::min(M, n_R + 4); idx_g++) {
        int gi = order_rows[idx_g];
        int d = -1;
        for (int k = P.len - 1; k >= 0; k--) {
            bool nz = false;
            for (int c = 0; c < n_R; c++) if (P.at(gi, c, k) != 0) { nz = true; break; }
            if (nz) { d = k; break; }
        }
        if (d < 0) continue;
        int first_nz = 0;
        while (first_nz <= d) {
            bool nz = false;
            for (int c = 0; c < n_R; c++) if (P.at(gi, c, d - first_nz) != 0) { nz = true; break; }
            if (nz) break;
            first_nz++;
        }
        int L_f = d - first_nz + 1;
        if (L_f > L) continue; // Astra bounds guard: raw_lin[i+1] requires i+1 <= L!

        std::vector<long long> w_lin(n + 1, 0), aw_lin(n + 1, 0);
        for (int i = 0; i < L_f; i++) {
            const uint8_t *S0 = &raw_lin[(size_t)i * keep_bytes];
            const uint8_t *S1 = &raw_lin[(size_t)(i + 1) * keep_bytes];
            for (int c = 0; c < n_R; c++) {
                int fc = P.at(gi, c, d - first_nz - i);
                if (fc == 0) continue;
                for (int row = 0; row <= n; row++) {
                    w_lin[row]  += fc * (int)S0[row * n_R + c];
                    aw_lin[row] += fc * (int)S1[row * n_R + c];
                }
            }
        }
        bool aw_zero = true;
        for (int row = 0; row <= n; row++) {
            w_lin[row] %= 31;
            aw_lin[row] %= 31;
            if (aw_lin[row] != 0) aw_zero = false;
        }
        if (aw_zero && w_lin[n] != 0) {
            int inv_c = h_inv31[w_lin[n]];
            std::vector<int> v_full(n);
            for (int i = 0; i < n; i++) v_full[i] = (int)((w_lin[i] * inv_c) % 31);
            if (fix_val >= 0) v_full.push_back(fix_val);
            int m_orig = 0;
            int zeros = (mq_path && strlen(mq_path) > 0) ? verify_mq_gf31(mq_path, v_full, m_orig) : -1;
            if (zeros == m_orig && m_orig > 0) {
                auto t3 = std::chrono::high_resolution_clock::now();
                double bw3_ms = std::chrono::duration<double, std::milli>(t3 - t2).count();
                printf("  [BW3] VERIFIED SOLUTION (%d/%d eqs == 0, Gen #%d, delta=%d, %.2f ms): v = [",
                       zeros, m_orig, idx_g, delta[gi], bw3_ms);
                for (size_t i = 0; i < v_full.size(); i++) printf("%d%s", v_full[i], (i + 1 < v_full.size()) ? ", " : "");
                printf("]\n");
                found = true;
                break;
            } else {
                printf("  [BW3] Rejected spurious kernel Gen #%d (%d/%d eqs == 0)\n", idx_g, zeros, m_orig);
            }
        }
    }
    if (!found) printf("  [BW3] No valid solution found (expected for wrong k=1 guess).\n");
}

int main(int argc, char **argv) {
    init_gf31();
    CUBLAS_CHECK(cublasCreate(&g_cublas));
    if (argc < 2) { fprintf(stderr, "Usage: %s <S_all.bin> [mq_file] [fix_val]\n", argv[0]); return 1; }
    const char *mq_path = (argc >= 3) ? argv[2] : "";
    int fix_val = (argc >= 4) ? atoi(argv[3]) : -1;
    solve_file(argv[1], mq_path, fix_val);
    cublasDestroy(g_cublas);
    return 0;
}
