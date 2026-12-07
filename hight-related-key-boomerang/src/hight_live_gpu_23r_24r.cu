/* Dual-GPU NVIDIA Grace Blackwell GB10 Streaming CUDA Evaluator + Multi-Threaded Staged 128-Bit Key-Recovery Solver
 * for Contiguous Whitened ISO/IEC 18033-3 HIGHT ([0, 23) and [0, 24)).
 *
 * Strict architectural isolation:
 *   - Solver section (top of file) has zero access to oracle-held master-key arrays.
 *   - Oracle section (bottom of file) stores the secret 16-byte vector exclusively in
 *     static/device-constant arrays and exposes only structure-range batch scanning and
 *     two-block test pair generation.
 */
#include <cuda_runtime.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    uint8_t p1[8], p2[8], p3[8], p4[8];
    uint8_t c1[8], c2[8], c3[8], c4[8];
} Quartet;

/* ============================================================================
 * PUBLIC HIGHT SPECIFICATION TABLES & PERMUTATION PRIMITIVES (HOST)
 * ============================================================================ */

static uint8_t g_f0[256], g_f1[256], g_inv_f0[256], g_delta[128];
static pthread_once_t g_init_once = PTHREAD_ONCE_INIT;

static inline uint8_t rol8_h(uint8_t x, int n) {
    return (uint8_t)((x << n) | (x >> (8 - n)));
}

static void init_public_tables(void) {
    for (int i = 0; i < 256; i++) {
        uint8_t v0 = rol8_h((uint8_t)i, 1) ^ rol8_h((uint8_t)i, 2) ^ rol8_h((uint8_t)i, 7);
        uint8_t v1 = rol8_h((uint8_t)i, 3) ^ rol8_h((uint8_t)i, 4) ^ rol8_h((uint8_t)i, 6);
        g_f0[i] = v0;
        g_f1[i] = v1;
        g_inv_f0[v0] = (uint8_t)i;
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) {
        g_delta[i] = d;
        d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6));
    }
}

static void public_key_schedule(const uint8_t mk[16], uint8_t sk[128]) {
    for (int i = 0; i < 8; i++) {
        for (int j = 0; j < 8; j++) {
            sk[16 * i + j] = (uint8_t)(mk[(j - i + 8) % 8] + g_delta[16 * i + j]);
            sk[16 * i + j + 8] = (uint8_t)(mk[(j - i + 8) % 8 + 8] + g_delta[16 * i + j + 8]);
        }
    }
}

static inline void whiten_h(uint8_t x[8], const uint8_t wk[4], int inv) {
    int s = inv ? -1 : 1;
    x[0] = (uint8_t)(x[0] + s * wk[0]);
    x[2] ^= wk[1];
    x[4] = (uint8_t)(x[4] + s * wk[2]);
    x[6] ^= wk[3];
}

static inline void round_step_h(uint8_t x[8], const uint8_t sk4[4], int r, int R, int inv) {
    uint8_t z;
    if (inv && r != R - 1) {
        z = x[0]; memmove(x, x + 1, 7); x[7] = z;
    }
    if (inv) {
        x[1] = (uint8_t)(x[1] - (g_f1[x[0]] ^ sk4[0]));
        x[5] = (uint8_t)(x[5] - (g_f1[x[4]] ^ sk4[2]));
    } else {
        x[1] = (uint8_t)(x[1] + (g_f1[x[0]] ^ sk4[0]));
        x[5] = (uint8_t)(x[5] + (g_f1[x[4]] ^ sk4[2]));
    }
    x[3] ^= (uint8_t)(g_f0[x[2]] + sk4[1]);
    x[7] ^= (uint8_t)(g_f0[x[6]] + sk4[3]);
    if (!inv && r != R - 1) {
        z = x[7]; memmove(x + 1, x, 7); x[0] = z;
    }
}

extern "C" void hight_public_eval(const uint8_t in_blk[8], uint8_t out_blk[8], const uint8_t mk[16], int R, int inv) {
    pthread_once(&g_init_once, init_public_tables);
    uint8_t sk[128];
    public_key_schedule(mk, sk);
    memcpy(out_blk, in_blk, 8);
    if (!inv) {
        whiten_h(out_blk, mk + 12, 0);
        for (int r = 0; r < R; r++) round_step_h(out_blk, sk + 4 * r, r, R, 0);
        whiten_h(out_blk, mk, 0);
    } else {
        whiten_h(out_blk, mk, 1);
        for (int r = R - 1; r >= 0; r--) round_step_h(out_blk, sk + 4 * r, r, R, 1);
        whiten_h(out_blk, mk + 12, 1);
    }
}

/* ============================================================================
 * MULTI-THREADED STAGED 128-BIT MASTER-KEY RECOVERY SOLVER (R = 23 & R = 24)
 * ============================================================================ */

typedef struct { uint64_t w[4]; } Mask256;

typedef struct {
    uint8_t m0, m7, m11, m12, m15;
    Mask256 m1_mask;
    Mask256 m8_mask;
} T1Task;

typedef struct {
    int tid, nt, np, R, ntasks;
    const uint8_t *pa;
    const int *is_k2;
    const uint8_t *dmk1, *dmk2;
    const uint8_t *vs4;
    const uint32_t (*m4_mask_s2)[256];
    const T1Task *tasks;
    const uint8_t (*f1_y3)[32];
    const uint8_t *ver_p, *ver_c;
    volatile int *found;
    uint8_t *found_mk;
    pthread_mutex_t *lock;
} T1Job;

static void build_t1_tables(
    uint8_t m0, uint8_t m12, const uint8_t *m4_list, int n4,
    const uint8_t *dmk1, uint8_t vu7_list[256][64], int vu7_cnt[256], uint32_t vx25_mask[512]
) {
    uint8_t sk12a = (uint8_t)(m12 + g_delta[12]), sk12b = (uint8_t)((m12 ^ dmk1[12]) + g_delta[12]);
    uint8_t sk17a = (uint8_t)(m0 + g_delta[17]), sk17b = (uint8_t)((m0 ^ dmk1[0]) + g_delta[17]);
    for (int z7 = 0; z7 < 256; z7++) {
        int c = 0;
        for (int u7 = 0; u7 < 256; u7++) {
            uint8_t x24a = (uint8_t)(z7 + (g_f1[u7] ^ sk12a)), x24b = (uint8_t)(z7 + (g_f1[u7] ^ sk12b));
            uint8_t dx = x24a ^ x24b;
            if ((dx == 0x10 || dx == 0x30) && (uint8_t)(g_f0[x24a] + sk17a) == (uint8_t)(g_f0[x24b] + sk17b)) {
                vu7_list[z7][c++] = (uint8_t)u7;
            }
        }
        vu7_cnt[z7] = c;
    }
    memset(vx25_mask, 0, 512 * sizeof(uint32_t));
    for (int i4 = 0; i4 < n4; i4++) {
        uint8_t sk21a = (uint8_t)(m4_list[i4] + g_delta[21]), sk21b = (uint8_t)((m4_list[i4] ^ dmk1[4]) + g_delta[21]);
        for (int x = 0; x < 256; x++) {
            uint8_t d = (uint8_t)(g_f0[x] + sk21a) ^ (uint8_t)(g_f0[x] + sk21b);
            if (d == 0x10) vx25_mask[x] |= (1U << i4);
            else if (d == 0x30) vx25_mask[256 + x] |= (1U << i4);
        }
    }
}

static void *t1_worker(void *arg) {
    T1Job *a = (T1Job *)arg;
    int np = a->np;
    int32_t *head16 = (int32_t *)malloc(65536 * sizeof(int32_t));
    int32_t *next16 = (int32_t *)malloc(65536 * sizeof(int32_t));
    uint32_t *touched_bk = (uint32_t *)malloc(65536 * sizeof(uint32_t));
    memset(head16, -1, 65536 * sizeof(int32_t));

    uint8_t vu7_list[256][64];
    int vu7_cnt[256];
    uint32_t vx25_mask[512];
    int prev_m0 = -1;

    uint8_t dlist[3][64];
    int dcnt[3];
    Mask256 Dmask[32];

    for (int ti = a->tid; ti < a->ntasks && !(*a->found); ti += a->nt) {
        const T1Task *tk = &a->tasks[ti];
        if ((int)tk->m0 != prev_m0) {
            build_t1_tables(tk->m0, tk->m12, a->vs4, 28, a->dmk1, vu7_list, vu7_cnt, vx25_mask);
            prev_m0 = (int)tk->m0;
        }
        uint8_t sk0 = (uint8_t)(tk->m0 + g_delta[0]);
        uint8_t sk12a = (uint8_t)(tk->m12 + g_delta[12]);
        uint8_t sk12b = (uint8_t)((tk->m12 ^ a->dmk1[12]) + g_delta[12]);
        uint8_t sk15 = (uint8_t)(tk->m15 + g_delta[15]);

        /* Populate sparse 16-bit bucket table ONLY for valid m1 in tk->m1_mask */
        int n_touched = 0;
        for (int w = 0; w < 4; w++) {
            uint64_t mm1 = tk->m1_mask.w[w];
            while (mm1) {
                int b = __builtin_ctzll(mm1);
                mm1 &= mm1 - 1;
                int m1 = (w << 6) | b;
                for (int m13 = 0; m13 < 256; m13++) {
                    int idx = (m13 << 8) | m1;
                    const uint8_t *v = a->f1_y3[idx];
                    uint32_t bk = ((uint32_t)(v[0] ^ v[1]) << 8) | (uint32_t)(v[0] ^ v[2]);
                    if (head16[bk] == -1) touched_bk[n_touched++] = bk;
                    next16[idx] = head16[bk];
                    head16[bk] = idx;
                }
            }
        }
        if (n_touched == 0) continue;

        for (int m14 = 0; m14 < 256 && !(*a->found); m14++) {
            uint8_t x4w[32], fx4w[32];
            for (int p = 0; p < np; p++) {
                x4w[p] = (uint8_t)(a->pa[8 * p + 4] + (uint8_t)(m14 ^ (a->is_k2[p] ? a->dmk2[14] : 0)));
                fx4w[p] = g_f1[x4w[p]];
            }
            for (int m2 = 0; m2 < 256 && !(*a->found); m2++) {
                int built_rest = 0;
                uint8_t sk2 = (uint8_t)(m2 + g_delta[2]);
                uint8_t y5[32], z7[32];
                for (int p = 0; p < np; p++) {
                    uint8_t m7p = (uint8_t)(tk->m7 ^ (a->is_k2[p] ? a->dmk2[7] : 0));
                    y5[p] = (uint8_t)(a->pa[8 * p + 5] + (fx4w[p] ^ sk2));
                    z7[p] = (uint8_t)((a->pa[8 * p + 6] ^ tk->m15) ^ (uint8_t)(g_f0[y5[p]] + m7p + g_delta[7]));
                    if (!vu7_cnt[z7[p]]) goto next_m2;
                }
                for (int p = 0; p < 3; p++) {
                    int cnt = vu7_cnt[z7[p]];
                    const uint8_t *ul = vu7_list[z7[p]];
                    uint8_t sk11p = (uint8_t)((uint8_t)(tk->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
                    for (int k = 0; k < cnt; k++) {
                        uint8_t z5 = g_inv_f0[(uint8_t)((ul[k] ^ y5[p]) - sk11p)];
                        dlist[p][k] = (uint8_t)(z5 - x4w[p]);
                    }
                    dcnt[p] = cnt;
                }
                memset(&Dmask[3], 0, sizeof(Mask256));
                {
                    int cnt3 = vu7_cnt[z7[3]];
                    const uint8_t *ul3 = vu7_list[z7[3]];
                    uint8_t sk11_3 = (uint8_t)((uint8_t)(tk->m11 ^ (a->is_k2[3] ? a->dmk2[11] : 0)) + g_delta[11]);
                    for (int k = 0; k < cnt3; k++) {
                        uint8_t d = (uint8_t)(g_inv_f0[(uint8_t)((ul3[k] ^ y5[3]) - sk11_3)] - x4w[3]);
                        Dmask[3].w[d >> 6] |= (UINT64_C(1) << (d & 63));
                    }
                }
                for (int k0 = 0; k0 < dcnt[0] && !(*a->found); k0++) {
                    uint8_t d0 = dlist[0][k0];
                    for (int k1 = 0; k1 < dcnt[1]; k1++) {
                        uint32_t hi = (uint32_t)(d0 ^ dlist[1][k1]) << 8;
                        for (int k2 = 0; k2 < dcnt[2]; k2++) {
                            int32_t idx = head16[hi | (uint32_t)(d0 ^ dlist[2][k2])];
                            while (idx >= 0) {
                                const uint8_t *v = a->f1_y3[idx];
                                uint8_t sk6 = (uint8_t)(d0 ^ v[0]);
                                uint8_t d3 = (uint8_t)(v[3] ^ sk6);
                                if ((Dmask[3].w[d3 >> 6] >> (d3 & 63)) & 1ULL) {
                                    if (!built_rest) {
                                        for (int p = 4; p < np; p++) {
                                            memset(&Dmask[p], 0, sizeof(Mask256));
                                            int cntp = vu7_cnt[z7[p]];
                                            const uint8_t *ulp = vu7_list[z7[p]];
                                            uint8_t sk11p = (uint8_t)((uint8_t)(tk->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
                                            for (int kp = 0; kp < cntp; kp++) {
                                                uint8_t dp = (uint8_t)(g_inv_f0[(uint8_t)((ulp[kp] ^ y5[p]) - sk11p)] - x4w[p]);
                                                Dmask[p].w[dp >> 6] |= (UINT64_C(1) << (dp & 63));
                                            }
                                        }
                                        built_rest = 1;
                                    }
                                    int all_ok = 1;
                                    for (int p = 4; p < np; p++) {
                                        uint8_t dp = (uint8_t)(v[p] ^ sk6);
                                        if (!((Dmask[p].w[dp >> 6] >> (dp & 63)) & 1ULL)) { all_ok = 0; break; }
                                    }
                                    if (all_ok) {
                                        uint8_t m13 = (uint8_t)(idx >> 8), m1 = (uint8_t)(idx & 255), m6 = (uint8_t)(sk6 - g_delta[6]);
                                        uint8_t sk1 = (uint8_t)(m1 + g_delta[1]);
                                        uint8_t y1[32], y3[32], x2w[32];
                                        for (int p = 0; p < np; p++) {
                                            const uint8_t *pa = a->pa + 8 * p;
                                            y1[p] = (uint8_t)(pa[1] + (g_f1[(uint8_t)(pa[0] + tk->m12)] ^ sk0));
                                            x2w[p] = pa[2] ^ m13;
                                            y3[p] = (uint8_t)(pa[3] ^ (uint8_t)(g_f0[x2w[p]] + sk1));
                                        }
                                        uint32_t m4_tbl[32][256];
                                        for (int p = 0; p < np; p++) {
                                            uint8_t sk11p = (uint8_t)((uint8_t)(tk->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
                                            uint8_t sk16p = (uint8_t)((uint8_t)(tk->m7 ^ (a->is_k2[p] ? a->dmk2[7] : 0)) + g_delta[16]);
                                            uint8_t z5 = (uint8_t)(x4w[p] + (g_f1[y3[p]] ^ sk6));
                                            uint8_t u7 = (uint8_t)(y5[p] ^ (uint8_t)(g_f0[z5] + sk11p));
                                            uint8_t x24a = (uint8_t)(z7[p] + (g_f1[u7] ^ sk12a));
                                            uint8_t x24b = (uint8_t)(z7[p] + (g_f1[u7] ^ sk12b));
                                            const uint32_t *vp = vx25_mask + (((x24a ^ x24b) == 0x30) ? 256 : 0);
                                            for (int q = 0; q < 256; q++) {
                                                uint8_t u5 = (uint8_t)(y3[p] + q);
                                                uint8_t w7 = (uint8_t)(z5 ^ (uint8_t)(g_f0[u5] + sk15));
                                                m4_tbl[p][q] = vp[(uint8_t)(u7 + (g_f1[w7] ^ sk16p))];
                                            }
                                        }
                                        for (int m5 = 0; m5 < 256 && !(*a->found); m5++) {
                                            uint8_t sk5 = (uint8_t)(m5 + g_delta[5]), fz[32];
                                            for (int p = 0; p < np; p++) fz[p] = g_f1[x2w[p] ^ (uint8_t)(g_f0[y1[p]] + sk5)];
                                            for (int m10 = 0; m10 < 256 && !(*a->found); m10++) {
                                                uint8_t sk10a = (uint8_t)(m10 + g_delta[10]);
                                                uint8_t sk10b = (uint8_t)((uint8_t)(m10 ^ a->dmk2[10]) + g_delta[10]);
                                                uint32_t acc = m4_tbl[0][(a->is_k2[0] ? sk10b : sk10a) ^ fz[0]] &
                                                               m4_tbl[1][(a->is_k2[1] ? sk10b : sk10a) ^ fz[1]];
                                                if (!acc) continue;
                                                for (int p = 2; p < np; p++) {
                                                    acc &= m4_tbl[p][(a->is_k2[p] ? sk10b : sk10a) ^ fz[p]];
                                                    if (!acc) goto next_m10;
                                                }
                                                for (int m3 = 0; m3 < 256 && !(*a->found); m3++) {
                                                    uint32_t cm4 = acc & a->m4_mask_s2[m3][tk->m15];
                                                    while (cm4 && !(*a->found)) {
                                                        int i4 = __builtin_ctz(cm4);
                                                        cm4 &= cm4 - 1U;
                                                        uint8_t m4 = a->vs4[i4];
                                                        for (int w8 = 0; w8 < 4 && !(*a->found); w8++) {
                                                            uint64_t mm8 = tk->m8_mask.w[w8];
                                                            while (mm8 && !(*a->found)) {
                                                                int b8 = __builtin_ctzll(mm8);
                                                                mm8 &= mm8 - 1;
                                                                uint8_t m8 = (uint8_t)((w8 << 6) | b8);
                                                                for (int m9 = 0; m9 < 256; m9++) {
                                                                    uint8_t cand[16] = {
                                                                        tk->m0, m1, (uint8_t)m2, (uint8_t)m3,
                                                                        m4, (uint8_t)m5, m6, tk->m7,
                                                                        m8, (uint8_t)m9, (uint8_t)m10, tk->m11,
                                                                        tk->m12, m13, (uint8_t)m14, tk->m15
                                                                    };
                                                                    uint8_t out_c[8];
                                                                    hight_public_eval(a->ver_p, out_c, cand, a->R, 0);
                                                                    if (memcmp(out_c, a->ver_c, 8) == 0) {
                                                                        hight_public_eval(a->ver_p + 8, out_c, cand, a->R, 0);
                                                                        if (memcmp(out_c, a->ver_c + 8, 8) == 0) {
                                                                            pthread_mutex_lock(a->lock);
                                                                            if (!(*a->found)) {
                                                                                memcpy(a->found_mk, cand, 16);
                                                                                *a->found = 1;
                                                                            }
                                                                            pthread_mutex_unlock(a->lock);
                                                                            free(touched_bk); free(next16); free(head16);
                                                                            return NULL;
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                                next_m10:;
                                            }
                                        }
                                    }
                                }
                                idx = next16[idx];
                            }
                        }
                    }
                }
                next_m2:;
            }
        }
        for (int z = 0; z < n_touched; z++) head16[touched_bk[z]] = -1;
    }
    free(touched_bk);
    free(next16);
    free(head16);
    return NULL;
}

typedef struct {
    int tid, nt, np, n_valid_m15;
    uint8_t m12;
    const uint8_t *m0_opts;
    const uint8_t *valid_m15_list;
    const uint8_t *ca;
    const int *is_k1;
    const uint8_t *dmk1;
    const Mask256 (*ok7)[256];
    int32_t *tmap;
    T1Task *tasks;
    int *ntasks;
    pthread_mutex_t *lock;
} Step3R24Job;

static void add_task_entry(
    int o0, uint8_t m0, uint8_t m1, uint8_t m7, int m8, uint8_t m11, uint8_t m12, uint8_t m15,
    int32_t *tmap, T1Task *tasks, int *ntasks
) {
    int key = (o0 << 24) | ((int)m7 << 16) | ((int)m11 << 8) | (int)m15;
    int tidx = tmap[key];
    if (tidx < 0) {
        if (*ntasks >= 262144) return;
        tidx = (*ntasks)++;
        tmap[key] = tidx;
        memset(&tasks[tidx], 0, sizeof(T1Task));
        tasks[tidx].m0 = m0;
        tasks[tidx].m7 = m7;
        tasks[tidx].m11 = m11;
        tasks[tidx].m12 = m12;
        tasks[tidx].m15 = m15;
    }
    tasks[tidx].m1_mask.w[m1 >> 6] |= (UINT64_C(1) << (m1 & 63));
    if (m8 < 0) {
        tasks[tidx].m8_mask.w[0] = ~UINT64_C(0);
        tasks[tidx].m8_mask.w[1] = ~UINT64_C(0);
        tasks[tidx].m8_mask.w[2] = ~UINT64_C(0);
        tasks[tidx].m8_mask.w[3] = ~UINT64_C(0);
    } else {
        tasks[tidx].m8_mask.w[m8 >> 6] |= (UINT64_C(1) << (m8 & 63));
    }
}

static void *step3_r24_worker(void *arg) {
    Step3R24Job *a = (Step3R24Job *)arg;
    int np = a->np;
    for (int idx15 = a->tid; idx15 < a->n_valid_m15; idx15 += a->nt) {
        uint8_t m15 = a->valid_m15_list[idx15];
        uint8_t s92 = (uint8_t)(m15 + g_delta[92]);
        for (int o0 = 0; o0 < 2; o0++) {
            uint8_t m0 = a->m0_opts[o0];
            uint8_t x1_23[32];
            for (int p = 0; p < np; p++) {
                uint8_t x0_24 = (uint8_t)(a->ca[8 * p] - (uint8_t)(m0 ^ (a->is_k1[p] ? a->dmk1[0] : 0)));
                x1_23[p] = (uint8_t)(a->ca[8 * p + 1] - (g_f1[x0_24] ^ s92));
            }
            for (int m1 = 0; m1 < 256; m1++) {
                uint8_t x2_24[32], f0_x2[32], u_by_m8[256][32];
                for (int p = 0; p < np; p++) {
                    x2_24[p] = a->ca[8 * p + 2] ^ (uint8_t)m1;
                    f0_x2[p] = g_f0[x2_24[p]];
                }
                for (int m8 = 0; m8 < 256; m8++) {
                    uint8_t s93 = (uint8_t)(m8 + g_delta[93]);
                    for (int p = 0; p < np; p++) u_by_m8[m8][p] = (uint8_t)(a->ca[8 * p + 3] ^ (uint8_t)(f0_x2[p] + s93));
                }
                for (int m11 = 0; m11 < 256; m11++) {
                    uint8_t s88 = (uint8_t)(m11 + g_delta[88]), fx1_22[32];
                    for (int p = 0; p < np; p++) {
                        fx1_22[p] = g_f1[(uint8_t)(x2_24[p] - (g_f1[x1_23[p]] ^ s88))];
                    }
                    for (int m8 = 0; m8 < 256; m8++) {
                        const uint8_t *up = u_by_m8[m8];
                        uint64_t w0 = a->ok7[up[0]][fx1_22[0]].w[0] & a->ok7[up[1]][fx1_22[1]].w[0] & a->ok7[up[2]][fx1_22[2]].w[0];
                        uint64_t w1 = a->ok7[up[0]][fx1_22[0]].w[1] & a->ok7[up[1]][fx1_22[1]].w[1] & a->ok7[up[2]][fx1_22[2]].w[1];
                        uint64_t w2 = a->ok7[up[0]][fx1_22[0]].w[2] & a->ok7[up[1]][fx1_22[1]].w[2] & a->ok7[up[2]][fx1_22[2]].w[2];
                        uint64_t w3 = a->ok7[up[0]][fx1_22[0]].w[3] & a->ok7[up[1]][fx1_22[1]].w[3] & a->ok7[up[2]][fx1_22[2]].w[3];
                        if ((w0 | w1 | w2 | w3) == 0ULL) continue;
                        for (int p = 3; p < np; p++) {
                            const Mask256 *mk = &a->ok7[up[p]][fx1_22[p]];
                            w0 &= mk->w[0]; w1 &= mk->w[1]; w2 &= mk->w[2]; w3 &= mk->w[3];
                            if ((w0 | w1 | w2 | w3) == 0ULL) goto next_m8_r24;
                        }
                        {
                            uint64_t ww[4] = {w0, w1, w2, w3};
                            pthread_mutex_lock(a->lock);
                            for (int q = 0; q < 4; q++) {
                                uint64_t mm = ww[q];
                                while (mm) {
                                    int b = __builtin_ctzll(mm);
                                    mm &= mm - 1;
                                    uint8_t m7 = (uint8_t)((q << 6) | b);
                                    add_task_entry(o0, m0, (uint8_t)m1, m7, m8, (uint8_t)m11, a->m12, m15, a->tmap, a->tasks, a->ntasks);
                                }
                            }
                            pthread_mutex_unlock(a->lock);
                        }
                        next_m8_r24:;
                    }
                }
            }
        }
    }
    return NULL;
}

extern "C" int solve_full128_from_quartets(
    int R, const Quartet *qbuf, int nq, int threads,
    const uint8_t dmk1[16], const uint8_t dmk2[16],
    const uint8_t vs0[4], const uint8_t vs4[28], const uint8_t vs12[64],
    const uint8_t *vs3, int n_vs3, const uint8_t *vs7, int n_vs7,
    const uint8_t ver_p[16], const uint8_t ver_c[16],
    uint8_t out_mk[16], int *out_right_q, int *out_tasks_run
) {
    (void)vs3; (void)n_vs3;
    pthread_once(&g_init_once, init_public_tables);
    *out_right_q = 0;
    *out_tasks_run = 0;
    if (nq < 14) return 0;

    /* Step 1: Isolate exact right quartets + (m12, m0 mod 128) via 16-bit r=0 check */
    int best_cnt = 0, best_i12 = -1, best_i0 = -1;
    int rq_idx[64];
    for (int i12 = 0; i12 < 64; i12++) {
        uint8_t m12 = vs12[i12];
        int par = (m12 & 0x10) ? 1 : 0;
        for (int i0 = 0; i0 < 2; i0++) {
            uint8_t m0 = vs0[i0];
            uint8_t s0a = (uint8_t)(m0 + g_delta[0]), s0b = (uint8_t)((m0 ^ dmk1[0]) + g_delta[0]);
            int cnt = 0;
            for (int q = 0; q < nq; q++) {
                const Quartet *qt = &qbuf[q];
                uint8_t d0 = (uint8_t)(qt->p2[0] - qt->p1[0] + (par ? -0x10 : 0x10));
                uint8_t d1 = (uint8_t)(qt->p4[0] - qt->p3[0] + (par ? -0x10 : 0x10));
                uint8_t a0 = (uint8_t)(qt->p1[0] + m12), a1 = (uint8_t)(qt->p3[0] + m12);
                if ((uint8_t)(qt->p1[1] + (g_f1[a0] ^ s0a) - (g_f1[(uint8_t)(a0 + d0)] ^ s0b)) == qt->p2[1] &&
                    (uint8_t)(qt->p3[1] + (g_f1[a1] ^ s0a) - (g_f1[(uint8_t)(a1 + d1)] ^ s0b)) == qt->p4[1]) {
                    cnt++;
                }
            }
            if (cnt > best_cnt) {
                best_cnt = cnt;
                best_i12 = i12;
                best_i0 = i0;
            }
        }
    }
    if (best_cnt < 14) return 0;

    uint8_t m12 = vs12[best_i12];
    int par = (m12 & 0x10) ? 1 : 0;
    uint8_t m0_base = vs0[best_i0];
    uint8_t s0a = (uint8_t)(m0_base + g_delta[0]), s0b = (uint8_t)((m0_base ^ dmk1[0]) + g_delta[0]);
    int nrq = 0;
    for (int q = 0; q < nq && nrq < 16; q++) {
        const Quartet *qt = &qbuf[q];
        uint8_t d0 = (uint8_t)(qt->p2[0] - qt->p1[0] + (par ? -0x10 : 0x10));
        uint8_t d1 = (uint8_t)(qt->p4[0] - qt->p3[0] + (par ? -0x10 : 0x10));
        uint8_t a0 = (uint8_t)(qt->p1[0] + m12), a1 = (uint8_t)(qt->p3[0] + m12);
        if ((uint8_t)(qt->p1[1] + (g_f1[a0] ^ s0a) - (g_f1[(uint8_t)(a0 + d0)] ^ s0b)) == qt->p2[1] &&
            (uint8_t)(qt->p3[1] + (g_f1[a1] ^ s0a) - (g_f1[(uint8_t)(a1 + d1)] ^ s0b)) == qt->p4[1]) {
            rq_idx[nrq++] = q;
        }
    }
    *out_right_q = nrq;
    int np = 2 * nrq;
    uint8_t pa[32 * 8], pb[32 * 8], ca[32 * 8], cb[32 * 8];
    int is_k1[32], is_k2[32];
    for (int i = 0; i < nrq; i++) {
        const Quartet *qt = &qbuf[rq_idx[i]];
        memcpy(pa + 8 * i, qt->p1, 8); memcpy(pb + 8 * i, qt->p2, 8);
        memcpy(ca + 8 * i, qt->c1, 8); memcpy(cb + 8 * i, qt->c3, 8);
        is_k1[i] = 0; is_k2[i] = 0;
        memcpy(pa + 8 * (nrq + i), qt->p3, 8); memcpy(pb + 8 * (nrq + i), qt->p4, 8);
        memcpy(ca + 8 * (nrq + i), qt->c2, 8); memcpy(cb + 8 * (nrq + i), qt->c4, 8);
        is_k1[nrq + i] = 1; is_k2[nrq + i] = 1;
    }

    /* Step 2: Top r=1 check for (m3, m15) -> 28-bit m4_mask_s2[m3][m15] */
    uint32_t (*m4_mask_s2)[256] = (uint32_t (*)[256])calloc(256, 256 * sizeof(uint32_t));
    uint8_t valid_m15_list[256];
    int n_valid_m15 = 0;
    for (int m15 = 0; m15 < 256; m15++) {
        int any = 0;
        for (int m3 = 0; m3 < 256; m3++) {
            uint8_t bp[32];
            for (int p = 0; p < np; p++) {
                bp[p] = (uint8_t)(pa[8 * p + 7] ^ (uint8_t)(g_f0[pa[8 * p + 6] ^ m15] + (uint8_t)(m3 ^ (is_k2[p] ? dmk2[3] : 0)) + g_delta[3]));
            }
            uint32_t mm4 = 0;
            for (int i4 = 0; i4 < 28; i4++) {
                uint8_t m4 = vs4[i4], s4a = (uint8_t)(m4 + g_delta[4]), s4b = (uint8_t)((m4 ^ dmk1[4]) + g_delta[4]);
                int ok = 1;
                for (int p = 0; p < np; p++) {
                    uint8_t a0 = (uint8_t)(pa[8 * p] + m12);
                    uint8_t a0p = (uint8_t)(a0 + (g_f1[bp[p]] ^ s4a) - (g_f1[bp[p]] ^ s4b));
                    if ((uint8_t)(a0p - (m12 ^ dmk1[12])) != pb[8 * p]) { ok = 0; break; }
                }
                if (ok) mm4 |= (1U << i4);
            }
            m4_mask_s2[m3][m15] = mm4;
            if (mm4) any = 1;
        }
        if (any) valid_m15_list[n_valid_m15++] = (uint8_t)m15;
    }
    if (n_valid_m15 == 0) { free(m4_mask_s2); return 0; }

    /* Step 3: Precompute 256-bit ok7[u][f] over valid vs7 for dX_1(21) == 0x20 */
    Mask256 (*ok7)[256] = (Mask256 (*)[256])calloc(256, 256 * sizeof(Mask256));
    uint8_t target_dx21 = dmk2[7]; /* 0x20 */
    for (int i7 = 0; i7 < n_vs7; i7++) {
        uint8_t m7 = vs7[i7];
        uint8_t s84a = (uint8_t)(m7 + g_delta[84]), s84b = (uint8_t)((m7 ^ dmk2[7]) + g_delta[84]);
        for (int u = 0; u < 256; u++) {
            for (int f = 0; f < 256; f++) {
                if (((uint8_t)(u - (f ^ s84a)) ^ (uint8_t)(u - (f ^ s84b))) == target_dx21) {
                    ok7[u][f].w[m7 >> 6] |= (UINT64_C(1) << (m7 & 63));
                }
            }
        }
    }

    int32_t *tmap = (int32_t *)malloc((2 * 256 * 256 * 256) * sizeof(int32_t));
    memset(tmap, -1, (2 * 256 * 256 * 256) * sizeof(int32_t));
    T1Task *tasks = (T1Task *)calloc(262144, sizeof(T1Task));
    int ntasks = 0;
    uint8_t m0_opts[2] = {m0_base, (uint8_t)(m0_base ^ 0x80)};

    if (R == 23) {
        for (int o0 = 0; o0 < 2; o0++) {
            uint8_t m0 = m0_opts[o0], x0_23[32];
            for (int p = 0; p < np; p++) x0_23[p] = (uint8_t)(ca[8 * p] - (uint8_t)(m0 ^ (is_k1[p] ? dmk1[0] : 0)));
            for (int m11 = 0; m11 < 256; m11++) {
                uint8_t s88 = (uint8_t)(m11 + g_delta[88]), fx1_22[32];
                for (int p = 0; p < np; p++) fx1_22[p] = g_f1[(uint8_t)(ca[8 * p + 1] - (g_f1[x0_23[p]] ^ s88))];
                for (int m1 = 0; m1 < 256; m1++) {
                    uint8_t u0 = ca[2] ^ (uint8_t)m1, u1 = ca[10] ^ (uint8_t)m1, u2 = ca[18] ^ (uint8_t)m1;
                    uint64_t w0 = ok7[u0][fx1_22[0]].w[0] & ok7[u1][fx1_22[1]].w[0] & ok7[u2][fx1_22[2]].w[0];
                    uint64_t w1 = ok7[u0][fx1_22[0]].w[1] & ok7[u1][fx1_22[1]].w[1] & ok7[u2][fx1_22[2]].w[1];
                    uint64_t w2 = ok7[u0][fx1_22[0]].w[2] & ok7[u1][fx1_22[1]].w[2] & ok7[u2][fx1_22[2]].w[2];
                    uint64_t w3 = ok7[u0][fx1_22[0]].w[3] & ok7[u1][fx1_22[1]].w[3] & ok7[u2][fx1_22[2]].w[3];
                    if ((w0 | w1 | w2 | w3) == 0ULL) continue;
                    for (int p = 3; p < np; p++) {
                        const Mask256 *mk = &ok7[ca[8 * p + 2] ^ (uint8_t)m1][fx1_22[p]];
                        w0 &= mk->w[0]; w1 &= mk->w[1]; w2 &= mk->w[2]; w3 &= mk->w[3];
                        if ((w0 | w1 | w2 | w3) == 0ULL) goto next_m1_r23;
                    }
                    {
                        uint64_t ww[4] = {w0, w1, w2, w3};
                        for (int q = 0; q < 4; q++) {
                            uint64_t mm = ww[q];
                            while (mm) {
                                int b = __builtin_ctzll(mm);
                                mm &= mm - 1;
                                uint8_t m7 = (uint8_t)((q << 6) | b);
                                for (int idx15 = 0; idx15 < n_valid_m15; idx15++) {
                                    add_task_entry(o0, m0, (uint8_t)m1, m7, -1, (uint8_t)m11, m12, valid_m15_list[idx15], tmap, tasks, &ntasks);
                                }
                            }
                        }
                    }
                    next_m1_r23:;
                }
            }
        }
    } else {
        pthread_mutex_t s3_lock = PTHREAD_MUTEX_INITIALIZER;
        pthread_t *s3_ts = (pthread_t *)calloc((size_t)threads, sizeof(pthread_t));
        Step3R24Job *s3_jobs = (Step3R24Job *)calloc((size_t)threads, sizeof(Step3R24Job));
        for (int t = 0; t < threads; t++) {
            s3_jobs[t] = (Step3R24Job){
                t, threads, np, n_valid_m15, m12, m0_opts, valid_m15_list,
                ca, is_k1, dmk1, ok7, tmap, tasks, &ntasks, &s3_lock
            };
            pthread_create(&s3_ts[t], NULL, step3_r24_worker, &s3_jobs[t]);
        }
        for (int t = 0; t < threads; t++) pthread_join(s3_ts[t], NULL);
        free(s3_ts);
        free(s3_jobs);
    }

    free(ok7);
    free(tmap);
    *out_tasks_run = ntasks;
    if (ntasks == 0) { free(m4_mask_s2); free(tasks); return 0; }

    /* Step 4: Precompute f1_y3[65536][np] and run 20 persistent worker threads */
    uint8_t (*f1_y3)[32] = (uint8_t (*)[32])malloc(65536 * 32);
    for (int m13 = 0; m13 < 256; m13++) {
        for (int m1 = 0; m1 < 256; m1++) {
            int idx = (m13 << 8) | m1;
            uint8_t sk1 = (uint8_t)(m1 + g_delta[1]);
            for (int p = 0; p < np; p++) {
                f1_y3[idx][p] = g_f1[(uint8_t)(pa[8 * p + 3] ^ (uint8_t)(g_f0[pa[8 * p + 2] ^ m13] + sk1))];
            }
        }
    }

    volatile int solved = 0;
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    pthread_t *ts = (pthread_t *)calloc((size_t)threads, sizeof(pthread_t));
    T1Job *jobs = (T1Job *)calloc((size_t)threads, sizeof(T1Job));
    for (int t = 0; t < threads; t++) {
        jobs[t] = (T1Job){
            t, threads, np, R, ntasks, pa, is_k2, dmk1, dmk2, vs4,
            m4_mask_s2, tasks, f1_y3, ver_p, ver_c, &solved, out_mk, &lock
        };
        pthread_create(&ts[t], NULL, t1_worker, &jobs[t]);
    }
    for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
    free(ts);
    free(jobs);
    free(f1_y3);
    free(m4_mask_s2);
    free(tasks);
    return solved;
}

/* ============================================================================
 * ISOLATED BLACK-BOX GPU ORACLE SECTION (DEVICE CONSTANT MEMORY)
 * ============================================================================ */

__constant__ uint8_t c_f0[256];
__constant__ uint8_t c_f1[256];
__constant__ uint8_t c_secret_wk0[4][4];
__constant__ uint8_t c_secret_wk1[4][4];
__constant__ uint8_t c_secret_sk[4][128];
static uint8_t h_secret_mk0[16];
static int g_gpu_tables_ready = 0;

__device__ __forceinline__ uint64_t splitmix64_d(uint64_t z) {
    z += 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

template<int R>
__device__ __forceinline__ void gpu_enc_t(
    uint8_t &x0, uint8_t &x1, uint8_t &x2, uint8_t &x3,
    uint8_t &x4, uint8_t &x5, uint8_t &x6, uint8_t &x7,
    int kid, const uint8_t s_f0[256], const uint8_t s_f1[256], const uint8_t s_sk[4][128]
) {
    x0 = (uint8_t)(x0 + c_secret_wk0[kid][0]);
    x2 ^= c_secret_wk0[kid][1];
    x4 = (uint8_t)(x4 + c_secret_wk0[kid][2]);
    x6 ^= c_secret_wk0[kid][3];
    const uint8_t *sk = s_sk[kid];
    #pragma unroll 4
    for (int r = 0; r < R; r++) {
        x1 = (uint8_t)(x1 + (s_f1[x0] ^ sk[4 * r]));
        x3 ^= (uint8_t)(s_f0[x2] + sk[4 * r + 1]);
        x5 = (uint8_t)(x5 + (s_f1[x4] ^ sk[4 * r + 2]));
        x7 ^= (uint8_t)(s_f0[x6] + sk[4 * r + 3]);
        if (r != R - 1) {
            uint8_t z = x7;
            x7 = x6; x6 = x5; x5 = x4; x4 = x3;
            x3 = x2; x2 = x1; x1 = x0; x0 = z;
        }
    }
    x0 = (uint8_t)(x0 + c_secret_wk1[kid][0]);
    x2 ^= c_secret_wk1[kid][1];
    x4 = (uint8_t)(x4 + c_secret_wk1[kid][2]);
    x6 ^= c_secret_wk1[kid][3];
}

template<int R>
__device__ __forceinline__ void gpu_dec_t(
    uint8_t &x0, uint8_t &x1, uint8_t &x2, uint8_t &x3,
    uint8_t &x4, uint8_t &x5, uint8_t &x6, uint8_t &x7,
    int kid, const uint8_t s_f0[256], const uint8_t s_f1[256], const uint8_t s_sk[4][128]
) {
    x0 = (uint8_t)(x0 - c_secret_wk1[kid][0]);
    x2 ^= c_secret_wk1[kid][1];
    x4 = (uint8_t)(x4 - c_secret_wk1[kid][2]);
    x6 ^= c_secret_wk1[kid][3];
    const uint8_t *sk = s_sk[kid];
    #pragma unroll 4
    for (int r = R - 1; r >= 0; r--) {
        if (r != R - 1) {
            uint8_t z = x0;
            x0 = x1; x1 = x2; x2 = x3; x3 = x4;
            x4 = x5; x5 = x6; x6 = x7; x7 = z;
        }
        x1 = (uint8_t)(x1 - (s_f1[x0] ^ sk[4 * r]));
        x3 ^= (uint8_t)(s_f0[x2] + sk[4 * r + 1]);
        x5 = (uint8_t)(x5 - (s_f1[x4] ^ sk[4 * r + 2]));
        x7 ^= (uint8_t)(s_f0[x6] + sk[4 * r + 3]);
    }
    x0 = (uint8_t)(x0 - c_secret_wk0[kid][0]);
    x2 ^= c_secret_wk0[kid][1];
    x4 = (uint8_t)(x4 - c_secret_wk0[kid][2]);
    x6 ^= c_secret_wk0[kid][3];
}

#define HT_SLOTS 131072U
#define HT_MASK  (HT_SLOTS - 1U)

template<int R>
__global__ __launch_bounds__(256, 4) void scan_structures_kernel_t(
    uint8_t dmk3, uint64_t start_struct, uint64_t num_structs, uint64_t seed,
    uint32_t *g_ht_pool, Quartet *d_qbuf, int *d_nq, int max_q
) {
    __shared__ uint8_t s_f0[256];
    __shared__ uint8_t s_f1[256];
    __shared__ uint8_t s_sk[4][128];

    int tid = threadIdx.x;
    for (int idx = tid; idx < 256; idx += blockDim.x) {
        s_f0[idx] = c_f0[idx];
        s_f1[idx] = c_f1[idx];
    }
    for (int idx = tid; idx < 512; idx += blockDim.x) {
        ((uint8_t *)s_sk)[idx] = ((const uint8_t *)c_secret_sk)[idx];
    }
    /* Compact 4-byte slot (512 KB per block): bit 31 = valid, bits 30..16 = 15-bit fp, bits 15..0 = idx i */
    uint32_t *ht = g_ht_pool + (size_t)blockIdx.x * HT_SLOTS;
    for (uint32_t s = tid; s < HT_SLOTS; s += blockDim.x) ht[s] = 0U;
    __syncthreads();

    for (uint64_t idx_s = blockIdx.x; idx_s < num_structs; idx_s += gridDim.x) {
        if (*((volatile int *)d_nq) >= max_q) break;
        uint64_t base = splitmix64_d(seed ^ (start_struct + idx_s));
        uint8_t b2 = (uint8_t)base, b3 = (uint8_t)(base >> 8), b4 = (uint8_t)(base >> 16);
        uint8_t b5 = (uint8_t)(base >> 24), b6 = (uint8_t)(base >> 32), b7 = (uint8_t)(base >> 40);

        for (int i = tid; i < 65536; i += blockDim.x) {
            uint8_t x0 = (uint8_t)(i & 255), x1 = (uint8_t)(i >> 8), x2 = b2, x3 = b3, x4 = b4, x5 = b5, x6 = b6, x7 = b7;
            gpu_enc_t<R>(x0, x1, x2, x3, x4, x5, x6, x7, 0, s_f0, s_f1, s_sk);
            x6 ^= dmk3;
            gpu_dec_t<R>(x0, x1, x2, x3, x4, x5, x6, x7, 2, s_f0, s_f1, s_sk);
            uint64_t tag48 = ((uint64_t)x2) | ((uint64_t)x3 << 8) | ((uint64_t)x4 << 16) |
                             ((uint64_t)x5 << 24) | ((uint64_t)x6 << 32) | ((uint64_t)x7 << 40);
            uint64_t h = tag48 * 0x9e3779b97f4a7c15ULL;
            uint32_t slot = (uint32_t)(h >> 47) & HT_MASK;
            uint32_t fp15 = (uint32_t)((h >> 32) & 0x7fffU);
            uint32_t entry = 0x80000000U | (fp15 << 16) | (uint32_t)i;
            while (atomicCAS(&ht[slot], 0U, entry) != 0U) {
                slot = (slot + 1U) & HT_MASK;
            }
        }
        __syncthreads();

        for (int j = tid; j < 65536; j += blockDim.x) {
            uint8_t c2_0 = (uint8_t)(j & 255), c2_1 = (uint8_t)(j >> 8), c2_2 = b2, c2_3 = b3, c2_4 = b4, c2_5 = b5, c2_6 = b6, c2_7 = b7;
            gpu_enc_t<R>(c2_0, c2_1, c2_2, c2_3, c2_4, c2_5, c2_6, c2_7, 1, s_f0, s_f1, s_sk);
            uint8_t p4_0 = c2_0, p4_1 = c2_1, p4_2 = c2_2, p4_3 = c2_3, p4_4 = c2_4, p4_5 = c2_5, p4_6 = c2_6 ^ dmk3, p4_7 = c2_7;
            gpu_dec_t<R>(p4_0, p4_1, p4_2, p4_3, p4_4, p4_5, p4_6, p4_7, 3, s_f0, s_f1, s_sk);

            uint64_t tag48 = ((uint64_t)p4_2) | ((uint64_t)p4_3 << 8) | ((uint64_t)p4_4 << 16) |
                             ((uint64_t)p4_5 << 24) | ((uint64_t)p4_6 << 32) | ((uint64_t)p4_7 << 40);
            uint64_t h = tag48 * 0x9e3779b97f4a7c15ULL;
            uint32_t slot = (uint32_t)(h >> 47) & HT_MASK;
            uint32_t fp15 = (uint32_t)((h >> 32) & 0x7fffU);
            while (1) {
                uint32_t v = ht[slot];
                if (v == 0U) break;
                if (((v >> 16) & 0x7fffU) == fp15) {
                    int i = (int)(v & 0xffffU);
                    uint8_t x0 = (uint8_t)(i & 255), x1 = (uint8_t)(i >> 8), x2 = b2, x3 = b3, x4 = b4, x5 = b5, x6 = b6, x7 = b7;
                    gpu_enc_t<R>(x0, x1, x2, x3, x4, x5, x6, x7, 0, s_f0, s_f1, s_sk);
                    uint8_t c1_0=x0, c1_1=x1, c1_2=x2, c1_3=x3, c1_4=x4, c1_5=x5, c1_6=x6, c1_7=x7;
                    x6 ^= dmk3;
                    gpu_dec_t<R>(x0, x1, x2, x3, x4, x5, x6, x7, 2, s_f0, s_f1, s_sk);
                    if (x2 == p4_2 && x3 == p4_3 && x4 == p4_4 && x5 == p4_5 && x6 == p4_6 && x7 == p4_7) {
                        int pos = atomicAdd(d_nq, 1);
                        if (pos < max_q) {
                            Quartet q;
                            q.p1[0]=(uint8_t)(i&255); q.p1[1]=(uint8_t)(i>>8); q.p1[2]=b2; q.p1[3]=b3; q.p1[4]=b4; q.p1[5]=b5; q.p1[6]=b6; q.p1[7]=b7;
                            q.p2[0]=(uint8_t)(j&255); q.p2[1]=(uint8_t)(j>>8); q.p2[2]=b2; q.p2[3]=b3; q.p2[4]=b4; q.p2[5]=b5; q.p2[6]=b6; q.p2[7]=b7;
                            q.p3[0]=x0; q.p3[1]=x1; q.p3[2]=x2; q.p3[3]=x3; q.p3[4]=x4; q.p3[5]=x5; q.p3[6]=x6; q.p3[7]=x7;
                            q.p4[0]=p4_0; q.p4[1]=p4_1; q.p4[2]=p4_2; q.p4[3]=p4_3; q.p4[4]=p4_4; q.p4[5]=p4_5; q.p4[6]=p4_6; q.p4[7]=p4_7;
                            q.c1[0]=c1_0; q.c1[1]=c1_1; q.c1[2]=c1_2; q.c1[3]=c1_3; q.c1[4]=c1_4; q.c1[5]=c1_5; q.c1[6]=c1_6; q.c1[7]=c1_7;
                            q.c3[0]=c1_0; q.c3[1]=c1_1; q.c3[2]=c1_2; q.c3[3]=c1_3; q.c3[4]=c1_4; q.c3[5]=c1_5; q.c3[6]=c1_6^dmk3; q.c3[7]=c1_7;
                            q.c2[0]=c2_0; q.c2[1]=c2_1; q.c2[2]=c2_2; q.c2[3]=c2_3; q.c2[4]=c2_4; q.c2[5]=c2_5; q.c2[6]=c2_6; q.c2[7]=c2_7;
                            q.c4[0]=c2_0; q.c4[1]=c2_1; q.c4[2]=c2_2; q.c4[3]=c2_3; q.c4[4]=c2_4; q.c4[5]=c2_5; q.c4[6]=c2_6^dmk3; q.c4[7]=c2_7;
                            d_qbuf[pos] = q;
                        }
                    }
                }
                slot = (slot + 1U) & HT_MASK;
            }
        }
        __syncthreads();
        for (uint32_t s = tid; s < HT_SLOTS; s += blockDim.x) ht[s] = 0U;
        __syncthreads();
    }
}

extern "C" int oracle_init_secret_key(const uint8_t mk0[16], const uint8_t dmk1[16], const uint8_t dmk2[16]) {
    pthread_once(&g_init_once, init_public_tables);
    if (!g_gpu_tables_ready) {
        cudaMemcpyToSymbol(c_f0, g_f0, 256);
        cudaMemcpyToSymbol(c_f1, g_f1, 256);
        g_gpu_tables_ready = 1;
    }
    memcpy(h_secret_mk0, mk0, 16);
    uint8_t wk0[4][4], wk1[4][4], sk[4][128], km[4][16];
    for (int j = 0; j < 16; j++) {
        km[0][j] = mk0[j];
        km[1][j] = mk0[j] ^ dmk1[j];
        km[2][j] = mk0[j] ^ dmk2[j];
        km[3][j] = km[1][j] ^ dmk2[j];
    }
    for (int k = 0; k < 4; k++) {
        memcpy(wk0[k], km[k] + 12, 4);
        memcpy(wk1[k], km[k], 4);
        public_key_schedule(km[k], sk[k]);
    }
    cudaMemcpyToSymbol(c_secret_wk0, wk0, sizeof(wk0));
    cudaMemcpyToSymbol(c_secret_wk1, wk1, sizeof(wk1));
    cudaMemcpyToSymbol(c_secret_sk, sk, sizeof(sk));
    return (int)cudaGetLastError();
}

extern "C" void oracle_get_test_pairs(int R, uint64_t seed, uint8_t out_p[16], uint8_t out_c[16]) {
    uint64_t s = seed ^ 0x5555aaaa12345678ULL;
    for (int i = 0; i < 16; i++) {
        s += 0x9e3779b97f4a7c15ULL;
        uint64_t z = (s ^ (s >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        out_p[i] = (uint8_t)((z ^ (z >> 31)) & 255);
    }
    hight_public_eval(out_p, out_c, h_secret_mk0, R, 0);
    hight_public_eval(out_p + 8, out_c + 8, h_secret_mk0, R, 0);
}

extern "C" int oracle_gpu_scan_range(
    int R, uint8_t dmk3, uint64_t start_struct, uint64_t num_structs, uint64_t seed,
    int num_blocks, Quartet *out_qbuf, int max_q, uint64_t *out_evals, size_t *out_ht_bytes
) {
    size_t ht_bytes = (size_t)num_blocks * HT_SLOTS * sizeof(uint32_t);
    *out_ht_bytes = ht_bytes;
    uint32_t *d_ht = NULL;
    Quartet *d_qbuf = NULL;
    int *d_nq = NULL;
    if (cudaMalloc(&d_ht, ht_bytes) != cudaSuccess) return -1;
    if (cudaMalloc(&d_qbuf, (size_t)max_q * sizeof(Quartet)) != cudaSuccess) { cudaFree(d_ht); return -2; }
    if (cudaMalloc(&d_nq, sizeof(int)) != cudaSuccess) { cudaFree(d_ht); cudaFree(d_qbuf); return -3; }
    cudaMemset(d_nq, 0, sizeof(int));

    if (R == 22) {
        scan_structures_kernel_t<22><<<num_blocks, 256>>>(dmk3, start_struct, num_structs, seed, d_ht, d_qbuf, d_nq, max_q);
    } else if (R == 23) {
        scan_structures_kernel_t<23><<<num_blocks, 256>>>(dmk3, start_struct, num_structs, seed, d_ht, d_qbuf, d_nq, max_q);
    } else {
        scan_structures_kernel_t<24><<<num_blocks, 256>>>(dmk3, start_struct, num_structs, seed, d_ht, d_qbuf, d_nq, max_q);
    }
    if (cudaGetLastError() != cudaSuccess || cudaDeviceSynchronize() != cudaSuccess) {
        cudaFree(d_ht); cudaFree(d_qbuf); cudaFree(d_nq);
        return -4;
    }

    int nq = 0;
    cudaMemcpy(&nq, d_nq, sizeof(int), cudaMemcpyDeviceToHost);
    if (nq > max_q) nq = max_q;
    if (nq > 0) cudaMemcpy(out_qbuf, d_qbuf, (size_t)nq * sizeof(Quartet), cudaMemcpyDeviceToHost);
    *out_evals = num_structs * 65536ULL * 4ULL;

    cudaFree(d_ht);
    cudaFree(d_qbuf);
    cudaFree(d_nq);
    return nq;
}
