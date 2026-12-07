/* Live < 5.0 MB Streaming Black-Box Evaluation & 128-Bit Master-Key Recovery
 * for Contiguous Whitened ISO/IEC 18033-3 HIGHT ([0, 16) and [0, 20)).
 *
 * All internal byte arrays follow ascending specification indexing:
 *   state X[0..7], master parameter vector MK[0..15].
 *
 * Strict architectural isolation:
 *   1. The ISOLATED BLACK-BOX SOLVER MODULE (top section) accepts ONLY opaque function
 *      pointers oracle_enc(p, out_c, key_id) and oracle_dec(c, out_p, key_id),
 *      public difference vectors (dmk1, dmk2), and weak-key valid_sets.
 *   2. The BLACK-BOX ORACLE MODULE (bottom section, strictly out of lexical scope
 *      for the solver) owns the secret master-key vector MK[0..15] and its expanded
 *      subkeys SK[0..127] for key_id in {0, 1, 2, 3}.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#include <sys/resource.h>
#include <arm_neon.h>

/* ============================================================================
 * PUBLIC CIPHER PRIMITIVES (used only by candidate verifier & oracle)
 * ============================================================================ */

static uint8_t g_f0[256], g_f1[256], g_inv_f0[256], g_delta[128];
static pthread_once_t g_init_once = PTHREAD_ONCE_INIT;
static volatile int g_tables_ready = 0;

static inline uint8_t rol8(uint8_t x, int n) {
    return (uint8_t)((x << n) | (x >> (8 - n)));
}

static void init_public_tables(void) {
    for (int i = 0; i < 256; i++) {
        g_f0[i] = rol8((uint8_t)i, 1) ^ rol8((uint8_t)i, 2) ^ rol8((uint8_t)i, 7);
        g_f1[i] = rol8((uint8_t)i, 3) ^ rol8((uint8_t)i, 4) ^ rol8((uint8_t)i, 6);
        g_inv_f0[g_f0[i]] = (uint8_t)i;
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) {
        g_delta[i] = d;
        d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6));
    }
    g_tables_ready = 1;
}

static inline void ensure_tables_ready(void) {
    if (__builtin_expect(!g_tables_ready, 0)) {
        pthread_once(&g_init_once, init_public_tables);
    }
}

static void public_key_schedule(const uint8_t *mk, uint8_t *sk) {
    for (int i = 0; i < 8; i++) {
        for (int j = 0; j < 8; j++) {
            sk[16 * i + j] = (uint8_t)(mk[(j - i + 8) % 8] + g_delta[16 * i + j]);
            sk[16 * i + j + 8] = (uint8_t)(mk[(j - i + 8) % 8 + 8] + g_delta[16 * i + j + 8]);
        }
    }
}

static inline void round_step_r(uint8_t *x, const uint8_t *sr, int r, int R, int inv) {
    uint64_t v;
    memcpy(&v, x, 8);
    if (inv && r != R - 1) v = (v >> 8) | (v << 56);
    uint8_t a[8];
    memcpy(a, &v, 8);
    if (inv) {
        a[1] = (uint8_t)(a[1] - (g_f1[a[0]] ^ sr[0]));
        a[5] = (uint8_t)(a[5] - (g_f1[a[4]] ^ sr[2]));
    } else {
        a[1] = (uint8_t)(a[1] + (g_f1[a[0]] ^ sr[0]));
        a[5] = (uint8_t)(a[5] + (g_f1[a[4]] ^ sr[2]));
    }
    a[3] ^= (uint8_t)(g_f0[a[2]] + sr[1]);
    a[7] ^= (uint8_t)(g_f0[a[6]] + sr[3]);
    memcpy(&v, a, 8);
    if (!inv && r != R - 1) v = (v << 8) | (v >> 56);
    memcpy(x, &v, 8);
}

static inline void whiten_r(uint8_t *x, const uint8_t *wk, int inv) {
    int sign = inv ? -1 : 1;
    x[0] = (uint8_t)(x[0] + sign * wk[0]);
    x[2] ^= wk[1];
    x[4] = (uint8_t)(x[4] + sign * wk[2]);
    x[6] ^= wk[3];
}

void hight_encrypt_r(const uint8_t *p, uint8_t *out_c, const uint8_t *mk, const uint8_t *sk, int R) {
    ensure_tables_ready();
    uint8_t x0 = (uint8_t)(p[0] + mk[12]), x1 = p[1], x2 = p[2] ^ mk[13], x3 = p[3];
    uint8_t x4 = (uint8_t)(p[4] + mk[14]), x5 = p[5], x6 = p[6] ^ mk[15], x7 = p[7];
    for (int r = 0; r < R - 1; r++) {
        const uint8_t *sr = sk + 4 * r;
        uint8_t nx1 = (uint8_t)(x1 + (g_f1[x0] ^ sr[0]));
        uint8_t nx3 = x3 ^ (uint8_t)(g_f0[x2] + sr[1]);
        uint8_t nx5 = (uint8_t)(x5 + (g_f1[x4] ^ sr[2]));
        uint8_t nx7 = x7 ^ (uint8_t)(g_f0[x6] + sr[3]);
        x7 = x6; x6 = nx5; x5 = x4; x4 = nx3; x3 = x2; x2 = nx1; x1 = x0; x0 = nx7;
    }
    if (R > 0) {
        const uint8_t *sr = sk + 4 * (R - 1);
        x1 = (uint8_t)(x1 + (g_f1[x0] ^ sr[0]));
        x3 ^= (uint8_t)(g_f0[x2] + sr[1]);
        x5 = (uint8_t)(x5 + (g_f1[x4] ^ sr[2]));
        x7 ^= (uint8_t)(g_f0[x6] + sr[3]);
    }
    out_c[0] = (uint8_t)(x0 + mk[0]); out_c[1] = x1; out_c[2] = x2 ^ mk[1]; out_c[3] = x3;
    out_c[4] = (uint8_t)(x4 + mk[2]); out_c[5] = x5; out_c[6] = x6 ^ mk[3]; out_c[7] = x7;
}

void hight_decrypt_r(const uint8_t *c, uint8_t *out_p, const uint8_t *mk, const uint8_t *sk, int R) {
    ensure_tables_ready();
    uint8_t x0 = (uint8_t)(c[0] - mk[0]), x1 = c[1], x2 = c[2] ^ mk[1], x3 = c[3];
    uint8_t x4 = (uint8_t)(c[4] - mk[2]), x5 = c[5], x6 = c[6] ^ mk[3], x7 = c[7];
    if (R > 0) {
        const uint8_t *sr = sk + 4 * (R - 1);
        x1 = (uint8_t)(x1 - (g_f1[x0] ^ sr[0]));
        x3 ^= (uint8_t)(g_f0[x2] + sr[1]);
        x5 = (uint8_t)(x5 - (g_f1[x4] ^ sr[2]));
        x7 ^= (uint8_t)(g_f0[x6] + sr[3]);
    }
    for (int r = R - 2; r >= 0; r--) {
        const uint8_t *sr = sk + 4 * r;
        uint8_t px0 = x1, px1 = x2, px2 = x3, px3 = x4, px4 = x5, px5 = x6, px6 = x7, px7 = x0;
        x0 = px0;
        x1 = (uint8_t)(px1 - (g_f1[px0] ^ sr[0]));
        x2 = px2;
        x3 = px3 ^ (uint8_t)(g_f0[px2] + sr[1]);
        x4 = px4;
        x5 = (uint8_t)(px5 - (g_f1[px4] ^ sr[2]));
        x6 = px6;
        x7 = px7 ^ (uint8_t)(g_f0[px6] + sr[3]);
    }
    out_p[0] = (uint8_t)(x0 - mk[12]); out_p[1] = x1; out_p[2] = x2 ^ mk[13]; out_p[3] = x3;
    out_p[4] = (uint8_t)(x4 - mk[14]); out_p[5] = x5; out_p[6] = x6 ^ mk[15]; out_p[7] = x7;
}

/* ============================================================================
 * ISOLATED BLACK-BOX SOLVER MODULE (Receives ONLY oracle function pointers)
 * ============================================================================ */

typedef void (*OracleEncFn)(const uint8_t p[8], uint8_t out_c[8], int key_id);
typedef void (*OracleDecFn)(const uint8_t c[8], uint8_t out_p[8], int key_id);

typedef struct {
    int R;
    int threads;
    int num_groups;
    int threads_per_group;
    int k_shifts;
    int target_quartets;
    int quartets_collected;
    uint64_t structs_processed;
    uint64_t hash_buffer_bytes;
    uint64_t oracle_enc_calls[4];
    uint64_t oracle_dec_calls[4];
    double collect_seconds;
    double solve_seconds;
    double total_seconds;
    int solved;
    int candidate_tuples_checked;
    uint64_t peak_rss_bytes;
} LiveSolveStats;

void oracle_reset_counts(void);
void oracle_get_counts(uint64_t out_enc[4], uint64_t out_dec[4]);

static inline uint64_t pack64(const uint8_t *b) {
    uint64_t v;
    memcpy(&v, b, 8);
    return v;
}

static inline void unpack64(uint64_t v, uint8_t *b) {
    memcpy(b, &v, 8);
}

static uint64_t splitmix64_solver(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static inline uint64_t mix48(uint64_t v) {
    uint64_t x = (v >> 16) * UINT64_C(0x9e3779b97f4a7c15);
    return x ^ (x >> 29);
}

typedef struct {
    uint8_t p1[8], p2[8], p3[8], p4[8];
    uint8_t c1[8], c2[8], c3[8], c4[8];
} Quartet;

typedef struct {
    int gid;
    int nt;
    int K;
    int n_items;
    int n_shards;
    int shard_slots;
    uint64_t *p4;
    uint32_t *ht;
    uint8_t shift_masks[8][8];
    OracleEncFn enc_fn;
    OracleDecFn dec_fn;
    uint64_t max_structs;
    int target_q;
    uint64_t seed;
    Quartet *qbuf;
    int *nq;
    uint64_t *global_structs;
    int local_stop;
    pthread_mutex_t *qlock;
    pthread_mutex_t bmtx;
    pthread_cond_t bcond;
    int bcnt;
    int bgen;
} StreamGroup;

static void group_barrier(StreamGroup *g) {
    pthread_mutex_lock(&g->bmtx);
    int gen = g->bgen;
    if (++g->bcnt == g->nt) {
        g->bcnt = 0;
        g->bgen++;
        pthread_cond_broadcast(&g->bcond);
    } else {
        while (g->bgen == gen) pthread_cond_wait(&g->bcond, &g->bmtx);
    }
    pthread_mutex_unlock(&g->bmtx);
}

static void *stream_group_worker(void *arg) {
    void **pk = (void **)arg;
    StreamGroup *g = (StreamGroup *)pk[0];
    int tid = (int)(intptr_t)pk[1];
    uint64_t lseed = g->seed ^ (UINT64_C(0xd1b54a32d192ed03) * (uint64_t)(g->gid + 1));

    while (1) {
        if (tid == 0) {
            pthread_mutex_lock(g->qlock);
            g->local_stop = (*g->nq >= g->target_q || *g->global_structs >= g->max_structs) ? 1 : 0;
            pthread_mutex_unlock(g->qlock);
        }
        group_barrier(g);
        if (g->local_stop) break;

        uint64_t bv = splitmix64_solver(&lseed);
        uint8_t base[8];
        unpack64(bv, base);
        uint64_t base48 = bv >> 16;

        /* Phase A: Query K1 on structure B, shift into K3, decrypt P4 into staging buffer */
        for (uint32_t x = (uint32_t)tid; x < 65536; x += (uint32_t)g->nt) {
            uint8_t p2[8], c2[8], c4[8], p4[8];
            memcpy(p2, base, 8);
            p2[0] = (uint8_t)(x & 255);
            p2[1] = (uint8_t)(x >> 8);
            g->enc_fn(p2, c2, 1);
            for (int k = 0; k < g->K; k++) {
                for (int j = 0; j < 8; j++) c4[j] = c2[j] ^ g->shift_masks[k][j];
                g->dec_fn(c4, p4, 3);
                g->p4[(size_t)k * 65536 + x] = pack64(p4);
            }
        }
        group_barrier(g);

        /* Build sharded open-addressed index table (zero cross-thread atomics) */
        for (int sh_id = tid; sh_id < g->n_shards; sh_id += g->nt) {
            uint32_t *sh = g->ht + (size_t)sh_id * g->shard_slots;
            memset(sh, 0, (size_t)g->shard_slots * sizeof(uint32_t));
            int inserted = 0;
            int sh_shift = (g->n_shards == 8) ? 3 : 4;
            for (uint32_t i = 0; i < (uint32_t)g->n_items; i++) {
                uint64_t h = mix48(g->p4[i]);
                if ((int)(h & (uint64_t)(g->n_shards - 1)) == sh_id) {
                    if (inserted >= g->shard_slots - 1) continue;
                    uint32_t tag = (uint32_t)((h >> 19) & 0x1fffU);
                    if (!tag) tag = 1;
                    uint32_t slot = (uint32_t)((h >> sh_shift) % (uint32_t)g->shard_slots);
                    while (sh[slot]) {
                        slot++;
                        if (slot == (uint32_t)g->shard_slots) slot = 0;
                    }
                    sh[slot] = (tag << 19) | i;
                    inserted++;
                }
            }
        }
        group_barrier(g);

        /* Phase B: Query K0 on structure B, shift into K2, decrypt P3, probe P3[2..7] == P4[2..7] */
        int sh_shift = (g->n_shards == 8) ? 3 : 4;
        for (uint32_t x = (uint32_t)tid; x < 65536; x += (uint32_t)g->nt) {
            uint8_t p1[8], c1[8], c3[8], p3[8];
            memcpy(p1, base, 8);
            p1[0] = (uint8_t)(x & 255);
            p1[1] = (uint8_t)(x >> 8);
            g->enc_fn(p1, c1, 0);
            for (int k = 0; k < g->K; k++) {
                for (int j = 0; j < 8; j++) c3[j] = c1[j] ^ g->shift_masks[k][j];
                g->dec_fn(c3, p3, 2);
                uint64_t v = pack64(p3);
                if ((v >> 16) == base48 && memcmp(p3, p1, 8) == 0) continue;
                uint64_t h = mix48(v);
                uint32_t tag = (uint32_t)((h >> 19) & 0x1fffU);
                if (!tag) tag = 1;
                uint32_t *sh = g->ht + (size_t)(h & (uint64_t)(g->n_shards - 1)) * g->shard_slots;
                uint32_t slot = (uint32_t)((h >> sh_shift) % (uint32_t)g->shard_slots);
                while (sh[slot]) {
                    uint32_t e = sh[slot];
                    if ((e >> 19) == tag) {
                        uint32_t item = e & 0x7ffffU;
                        if ((g->p4[item] >> 16) == (v >> 16)) {
                            uint8_t p4[8], c4[8], c2[8], p2[8], p2_chk[8];
                            unpack64(g->p4[item], p4);
                            int k2 = (int)(item / 65536U);
                            uint32_t x2 = item % 65536U;
                            memcpy(p2, base, 8);
                            p2[0] = (uint8_t)(x2 & 255);
                            p2[1] = (uint8_t)(x2 >> 8);
                            g->enc_fn(p4, c4, 3);
                            for (int j = 0; j < 8; j++) c2[j] = c4[j] ^ g->shift_masks[k2][j];
                            g->dec_fn(c2, p2_chk, 1);
                            if (memcmp(p2_chk, p2, 8) == 0) {
                                pthread_mutex_lock(g->qlock);
                                if (*g->nq < 64) {
                                    Quartet *q = &g->qbuf[(*g->nq)++];
                                    memcpy(q->p1, p1, 8); memcpy(q->p2, p2, 8);
                                    memcpy(q->p3, p3, 8); memcpy(q->p4, p4, 8);
                                    memcpy(q->c1, c1, 8); memcpy(q->c2, c2, 8);
                                    memcpy(q->c3, c3, 8); memcpy(q->c4, c4, 8);
                                }
                                pthread_mutex_unlock(g->qlock);
                            }
                        }
                    }
                    slot++;
                    if (slot == (uint32_t)g->shard_slots) slot = 0;
                }
            }
        }
        if (tid == 0) {
            pthread_mutex_lock(g->qlock);
            (*g->global_structs)++;
            pthread_mutex_unlock(g->qlock);
        }
        /* All threads re-sync at top of loop where tid==0 computes g->local_stop safely before group_barrier */
    }
    return NULL;
}

static size_t run_streaming_collect(
    int R, int threads, int target_q, uint64_t max_structs, uint64_t seed,
    OracleEncFn enc_fn, OracleDecFn dec_fn,
    Quartet *qbuf, int *io_nq, uint64_t *io_structs,
    int *out_ng, int *out_nt_per_g, int *out_k
) {
    int K, ng, nt_per, n_shards, shard_slots;
    uint8_t masks[8][8];
    memset(masks, 0, sizeof(masks));

    if (R == 16) {
        K = 5;
        ng = 1;
        nt_per = (threads > 28) ? 28 : threads;
        n_shards = 16;
        shard_slots = 32768; /* 5*65536*8 (2.5MB) + 524288*4 (2.0MB) = 4.500 MB */
        const uint8_t dc5[5] = {0xa8, 0xb8, 0x98, 0x88, 0x68};
        for (int k = 0; k < K; k++) { masks[k][5] = dc5[k]; masks[k][6] = 0xa8; }
    } else {
        K = 3;
        ng = (threads >= 24) ? 2 : 1;
        nt_per = (ng == 2) ? 14 : threads;
        n_shards = 8;
        shard_slots = 30720; /* per group: 3*65536*8 (1.50MB) + 8*30720*4 (0.9375MB) = 2.4375 MB; x2 = 4.875 MB */
        const uint8_t dc7[3] = {0x01, 0x03, 0x07};
        for (int k = 0; k < K; k++) { masks[k][6] = 0x01; masks[k][7] = dc7[k]; }
    }

    size_t bytes_per_g = (size_t)K * 65536U * 8U + (size_t)n_shards * (size_t)shard_slots * 4U;
    size_t total_ram = (size_t)ng * bytes_per_g;
    if (total_ram > 5U * 1024U * 1024U) {
        fprintf(stderr, "Buffer exceeded 5.0 MB limit: %zu\n", total_ram);
        return 0;
    }

    pthread_mutex_t qlock = PTHREAD_MUTEX_INITIALIZER;
    StreamGroup *gs = calloc((size_t)ng, sizeof(StreamGroup));
    pthread_t *ts = calloc((size_t)(ng * nt_per), sizeof(pthread_t));
    void *packs[64][2];

    for (int i = 0; i < ng; i++) {
        gs[i] = (StreamGroup){
            .gid = i, .nt = nt_per, .K = K, .n_items = K * 65536,
            .n_shards = n_shards, .shard_slots = shard_slots,
            .p4 = calloc((size_t)(K * 65536), sizeof(uint64_t)),
            .ht = calloc((size_t)(n_shards * shard_slots), sizeof(uint32_t)),
            .enc_fn = enc_fn, .dec_fn = dec_fn,
            .max_structs = max_structs, .target_q = target_q,
            .seed = seed, .qbuf = qbuf, .nq = io_nq,
            .global_structs = io_structs, .local_stop = 0,
            .qlock = &qlock, .bmtx = PTHREAD_MUTEX_INITIALIZER, .bcond = PTHREAD_COND_INITIALIZER,
            .bcnt = 0, .bgen = 0
        };
        memcpy(gs[i].shift_masks, masks, sizeof(masks));
    }

    for (int i = 0; i < ng; i++) {
        for (int t = 0; t < nt_per; t++) {
            int id = i * nt_per + t;
            packs[id][0] = &gs[i];
            packs[id][1] = (void *)(intptr_t)t;
            pthread_create(&ts[id], NULL, stream_group_worker, packs[id]);
        }
    }
    for (int id = 0; id < ng * nt_per; id++) pthread_join(ts[id], NULL);

    for (int i = 0; i < ng; i++) { free(gs[i].p4); free(gs[i].ht); }
    free(gs);
    free(ts);
    *out_ng = ng;
    *out_nt_per_g = nt_per;
    *out_k = K;
    return total_ram;
}

static void unpack_quartet_pairs(const Quartet *qs, const int *indices, int nq,
                                 uint8_t *pa, uint8_t *pb, uint8_t *ca, uint8_t *cb,
                                 int *is_k1, int *is_k2) {
    int p = 0;
    for (int i = 0; i < nq; i++) {
        const Quartet *q = &qs[indices[i]];
        memcpy(pa + 8 * p, q->p1, 8); memcpy(pb + 8 * p, q->p2, 8);
        memcpy(ca + 8 * p, q->c1, 8); memcpy(cb + 8 * p, q->c3, 8);
        is_k2[p] = 0; is_k1[p] = 0; p++;
    }
    for (int i = 0; i < nq; i++) {
        const Quartet *q = &qs[indices[i]];
        memcpy(pa + 8 * p, q->p3, 8); memcpy(pb + 8 * p, q->p4, 8);
        memcpy(ca + 8 * p, q->c2, 8); memcpy(cb + 8 * p, q->c4, 8);
        is_k2[p] = 1; is_k1[p] = 1; p++;
    }
}

/* Shared helper for Stage-T1a/b precomputation tables (vu7_list and vx25_mask) */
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

/* ============================================================================
 * STAGED INNER/OUTER SOLVER: R = 20 [0, 20) WITH SUBSET PRE-RANKING
 * ============================================================================ */

typedef struct { uint64_t w[4]; } Mask256;

typedef struct { uint8_t m0, m3, m7, m8, m11, m12, m15; int n4; uint8_t m4[28]; } OuterCand20;
typedef struct { uint8_t m0, m7, m11, m12, m15; int n_c; int c_idx[64]; } T1Task20;

typedef struct {
    int tid, nt, np;
    const uint8_t *pa, *ca, *cb;
    const int *is_k1, *is_k2;
    const uint8_t *dmk1, *dmk2;
    const uint8_t *vs4;
    const OuterCand20 *cands;
    const T1Task20 *task;
    const uint8_t (*f1_y3)[32];
    uint8_t vu7_list[256][64];
    int vu7_cnt[256];
    uint32_t vx25_mask[512];
    const uint8_t *ver_p, *ver_c;
    volatile int *found;
    uint8_t *found_mk;
    pthread_mutex_t *lock;
} T1Job20;

static void *t1_worker_r20(void *arg) {
    T1Job20 *a = (T1Job20 *)arg;
    int np = a->np;
    const T1Task20 *tk = a->task;
    uint8_t sk0 = (uint8_t)(tk->m0 + g_delta[0]);
    uint8_t sk12a = (uint8_t)(tk->m12 + g_delta[12]);
    uint8_t sk12b = (uint8_t)((tk->m12 ^ a->dmk1[12]) + g_delta[12]);
    uint8_t sk15 = (uint8_t)(tk->m15 + g_delta[15]);

    Mask256 T[32][256];
    for (int m14 = a->tid; m14 < 256 && !(*a->found); m14 += a->nt) {
        uint8_t x4w[32], fx4w[32];
        for (int p = 0; p < np; p++) {
            x4w[p] = (uint8_t)(a->pa[8 * p + 4] + m14);
            fx4w[p] = g_f1[x4w[p]];
        }
        for (int m2 = 0; m2 < 256 && !(*a->found); m2++) {
            uint8_t sk2 = (uint8_t)(m2 + g_delta[2]);
            uint8_t y5[32], z7[32];
            for (int p = 0; p < np; p++) {
                uint8_t m7p = (uint8_t)(tk->m7 ^ (a->is_k2[p] ? a->dmk2[7] : 0));
                y5[p] = (uint8_t)(a->pa[8 * p + 5] + (fx4w[p] ^ sk2));
                z7[p] = (uint8_t)((a->pa[8 * p + 6] ^ tk->m15) ^ (uint8_t)(g_f0[y5[p]] + m7p + g_delta[7]));
            }
            for (int p = 0; p < 4; p++) {
                memset(T[p], 0, sizeof(T[p]));
                int cnt = a->vu7_cnt[z7[p]];
                if (!cnt) goto next_m2;
                const uint8_t *ul = a->vu7_list[z7[p]];
                uint8_t sk11p = (uint8_t)((uint8_t)(tk->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
                for (int k = 0; k < cnt; k++) {
                    uint8_t z5 = g_inv_f0[(uint8_t)((ul[k] ^ y5[p]) - sk11p)];
                    uint8_t diff = (uint8_t)(z5 - x4w[p]);
                    for (int v = 0; v < 256; v++) {
                        uint8_t sk6 = (uint8_t)(v ^ diff);
                        T[p][v].w[sk6 >> 6] |= (UINT64_C(1) << (sk6 & 63));
                    }
                }
            }
            int built_rest = 0;
            for (int idx = 0; idx < 65536 && !(*a->found); idx++) {
                const uint8_t *v = a->f1_y3[idx];
                uint64x2_t a0 = vandq_u64(vld1q_u64(&T[0][v[0]].w[0]), vld1q_u64(&T[1][v[1]].w[0]));
                uint64x2_t a1 = vandq_u64(vld1q_u64(&T[0][v[0]].w[2]), vld1q_u64(&T[1][v[1]].w[2]));
                a0 = vandq_u64(a0, vld1q_u64(&T[2][v[2]].w[0]));
                a1 = vandq_u64(a1, vld1q_u64(&T[2][v[2]].w[2]));
                if (vmaxvq_u32((uint32x4_t)vorrq_u64(a0, a1)) == 0) continue;
                a0 = vandq_u64(a0, vld1q_u64(&T[3][v[3]].w[0]));
                a1 = vandq_u64(a1, vld1q_u64(&T[3][v[3]].w[2]));
                if (vmaxvq_u32((uint32x4_t)vorrq_u64(a0, a1)) == 0) continue;

                if (!built_rest) {
                    for (int p = 4; p < np; p++) {
                        memset(T[p], 0, sizeof(T[p]));
                        int cnt = a->vu7_cnt[z7[p]];
                        if (!cnt) goto next_m2;
                        const uint8_t *ul = a->vu7_list[z7[p]];
                        uint8_t sk11p = (uint8_t)((uint8_t)(tk->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
                        for (int k = 0; k < cnt; k++) {
                            uint8_t z5 = g_inv_f0[(uint8_t)((ul[k] ^ y5[p]) - sk11p)];
                            uint8_t diff = (uint8_t)(z5 - x4w[p]);
                            for (int vv = 0; vv < 256; vv++) {
                                uint8_t sk6 = (uint8_t)(vv ^ diff);
                                T[p][vv].w[sk6 >> 6] |= (UINT64_C(1) << (sk6 & 63));
                            }
                        }
                    }
                    built_rest = 1;
                }
                for (int p = 4; p < np; p++) {
                    a0 = vandq_u64(a0, vld1q_u64(&T[p][v[p]].w[0]));
                    a1 = vandq_u64(a1, vld1q_u64(&T[p][v[p]].w[2]));
                    if (vmaxvq_u32((uint32x4_t)vorrq_u64(a0, a1)) == 0) goto next_idx;
                }
                {
                    uint64_t rr[4] = {
                        vgetq_lane_u64(a0, 0), vgetq_lane_u64(a0, 1),
                        vgetq_lane_u64(a1, 0), vgetq_lane_u64(a1, 1)
                    };
                    uint8_t m13 = (uint8_t)(idx >> 8), m1 = (uint8_t)(idx & 255);
                    uint8_t sk1 = (uint8_t)(m1 + g_delta[1]);
                    uint8_t y1[32], y3[32], x2w[32];
                    for (int p = 0; p < np; p++) {
                        const uint8_t *pa = a->pa + 8 * p;
                        y1[p] = (uint8_t)(pa[1] + (g_f1[(uint8_t)(pa[0] + tk->m12)] ^ sk0));
                        x2w[p] = pa[2] ^ m13;
                        y3[p] = (uint8_t)(pa[3] ^ (uint8_t)(g_f0[x2w[p]] + sk1));
                    }
                    for (int w = 0; w < 4 && !(*a->found); w++) {
                        uint64_t m = rr[w];
                        while (m && !(*a->found)) {
                            int b = __builtin_ctzll(m);
                            m &= m - 1;
                            uint8_t sk6 = (uint8_t)((w << 6) | b), m6 = (uint8_t)(sk6 - g_delta[6]);
                            uint32_t m4_tbl[32][256];
                            for (int p = 0; p < np; p++) {
                                uint8_t sk11p = (uint8_t)((uint8_t)(tk->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
                                uint8_t sk16p = (uint8_t)((uint8_t)(tk->m7 ^ (a->is_k2[p] ? a->dmk2[7] : 0)) + g_delta[16]);
                                uint8_t z5 = (uint8_t)(x4w[p] + (g_f1[y3[p]] ^ sk6));
                                uint8_t u7 = (uint8_t)(y5[p] ^ (uint8_t)(g_f0[z5] + sk11p));
                                uint8_t x24a = (uint8_t)(z7[p] + (g_f1[u7] ^ sk12a));
                                uint8_t x24b = (uint8_t)(z7[p] + (g_f1[u7] ^ sk12b));
                                const uint32_t *vp = a->vx25_mask + (((x24a ^ x24b) == 0x30) ? 256 : 0);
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
                                    uint8_t sk10 = (uint8_t)(m10 + g_delta[10]);
                                    uint32_t acc = m4_tbl[0][sk10 ^ fz[0]] & m4_tbl[1][sk10 ^ fz[1]];
                                    if (!acc) continue;
                                    for (int p = 2; p < np; p++) {
                                        acc &= m4_tbl[p][sk10 ^ fz[p]];
                                        if (!acc) goto next_m10;
                                    }
                                    for (int ci = 0; ci < tk->n_c && !(*a->found); ci++) {
                                        const OuterCand20 *oc = &a->cands[tk->c_idx[ci]];
                                        for (int i4 = 0; i4 < oc->n4 && !(*a->found); i4++) {
                                            int vs4_i = -1;
                                            for (int z = 0; z < 28; z++) if (a->vs4[z] == oc->m4[i4]) { vs4_i = z; break; }
                                            if (vs4_i < 0 || !((acc >> vs4_i) & 1U)) continue;
                                            uint8_t cand[16], k1c[16], k2c[16], k3c[16];
                                            uint8_t sk0c[128], sk1c[128], sk2c[128], sk3c[128];
                                            cand[0] = oc->m0; cand[1] = m1; cand[2] = (uint8_t)m2; cand[3] = oc->m3;
                                            cand[4] = oc->m4[i4]; cand[5] = (uint8_t)m5; cand[6] = m6; cand[7] = oc->m7;
                                            cand[8] = oc->m8; cand[9] = 0; cand[10] = (uint8_t)m10; cand[11] = oc->m11;
                                            cand[12] = oc->m12; cand[13] = m13; cand[14] = (uint8_t)m14; cand[15] = oc->m15;
                                            for (int j = 0; j < 16; j++) {
                                                k1c[j] = cand[j] ^ a->dmk1[j];
                                                k2c[j] = cand[j] ^ a->dmk2[j];
                                                k3c[j] = k1c[j] ^ a->dmk2[j];
                                            }
                                            public_key_schedule(cand, sk0c);
                                            public_key_schedule(k1c, sk1c);
                                            public_key_schedule(k2c, sk2c);
                                            public_key_schedule(k3c, sk3c);
                                            int min_ok15 = (np >= 14) ? (np - 4) : ((np >= 10) ? (np - 2) : np);
                                            int ok15_cnt = 0;
                                            for (int p = 0; p < np; p++) {
                                                uint8_t xa[8], xb[8];
                                                memcpy(xa, a->ca + 8 * p, 8);
                                                memcpy(xb, a->cb + 8 * p, 8);
                                                const uint8_t *w0 = a->is_k1[p] ? k1c : cand;
                                                const uint8_t *w2 = a->is_k1[p] ? k3c : k2c;
                                                const uint8_t *sca = a->is_k1[p] ? sk1c : sk0c;
                                                const uint8_t *scb = a->is_k1[p] ? sk3c : sk2c;
                                                whiten_r(xa, w0, 1);
                                                whiten_r(xb, w2, 1);
                                                for (int r = 19; r >= 15; r--) {
                                                    round_step_r(xa, sca + 4 * r, r, 20, 1);
                                                    round_step_r(xb, scb + 4 * r, r, 20, 1);
                                                }
                                                if (memcmp(xa, xb, 8) == 0) ok15_cnt++;
                                                else if (ok15_cnt + (np - 1 - p) < min_ok15) break;
                                            }
                                            if (ok15_cnt < min_ok15) continue;
                                            for (int m9 = 0; m9 < 256; m9++) {
                                                cand[9] = (uint8_t)m9;
                                                public_key_schedule(cand, sk0c);
                                                uint8_t out_c[8];
                                                hight_encrypt_r(a->ver_p, out_c, cand, sk0c, 20);
                                                if (memcmp(out_c, a->ver_c, 8) == 0) {
                                                    hight_encrypt_r(a->ver_p + 8, out_c, cand, sk0c, 20);
                                                    if (memcmp(out_c, a->ver_c + 8, 8) == 0) {
                                                        pthread_mutex_lock(a->lock);
                                                        if (!(*a->found)) {
                                                            memcpy(a->found_mk, cand, 16);
                                                            *a->found = 1;
                                                        }
                                                        pthread_mutex_unlock(a->lock);
                                                        return NULL;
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
                }
                next_idx:;
            }
            next_m2:;
        }
    }
    return NULL;
}

/* Fast outer pre-filter for R=20 (< 1 ms per subset) before running Stage-T1 */
static int outer_filter_r20(
    int np, const uint8_t *pa, const uint8_t *pb, const uint8_t *ca, const uint8_t *cb,
    const int *is_k1, const int *is_k2,
    const uint8_t *dmk1, const uint8_t *dmk2,
    const uint8_t *vs0, const uint8_t *vs4, const uint8_t *vs12, const uint8_t *vs7_20,
    OuterCand20 *cands, int *out_nc, T1Task20 *tasks
) {
    uint16_t s1[65536];
    int n1 = 0;
    for (int m3 = 0; m3 < 256; m3++) {
        uint8_t x6[32], dc7[32];
        for (int p = 0; p < np; p++) {
            x6[p] = ca[8 * p + 6] ^ (uint8_t)m3;
            dc7[p] = ca[8 * p + 7] ^ cb[8 * p + 7];
        }
        for (int m11 = 0; m11 < 256; m11++) {
            uint8_t s79a = (uint8_t)(m11 + g_delta[79]);
            uint8_t s79b = (uint8_t)((m11 ^ dmk2[11]) + g_delta[79]);
            int ok = 1;
            for (int p = 0; p < np; p++) {
                uint8_t f = g_f0[x6[p]];
                if (((uint8_t)(f + s79a) ^ (uint8_t)(f + s79b)) != dc7[p]) { ok = 0; break; }
            }
            if (ok) s1[n1++] = (uint16_t)((m3 << 8) | m11);
        }
    }
    if (n1 == 0) { *out_nc = 0; return 0; }

    uint32_t *s2 = malloc(250000 * sizeof(uint32_t));
    int n2 = 0;
    for (int i1 = 0; i1 < n1; i1++) {
        uint8_t m3 = s1[i1] >> 8, m11 = s1[i1] & 255;
        uint8_t s71a = (uint8_t)(m3 + g_delta[71]), s71b = (uint8_t)((m3 ^ dmk2[3]) + g_delta[71]);
        uint8_t vx7[256] = {0};
        for (int x = 0; x < 256; x++) {
            if (((uint8_t)(g_f0[x] + s71a) ^ (uint8_t)(g_f0[x] + s71b)) == 1) vx7[x] = 1;
        }
        uint8_t f0_x719[32];
        for (int p = 0; p < np; p++) {
            f0_x719[p] = g_f0[(uint8_t)(ca[8 * p + 7] ^ (uint8_t)(g_f0[ca[8 * p + 6] ^ m3] + m11 + g_delta[79]))];
        }
        for (int i0 = 0; i0 < 4; i0++) {
            uint8_t m0 = vs0[i0], x0_19[32];
            for (int p = 0; p < np; p++) x0_19[p] = (uint8_t)(ca[8 * p] - (uint8_t)(m0 ^ (is_k1[p] ? dmk1[0] : 0)));
            for (int m15 = 0; m15 < 256; m15++) {
                uint8_t s75 = (uint8_t)(m15 + g_delta[75]);
                int ok = 1;
                for (int p = 0; p < np; p++) {
                    if (!vx7[(uint8_t)(x0_19[p] ^ (uint8_t)(f0_x719[p] + s75))]) { ok = 0; break; }
                }
                if (ok && n2 < 250000) s2[n2++] = ((uint32_t)m0 << 24) | ((uint32_t)m3 << 16) | ((uint32_t)m11 << 8) | m15;
            }
        }
    }
    if (n2 == 0) { free(s2); *out_nc = 0; return 0; }

    int nc = 0, ntasks = 0;
    for (int i2 = 0; i2 < n2; i2++) {
        uint8_t m0 = (s2[i2] >> 24) & 255, m3 = (s2[i2] >> 16) & 255;
        uint8_t m11 = (s2[i2] >> 8) & 255, m15 = s2[i2] & 255;
        uint8_t s0a = (uint8_t)(m0 + g_delta[0]), s0b = (uint8_t)((m0 ^ dmk1[0]) + g_delta[0]);
        uint8_t bp[32];
        for (int p = 0; p < np; p++) {
            bp[p] = (uint8_t)(pa[8 * p + 7] ^ (uint8_t)(g_f0[pa[8 * p + 6] ^ m15] + (uint8_t)(m3 ^ (is_k2[p] ? dmk2[3] : 0)) + g_delta[3]));
        }
        uint8_t m4_by_12[64][28];
        int nm4_by_12[64] = {0}, any_top = 0;
        for (int i12 = 0; i12 < 64; i12++) {
            uint8_t m12 = vs12[i12], m12p = (uint8_t)(m12 ^ dmk1[12]);
            for (int i4 = 0; i4 < 28; i4++) {
                uint8_t m4 = vs4[i4], s4a = (uint8_t)(m4 + g_delta[4]), s4b = (uint8_t)((m4 ^ dmk1[4]) + g_delta[4]);
                int ok = 1;
                for (int p = 0; p < np; p++) {
                    uint8_t a0 = (uint8_t)(pa[8 * p] + m12);
                    uint8_t a0p = (uint8_t)(a0 + (g_f1[bp[p]] ^ s4a) - (g_f1[bp[p]] ^ s4b));
                    if ((uint8_t)(a0p - m12p) != pb[8 * p] ||
                        (uint8_t)(pa[8 * p + 1] + (g_f1[a0] ^ s0a) - (g_f1[a0p] ^ s0b)) != pb[8 * p + 1]) {
                        ok = 0; break;
                    }
                }
                if (ok) { m4_by_12[i12][nm4_by_12[i12]++] = m4; any_top = 1; }
            }
        }
        if (!any_top) continue;

        uint8_t x7_18[32];
        for (int p = 0; p < np; p++) {
            uint8_t x0_19 = (uint8_t)(ca[8 * p] - (uint8_t)(m0 ^ (is_k1[p] ? dmk1[0] : 0)));
            uint8_t x7_19 = (uint8_t)(ca[8 * p + 7] ^ (uint8_t)(g_f0[ca[8 * p + 6] ^ m3] + m11 + g_delta[79]));
            x7_18[p] = (uint8_t)(x0_19 ^ (uint8_t)(g_f0[x7_19] + m15 + g_delta[75]));
        }
        for (int m8 = 0; m8 < 256; m8++) {
            uint8_t x7_17[32], s76 = (uint8_t)(m8 + g_delta[76]);
            for (int p = 0; p < np; p++) {
                uint8_t x0_19 = (uint8_t)(ca[8 * p] - (uint8_t)(m0 ^ (is_k1[p] ? dmk1[0] : 0)));
                uint8_t x1_19 = (uint8_t)(ca[8 * p + 1] - (g_f1[x0_19] ^ s76));
                x7_17[p] = (uint8_t)(x1_19 ^ (uint8_t)(g_f0[x7_18[p]] + m3 + g_delta[71]));
            }
            for (int i7 = 0; i7 < 4; i7++) {
                uint8_t m7 = vs7_20[i7];
                uint8_t s67a = (uint8_t)(m7 + g_delta[67]), s67b = (uint8_t)((m7 ^ dmk2[7]) + g_delta[67]);
                int ok = 1;
                for (int p = 0; p < np; p++) {
                    if ((uint8_t)(g_f0[x7_17[p]] + s67a) != (uint8_t)(g_f0[x7_17[p] ^ 1] + s67b)) { ok = 0; break; }
                }
                if (!ok) continue;
                for (int i12 = 0; i12 < 64; i12++) {
                    if (nm4_by_12[i12] > 0 && nc < 16384) {
                        int cid = nc++;
                        cands[cid] = (OuterCand20){m0, m3, m7, (uint8_t)m8, m11, vs12[i12], m15, nm4_by_12[i12], {0}};
                        memcpy(cands[cid].m4, m4_by_12[i12], (size_t)nm4_by_12[i12]);
                        int tidx = -1;
                        for (int z = 0; z < ntasks; z++) {
                            if (tasks[z].m0 == m0 && tasks[z].m7 == m7 && tasks[z].m11 == m11 &&
                                tasks[z].m12 == vs12[i12] && tasks[z].m15 == m15) { tidx = z; break; }
                        }
                        if (tidx < 0 && ntasks < 4096) {
                            tidx = ntasks++;
                            tasks[tidx] = (T1Task20){m0, m7, m11, vs12[i12], m15, 0, {0}};
                        }
                        if (tidx >= 0 && tasks[tidx].n_c < 64) tasks[tidx].c_idx[tasks[tidx].n_c++] = cid;
                    }
                }
            }
        }
    }
    free(s2);
    *out_nc = nc;
    return ntasks;
}

static int run_ranked_r20_solve(
    const Quartet *qbuf, int nq, int threads,
    const uint8_t *dmk1, const uint8_t *dmk2,
    const uint8_t *vs0, const uint8_t *vs4, const uint8_t *vs12, const uint8_t *vs7_20,
    const uint8_t *ver_p, const uint8_t *ver_c,
    uint8_t *out_mk, int *out_cands_checked
) {
    int use_nq = (nq <= 10) ? nq : 10;
    const Quartet *qview = qbuf + (nq - use_nq);
    typedef struct { int kq; int idx[16]; int ntasks; int nc; } SubPlan20;
    SubPlan20 *plans = calloc(384, sizeof(SubPlan20));
    int nplans = 0;

    /* 1) Full subset */
    plans[nplans].kq = use_nq;
    for (int i = 0; i < use_nq; i++) plans[nplans].idx[i] = i;
    nplans++;
    /* 2) Leave-one-out subsets */
    if (use_nq >= 4) {
        for (int drop = 0; drop < use_nq && nplans < 384; drop++) {
            int m = 0;
            for (int i = 0; i < use_nq; i++) if (i != drop) plans[nplans].idx[m++] = i;
            plans[nplans++].kq = m;
        }
    }
    /* 3) 5-quartet combinations (all C(10,5)=252 subsets when use_nq <= 10) */
    if (use_nq >= 6) {
        for (int a = 0; a < use_nq && nplans < 320; a++)
            for (int b = a + 1; b < use_nq && nplans < 320; b++)
                for (int c = b + 1; c < use_nq && nplans < 320; c++)
                    for (int d = c + 1; d < use_nq && nplans < 320; d++)
                        for (int e = d + 1; e < use_nq && nplans < 320; e++) {
                            plans[nplans].kq = 5;
                            plans[nplans].idx[0] = a; plans[nplans].idx[1] = b;
                            plans[nplans].idx[2] = c; plans[nplans].idx[3] = d; plans[nplans].idx[4] = e;
                            nplans++;
                        }
    }
    /* 4) 4-quartet combinations (fallback when < 5 canonical quartets present) */
    if (use_nq >= 5 && nplans < 384) {
        for (int a = 0; a < use_nq && nplans < 384; a++)
            for (int b = a + 1; b < use_nq && nplans < 384; b++)
                for (int c = b + 1; c < use_nq && nplans < 384; c++)
                    for (int d = c + 1; d < use_nq && nplans < 384; d++) {
                        plans[nplans].kq = 4;
                        plans[nplans].idx[0] = a; plans[nplans].idx[1] = b;
                        plans[nplans].idx[2] = c; plans[nplans].idx[3] = d;
                        nplans++;
                    }
    }

    OuterCand20 *cands = calloc(16384, sizeof(OuterCand20));
    T1Task20 *tasks = calloc(4096, sizeof(T1Task20));
    uint8_t pa[32 * 8], pb[32 * 8], ca[32 * 8], cb[32 * 8];
    int is_k1[32], is_k2[32];

    for (int pi = 0; pi < nplans; pi++) {
        unpack_quartet_pairs(qview, plans[pi].idx, plans[pi].kq, pa, pb, ca, cb, is_k1, is_k2);
        int nc = 0;
        plans[pi].ntasks = outer_filter_r20(
            2 * plans[pi].kq, pa, pb, ca, cb, is_k1, is_k2,
            dmk1, dmk2, vs0, vs4, vs12, vs7_20, cands, &nc, tasks
        );
        plans[pi].nc = nc;
        *out_cands_checked += nc;
    }

    /* Sort valid plans (1 <= ntasks <= 12) by (-kq, ntasks, nc): largest clean subset first */
    SubPlan20 *valid = calloc(384, sizeof(SubPlan20));
    int nvalid = 0;
    for (int pi = 0; pi < nplans; pi++) {
        if (plans[pi].ntasks >= 1 && plans[pi].ntasks <= 12) valid[nvalid++] = plans[pi];
    }
    for (int i = 0; i < nvalid; i++) {
        for (int j = i + 1; j < nvalid; j++) {
            int swap = 0;
            if (valid[j].kq > valid[i].kq) swap = 1;
            else if (valid[j].kq == valid[i].kq && valid[j].ntasks < valid[i].ntasks) swap = 1;
            else if (valid[j].kq == valid[i].kq && valid[j].ntasks == valid[i].ntasks && valid[j].nc < valid[i].nc) swap = 1;
            if (swap) { SubPlan20 t = valid[i]; valid[i] = valid[j]; valid[j] = t; }
        }
    }
    if (nvalid == 0) { free(plans); free(valid); free(cands); free(tasks); return 0; }

    uint8_t (*f1_y3)[32] = malloc(65536 * 32);
    volatile int solved = 0;
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    int total_t1_tasks = 0;
    int has_k5 = (valid[0].kq >= 5);

    for (int vi = 0; vi < nvalid && !solved; vi++) {
        if (has_k5 && valid[vi].kq < 5) break;
        int max_t = (valid[vi].kq >= 5) ? 14 : 4;
        if (vi > 0 && total_t1_tasks + valid[vi].ntasks > max_t) break;
        int kq = valid[vi].kq, np = 2 * kq;
        unpack_quartet_pairs(qview, valid[vi].idx, kq, pa, pb, ca, cb, is_k1, is_k2);
        int nc = 0;
        int ntasks = outer_filter_r20(np, pa, pb, ca, cb, is_k1, is_k2, dmk1, dmk2, vs0, vs4, vs12, vs7_20, cands, &nc, tasks);
        total_t1_tasks += ntasks;
        for (int m13 = 0; m13 < 256; m13++) {
            for (int m1 = 0; m1 < 256; m1++) {
                uint8_t sk1 = (uint8_t)(m1 + g_delta[1]);
                for (int p = 0; p < np; p++) {
                    f1_y3[(m13 << 8) | m1][p] = g_f1[(uint8_t)(pa[8 * p + 3] ^ (uint8_t)(g_f0[pa[8 * p + 2] ^ m13] + sk1))];
                }
            }
        }
        for (int ti = 0; ti < ntasks && !solved; ti++) {
            T1Job20 base = {
                .nt = threads, .np = np, .pa = pa, .ca = ca, .cb = cb,
                .is_k1 = is_k1, .is_k2 = is_k2, .dmk1 = dmk1, .dmk2 = dmk2, .vs4 = vs4,
                .cands = cands, .task = &tasks[ti], .f1_y3 = f1_y3,
                .ver_p = ver_p, .ver_c = ver_c, .found = &solved, .found_mk = out_mk, .lock = &lock
            };
            build_t1_tables(tasks[ti].m0, tasks[ti].m12, vs4, 28, dmk1, base.vu7_list, base.vu7_cnt, base.vx25_mask);
            pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
            T1Job20 *jobs = calloc((size_t)threads, sizeof(T1Job20));
            for (int t = 0; t < threads; t++) {
                jobs[t] = base;
                jobs[t].tid = t;
                pthread_create(&ts[t], NULL, t1_worker_r20, &jobs[t]);
            }
            for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
            free(ts);
            free(jobs);
        }
    }

    free(f1_y3);
    free(plans);
    free(valid);
    free(cands);
    free(tasks);
    return solved;
}

/* ============================================================================
 * STAGED INNER/OUTER SOLVER: R = 16 [0, 16) WITH BITSET CONSENSUS VOTING
 * ============================================================================ */

typedef struct { uint8_t m0, m2, m3, m11, m12, m15; int n4; uint8_t m4[28]; } OuterCand16;
typedef struct { OuterCand16 oc; int sup; uint32_t mask; } TopOC16;

typedef struct {
    int tid, nt, np;
    const uint8_t *pa, *ca, *cb;
    const int *is_k1, *is_k2;
    const uint8_t *dmk1, *dmk2;
    const uint8_t *vs7_16;
    const OuterCand16 *oc;
    const uint8_t (*f1_y3)[32];
    uint8_t vu7_list[256][64];
    int vu7_cnt[256];
    uint32_t vx25_mask[512];
    const uint8_t *ver_p, *ver_c;
    volatile int *found;
    uint8_t *found_mk;
    pthread_mutex_t *lock;
} T1Job16;

static void *t1_worker_r16(void *arg) {
    T1Job16 *a = (T1Job16 *)arg;
    int np = a->np;
    const OuterCand16 *oc = a->oc;
    uint8_t sk0 = (uint8_t)(oc->m0 + g_delta[0]);
    uint8_t sk2 = (uint8_t)(oc->m2 + g_delta[2]);
    uint8_t sk12a = (uint8_t)(oc->m12 + g_delta[12]), sk12b = (uint8_t)((oc->m12 ^ a->dmk1[12]) + g_delta[12]);
    uint8_t sk15 = (uint8_t)(oc->m15 + g_delta[15]);

    Mask256 T[32][256];
    for (int task_i = a->tid; task_i < 8 * 256 && !(*a->found); task_i += a->nt) {
        int i7 = task_i >> 8, m14 = task_i & 255;
        uint8_t m7 = a->vs7_16[i7];
        uint8_t x4w[32], y5[32], z7[32];
        for (int p = 0; p < np; p++) {
            memset(T[p], 0, sizeof(T[p]));
            uint8_t m7p = (uint8_t)(m7 ^ (a->is_k2[p] ? a->dmk2[7] : 0));
            uint8_t sk11p = (uint8_t)((uint8_t)(oc->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
            x4w[p] = (uint8_t)(a->pa[8 * p + 4] + m14);
            y5[p] = (uint8_t)(a->pa[8 * p + 5] + (g_f1[x4w[p]] ^ sk2));
            z7[p] = (uint8_t)((a->pa[8 * p + 6] ^ oc->m15) ^ (uint8_t)(g_f0[y5[p]] + m7p + g_delta[7]));
            for (int k_i = 0; k_i < a->vu7_cnt[z7[p]]; k_i++) {
                uint8_t z5 = g_inv_f0[(uint8_t)((a->vu7_list[z7[p]][k_i] ^ y5[p]) - sk11p)];
                uint8_t diff = (uint8_t)(z5 - x4w[p]);
                for (int v = 0; v < 256; v++) {
                    uint8_t sk6 = (uint8_t)(v ^ diff);
                    T[p][v].w[sk6 >> 6] |= (UINT64_C(1) << (sk6 & 63));
                }
            }
        }
        for (int idx = 0; idx < 65536 && !(*a->found); idx++) {
            const uint8_t *v = a->f1_y3[idx];
            uint64x2_t a0 = vandq_u64(vld1q_u64(&T[0][v[0]].w[0]), vld1q_u64(&T[1][v[1]].w[0]));
            uint64x2_t a1 = vandq_u64(vld1q_u64(&T[0][v[0]].w[2]), vld1q_u64(&T[1][v[1]].w[2]));
            for (int p = 2; p < np; p++) {
                a0 = vandq_u64(a0, vld1q_u64(&T[p][v[p]].w[0]));
                a1 = vandq_u64(a1, vld1q_u64(&T[p][v[p]].w[2]));
                if (p == 2 && vmaxvq_u32((uint32x4_t)vorrq_u64(a0, a1)) == 0) goto nxt16;
            }
            if (vmaxvq_u32((uint32x4_t)vorrq_u64(a0, a1)) != 0) {
                uint64_t rr[4] = {
                    vgetq_lane_u64(a0, 0), vgetq_lane_u64(a0, 1),
                    vgetq_lane_u64(a1, 0), vgetq_lane_u64(a1, 1)
                };
                uint8_t m13 = (uint8_t)(idx >> 8), m1 = (uint8_t)(idx & 255), sk1 = (uint8_t)(m1 + g_delta[1]);
                uint8_t y1[32], y3[32], x2w[32];
                for (int p = 0; p < np; p++) {
                    y1[p] = (uint8_t)(a->pa[8 * p + 1] + (g_f1[(uint8_t)(a->pa[8 * p] + oc->m12)] ^ sk0));
                    x2w[p] = a->pa[8 * p + 2] ^ m13;
                    y3[p] = (uint8_t)(a->pa[8 * p + 3] ^ (uint8_t)(g_f0[x2w[p]] + sk1));
                }
                for (int w = 0; w < 4 && !(*a->found); w++) {
                    uint64_t m = rr[w];
                    while (m && !(*a->found)) {
                        int b = __builtin_ctzll(m); m &= m - 1;
                        uint8_t sk6 = (uint8_t)((w << 6) | b), m6 = (uint8_t)(sk6 - g_delta[6]);
                        uint32_t m4_tbl[32][256];
                        for (int p = 0; p < np; p++) {
                            uint8_t sk11p = (uint8_t)((uint8_t)(oc->m11 ^ (a->is_k2[p] ? a->dmk2[11] : 0)) + g_delta[11]);
                            uint8_t sk16p = (uint8_t)((uint8_t)(m7 ^ (a->is_k2[p] ? a->dmk2[7] : 0)) + g_delta[16]);
                            uint8_t z5 = (uint8_t)(x4w[p] + (g_f1[y3[p]] ^ sk6));
                            uint8_t u7 = (uint8_t)(y5[p] ^ (uint8_t)(g_f0[z5] + sk11p));
                            uint8_t x24a = (uint8_t)(z7[p] + (g_f1[u7] ^ sk12a)), x24b = (uint8_t)(z7[p] + (g_f1[u7] ^ sk12b));
                            const uint32_t *vp = a->vx25_mask + (((x24a ^ x24b) == 0x30) ? 256 : 0);
                            for (int q = 0; q < 256; q++) {
                                uint8_t u5 = (uint8_t)(y3[p] + q), w7 = (uint8_t)(z5 ^ (uint8_t)(g_f0[u5] + sk15));
                                m4_tbl[p][q] = vp[(uint8_t)(u7 + (g_f1[w7] ^ sk16p))];
                            }
                        }
                        for (int m5 = 0; m5 < 256 && !(*a->found); m5++) {
                            uint8_t sk5 = (uint8_t)(m5 + g_delta[5]), fz[32];
                            for (int p = 0; p < np; p++) fz[p] = g_f1[x2w[p] ^ (uint8_t)(g_f0[y1[p]] + sk5)];
                            for (int m10 = 0; m10 < 256 && !(*a->found); m10++) {
                                uint8_t sk10 = (uint8_t)(m10 + g_delta[10]);
                                uint32_t acc = m4_tbl[0][sk10 ^ fz[0]] & m4_tbl[1][sk10 ^ fz[1]];
                                if (!acc) continue;
                                for (int p = 2; p < np; p++) { acc &= m4_tbl[p][sk10 ^ fz[p]]; if (!acc) goto nx10_16; }
                                for (int i4 = 0; i4 < oc->n4 && !(*a->found); i4++) {
                                    if (!((acc >> i4) & 1U)) continue;
                                    uint8_t cand[16], sk0c[128], mid[8];
                                    cand[0] = oc->m0; cand[1] = m1; cand[2] = oc->m2; cand[3] = oc->m3; cand[4] = oc->m4[i4];
                                    cand[5] = (uint8_t)m5; cand[6] = m6; cand[7] = m7; cand[8] = 0; cand[9] = 0;
                                    cand[10] = (uint8_t)m10; cand[11] = oc->m11; cand[12] = oc->m12;
                                    cand[13] = m13; cand[14] = (uint8_t)m14; cand[15] = oc->m15;
                                    public_key_schedule(cand, sk0c);
                                    /* r=0,1 do not use m8 or m9; precompute E_{0..1}(ver_p[0..7]) once */
                                    memcpy(mid, a->ver_p, 8);
                                    whiten_r(mid, cand + 12, 0);
                                    for (int r = 0; r < 2; r++) round_step_r(mid, sk0c + 4 * r, r, 16, 0);
                                    for (int m8 = 0; m8 < 256 && !(*a->found); m8++) {
                                        sk0c[8]  = (uint8_t)(m8 + g_delta[8]);
                                        sk0c[25] = (uint8_t)(m8 + g_delta[25]);
                                        sk0c[42] = (uint8_t)(m8 + g_delta[42]);
                                        sk0c[59] = (uint8_t)(m8 + g_delta[59]);
                                        for (int m9 = 0; m9 < 256 && !(*a->found); m9++) {
                                            sk0c[9]  = (uint8_t)(m9 + g_delta[9]);
                                            sk0c[26] = (uint8_t)(m9 + g_delta[26]);
                                            sk0c[43] = (uint8_t)(m9 + g_delta[43]);
                                            sk0c[60] = (uint8_t)(m9 + g_delta[60]);
                                            uint8_t out_c[8];
                                            memcpy(out_c, mid, 8);
                                            for (int r = 2; r < 16; r++) round_step_r(out_c, sk0c + 4 * r, r, 16, 0);
                                            whiten_r(out_c, cand, 0);
                                            if (memcmp(out_c, a->ver_c, 8) == 0) {
                                                cand[8] = (uint8_t)m8; cand[9] = (uint8_t)m9;
                                                public_key_schedule(cand, sk0c);
                                                hight_encrypt_r(a->ver_p + 8, out_c, cand, sk0c, 16);
                                                if (memcmp(out_c, a->ver_c + 8, 8) == 0) {
                                                    pthread_mutex_lock(a->lock);
                                                    if (!(*a->found)) {
                                                        memcpy(a->found_mk, cand, 16);
                                                        *a->found = 1;
                                                    }
                                                    pthread_mutex_unlock(a->lock);
                                                    return NULL;
                                                }
                                            }
                                        }
                                    }
                                }
                                nx10_16:;
                            }
                        }
                    }
                }
            }
            nxt16:;
        }
    }
    return NULL;
}

static int run_consensus_r16_solve(
    const Quartet *qbuf, int nq, int threads, uint64_t seed,
    const uint8_t *dmk1, const uint8_t *dmk2,
    const uint8_t *vs0, const uint8_t *vs4, const uint8_t *vs12,
    const uint8_t *vs3_16, const uint8_t *vs7_16, const uint8_t *vs11_16,
    const uint8_t *ver_p, const uint8_t *ver_c,
    uint8_t *out_mk, int *out_cands_checked
) {
    int nq_use = (nq <= 32) ? nq : 32;
    typedef struct { int pc; uint32_t mask; uint8_t m2, m11; } S1Cand;
    S1Cand s1c[5120];
    int ns1 = 0;
    for (int m2 = 0; m2 < 256; m2++) {
        for (int i11 = 0; i11 < 20; i11++) {
            uint8_t m11 = vs11_16[i11];
            uint8_t s62a = (uint8_t)(m11 + g_delta[62]), s62b = (uint8_t)((m11 ^ dmk2[11]) + g_delta[62]);
            uint32_t m = 0;
            for (int q = 0; q < nq_use; q++) {
                uint8_t x4a = (uint8_t)(qbuf[q].c1[4] - m2), x4b = (uint8_t)(qbuf[q].c2[4] - m2);
                if ((uint8_t)(qbuf[q].c1[5] - (g_f1[x4a] ^ s62a)) == (uint8_t)(qbuf[q].c3[5] - (g_f1[x4a] ^ s62b)) &&
                    (uint8_t)(qbuf[q].c2[5] - (g_f1[x4b] ^ s62a)) == (uint8_t)(qbuf[q].c4[5] - (g_f1[x4b] ^ s62b))) {
                    m |= (1U << q);
                }
            }
            int pc = __builtin_popcount(m);
            if (pc >= 7) s1c[ns1++] = (S1Cand){pc, m, (uint8_t)m2, m11};
        }
    }
    for (int i = 0; i < ns1; i++) {
        for (int j = i + 1; j < ns1; j++) {
            if (s1c[j].pc > s1c[i].pc) { S1Cand t = s1c[i]; s1c[i] = s1c[j]; s1c[j] = t; }
        }
    }

    TopOC16 *top_oc = calloc(2048, sizeof(TopOC16));
    int n_top = 0;
    for (int si = 0; si < ns1 && si < 24; si++) {
        uint32_t m = s1c[si].mask;
        uint8_t m2 = s1c[si].m2, m11 = s1c[si].m11;
        int idxs[32], cnt = 0;
        for (int q = 0; q < nq_use; q++) if ((m >> q) & 1U) idxs[cnt++] = q;
        uint8_t x4_15[32][2], x5_15[32][2];
        for (int qi = 0; qi < cnt; qi++) {
            for (int leg = 0; leg < 2; leg++) {
                const uint8_t *ca = leg ? qbuf[idxs[qi]].c2 : qbuf[idxs[qi]].c1;
                x4_15[qi][leg] = (uint8_t)(ca[4] - m2);
                x5_15[qi][leg] = (uint8_t)(ca[5] - (g_f1[x4_15[qi][leg]] ^ (uint8_t)(m11 + g_delta[62])));
            }
        }
        for (int i3 = 0; i3 < 96; i3++) {
            uint8_t m3 = vs3_16[i3], s54a = (uint8_t)(m3 + g_delta[54]), s54b = (uint8_t)((m3 ^ dmk2[3]) + g_delta[54]);
            uint8_t x6_15[32][2], vx7[32][2][64];
            for (int qi = 0; qi < cnt; qi++) {
                for (int leg = 0; leg < 2; leg++) {
                    const uint8_t *ca = leg ? qbuf[idxs[qi]].c2 : qbuf[idxs[qi]].c1;
                    x6_15[qi][leg] = ca[6] ^ m3;
                    for (int i12 = 0; i12 < 64; i12++) {
                        vx7[qi][leg][i12] = (uint8_t)(ca[7] ^ (uint8_t)(g_f0[x6_15[qi][leg]] + (uint8_t)(vs12[i12] ^ (leg ? dmk1[12] : 0)) + g_delta[63]));
                    }
                }
            }
            for (int m15 = 0; m15 < 256; m15++) {
                uint32_t b1_mask[64] = {0};
                for (int qi = 0; qi < cnt; qi++) {
                    uint8_t fx0 = g_f1[(uint8_t)(x6_15[qi][0] - (g_f1[x5_15[qi][0]] ^ (uint8_t)(m15 + g_delta[58])))];
                    uint8_t fx1 = g_f1[(uint8_t)(x6_15[qi][1] - (g_f1[x5_15[qi][1]] ^ (uint8_t)(m15 + g_delta[58])))];
                    for (int i12 = 0; i12 < 64; i12++) {
                        uint8_t x70 = vx7[qi][0][i12], x71 = vx7[qi][1][i12];
                        if (((uint8_t)(x70 - (fx0 ^ s54a)) ^ (uint8_t)(x70 - (fx0 ^ s54b))) == 0xa8 &&
                            ((uint8_t)(x71 - (fx1 ^ s54a)) ^ (uint8_t)(x71 - (fx1 ^ s54b))) == 0xa8) {
                            b1_mask[i12] |= (1U << qi);
                        }
                    }
                }
                int any = 0;
                for (int i12 = 0; i12 < 64; i12++) if (__builtin_popcount(b1_mask[i12]) >= 7) { any = 1; break; }
                if (!any) continue;

                uint32_t bp4_mask[32][2];
                for (int qi = 0; qi < cnt; qi++) {
                    const Quartet *q = &qbuf[idxs[qi]];
                    uint8_t bp0 = (uint8_t)(q->p1[7] ^ (uint8_t)(g_f0[q->p1[6] ^ m15] + m3 + g_delta[3]));
                    uint8_t bp1 = (uint8_t)(q->p3[7] ^ (uint8_t)(g_f0[q->p3[6] ^ m15] + (uint8_t)(m3 ^ dmk2[3]) + g_delta[3]));
                    uint8_t tgt0_a = (uint8_t)(q->p2[0] - q->p1[0] + 0x10), tgt0_b = (uint8_t)(q->p2[0] - q->p1[0] - 0x10);
                    uint8_t tgt1_a = (uint8_t)(q->p4[0] - q->p3[0] + 0x10), tgt1_b = (uint8_t)(q->p4[0] - q->p3[0] - 0x10);
                    uint32_t ma = 0, mb = 0;
                    uint8_t fbp0 = g_f1[bp0], fbp1 = g_f1[bp1];
                    for (int i4 = 0; i4 < 28; i4++) {
                        uint8_t m4 = vs4[i4], s4a = (uint8_t)(m4 + g_delta[4]), s4b = (uint8_t)((m4 ^ dmk1[4]) + g_delta[4]);
                        uint8_t da = (uint8_t)((fbp0 ^ s4a) - (fbp0 ^ s4b)), db = (uint8_t)((fbp1 ^ s4a) - (fbp1 ^ s4b));
                        if (da == tgt0_a && db == tgt1_a) ma |= (1U << i4);
                        if (da == tgt0_b && db == tgt1_b) mb |= (1U << i4);
                    }
                    bp4_mask[qi][0] = ma; bp4_mask[qi][1] = mb;
                }
                for (int i12 = 0; i12 < 64; i12++) {
                    uint32_t bm = b1_mask[i12];
                    if (__builtin_popcount(bm) < 7) continue;
                    uint8_t m12 = vs12[i12];
                    int par = (m12 & 0x10) ? 1 : 0;
                    int votes[4][28] = {{0}};
                    uint32_t tmp = bm;
                    while (tmp) {
                        int qi = __builtin_ctz(tmp); tmp &= tmp - 1;
                        uint32_t m4m = bp4_mask[qi][par];
                        if (!m4m) continue;
                        const Quartet *q = &qbuf[idxs[qi]];
                        uint8_t a0_0 = (uint8_t)(q->p1[0] + m12), a0_1 = (uint8_t)(q->p3[0] + m12);
                        uint8_t d0 = (uint8_t)(q->p2[0] - q->p1[0] + (par ? -0x10 : 0x10));
                        uint8_t d1 = (uint8_t)(q->p4[0] - q->p3[0] + (par ? -0x10 : 0x10));
                        uint8_t a0p_0 = (uint8_t)(a0_0 + d0), a0p_1 = (uint8_t)(a0_1 + d1);
                        uint8_t f0a = g_f1[a0_0], f0ap = g_f1[a0p_0], f1a = g_f1[a0_1], f1ap = g_f1[a0p_1];
                        uint32_t i0_m = 0;
                        for (int i0 = 0; i0 < 4; i0++) {
                            uint8_t m0 = vs0[i0], s0a = (uint8_t)(m0 + g_delta[0]), s0b = (uint8_t)((m0 ^ dmk1[0]) + g_delta[0]);
                            if ((uint8_t)(q->p1[1] + (f0a ^ s0a) - (f0ap ^ s0b)) == q->p2[1] &&
                                (uint8_t)(q->p3[1] + (f1a ^ s0a) - (f1ap ^ s0b)) == q->p4[1]) i0_m |= (1U << i0);
                        }
                        while (i0_m) {
                            int i0 = __builtin_ctz(i0_m); i0_m &= i0_m - 1;
                            uint32_t mm4 = m4m;
                            while (mm4) { int i4 = __builtin_ctz(mm4); mm4 &= mm4 - 1; votes[i0][i4]++; }
                        }
                    }
                    for (int i0 = 0; i0 < 4; i0++) {
                        uint8_t m4l[28]; int n4 = 0;
                        for (int i4 = 0; i4 < 28; i4++) if (votes[i0][i4] >= 7) m4l[n4++] = vs4[i4];
                        if (n4 > 0) {
                            OuterCand16 oc = {vs0[i0], m2, m3, m11, m12, (uint8_t)m15, n4, {0}};
                            memcpy(oc.m4, m4l, (size_t)n4);
                            uint32_t fmask = 0; int fsup = 0;
                            uint32_t tmp2 = bm;
                            while (tmp2) {
                                int qi = __builtin_ctz(tmp2); tmp2 &= tmp2 - 1;
                                uint32_t m4m = bp4_mask[qi][par];
                                const Quartet *q = &qbuf[idxs[qi]];
                                uint8_t d0 = (uint8_t)(q->p2[0] - q->p1[0] + (par ? -0x10 : 0x10));
                                uint8_t d1 = (uint8_t)(q->p4[0] - q->p3[0] + (par ? -0x10 : 0x10));
                                uint8_t a0_0 = (uint8_t)(q->p1[0] + m12), a0_1 = (uint8_t)(q->p3[0] + m12);
                                uint8_t m0 = vs0[i0], s0a = (uint8_t)(m0 + g_delta[0]), s0b = (uint8_t)((m0 ^ dmk1[0]) + g_delta[0]);
                                if ((uint8_t)(q->p1[1] + (g_f1[a0_0] ^ s0a) - (g_f1[(uint8_t)(a0_0 + d0)] ^ s0b)) == q->p2[1] &&
                                    (uint8_t)(q->p3[1] + (g_f1[a0_1] ^ s0a) - (g_f1[(uint8_t)(a0_1 + d1)] ^ s0b)) == q->p4[1]) {
                                    for (int i4 = 0; i4 < 28; i4++) {
                                        if (((m4m >> i4) & 1U) && votes[i0][i4] >= 7) { fmask |= (1U << idxs[qi]); fsup++; break; }
                                    }
                                }
                            }
                            if (fsup >= 7) {
                                int pos = -1;
                                for (int z = 0; z < n_top; z++) {
                                    if (top_oc[z].oc.m0 == oc.m0 && top_oc[z].oc.m2 == oc.m2 && top_oc[z].oc.m3 == oc.m3 &&
                                        top_oc[z].oc.m11 == oc.m11 && top_oc[z].oc.m12 == oc.m12 && top_oc[z].oc.m15 == oc.m15) {
                                        pos = z; break;
                                    }
                                }
                                if (pos < 0 && n_top < 2048) top_oc[n_top++] = (TopOC16){oc, fsup, fmask};
                                else if (pos >= 0 && fsup > top_oc[pos].sup) top_oc[pos] = (TopOC16){oc, fsup, fmask};
                            }
                        }
                    }
                }
            }
        }
    }
    *out_cands_checked += n_top;
    if (n_top == 0) { free(top_oc); return 0; }

    for (int i = 0; i < n_top; i++) {
        for (int j = i + 1; j < n_top; j++) {
            if (top_oc[j].sup > top_oc[i].sup) { TopOC16 t = top_oc[i]; top_oc[i] = top_oc[j]; top_oc[j] = t; }
        }
    }

    uint8_t (*f1_y3)[32] = malloc(65536 * 32);
    volatile int solved = 0;
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    uint64_t pseed = seed ^ UINT64_C(0x9e3779b97f4a7c15);

    for (int pass = 0; pass < 8 && !solved; pass++) {
        int max_oi = (pass < 4) ? 4 : 16;
        for (int oi = 0; oi < n_top && oi < max_oi && !solved; oi++) {
            uint32_t sm = top_oc[oi].mask;
            int idxs[32], cnt = 0;
            for (int q = 0; q < nq_use; q++) if ((sm >> q) & 1U) idxs[cnt++] = q;
            int kq = (cnt >= 11) ? 8 : ((cnt >= 7) ? 7 : cnt);
            if (cnt < 7 && pass > 0) continue;
            if (pass > 0) {
                for (int i = cnt - 1; i > 0; i--) {
                    int j = (int)(splitmix64_solver(&pseed) % (uint64_t)(i + 1));
                    int t = idxs[i]; idxs[i] = idxs[j]; idxs[j] = t;
                }
            }
            int np = 2 * kq;
            uint8_t pa[32 * 8], pb[32 * 8], ca[32 * 8], cb[32 * 8];
            int ik1[32], ik2[32];
            unpack_quartet_pairs(qbuf, idxs, kq, pa, pb, ca, cb, ik1, ik2);
            for (int m13 = 0; m13 < 256; m13++) {
                for (int m1 = 0; m1 < 256; m1++) {
                    uint8_t sk1 = (uint8_t)(m1 + g_delta[1]);
                    for (int p = 0; p < np; p++) {
                        f1_y3[(m13 << 8) | m1][p] = g_f1[(uint8_t)(pa[8 * p + 3] ^ (uint8_t)(g_f0[pa[8 * p + 2] ^ m13] + sk1))];
                    }
                }
            }
            T1Job16 base = {
                .nt = threads, .np = np, .pa = pa, .ca = ca, .cb = cb, .is_k1 = ik1, .is_k2 = ik2,
                .dmk1 = dmk1, .dmk2 = dmk2, .vs7_16 = vs7_16, .oc = &top_oc[oi].oc, .f1_y3 = f1_y3,
                .ver_p = ver_p, .ver_c = ver_c, .found = &solved, .found_mk = out_mk, .lock = &lock
            };
            build_t1_tables(top_oc[oi].oc.m0, top_oc[oi].oc.m12, top_oc[oi].oc.m4, top_oc[oi].oc.n4,
                            dmk1, base.vu7_list, base.vu7_cnt, base.vx25_mask);
            pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
            T1Job16 *jobs = calloc((size_t)threads, sizeof(T1Job16));
            for (int t = 0; t < threads; t++) {
                jobs[t] = base; jobs[t].tid = t;
                pthread_create(&ts[t], NULL, t1_worker_r16, &jobs[t]);
            }
            for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
            free(ts);
            free(jobs);
        }
    }

    free(f1_y3);
    free(top_oc);
    return solved;
}

/* Main isolated black-box solver entry point */
int solve_hight_live_5mb(
    int R,
    OracleEncFn enc_fn, OracleDecFn dec_fn,
    const uint8_t dmk1[16], const uint8_t dmk2[16],
    const uint8_t vs0[4], const uint8_t vs4[28], const uint8_t vs12[64],
    const uint8_t vs3_16[96], const uint8_t vs7_16[8], const uint8_t vs11_16[20],
    const uint8_t vs7_20[4],
    int threads, int target_tau, uint64_t max_structs, uint64_t seed,
    uint8_t out_recovered_mk[16], LiveSolveStats *out_stats
) {
    pthread_once(&g_init_once, init_public_tables);
    memset(out_stats, 0, sizeof(*out_stats));
    out_stats->R = R;
    out_stats->threads = threads;
    out_stats->target_quartets = target_tau;

    struct timespec t_start, t_mid, t_end;
    clock_gettime(CLOCK_MONOTONIC, &t_start);
    oracle_reset_counts();

    /* Obtain 2 verification (P, C) pairs from K0 via black-box oracle_enc */
    uint64_t vrng = seed ^ UINT64_C(0x5555aaaa12345678);
    uint8_t ver_p[16], ver_c[16];
    for (int i = 0; i < 16; i++) ver_p[i] = (uint8_t)splitmix64_solver(&vrng);
    enc_fn(ver_p, ver_c, 0);
    enc_fn(ver_p + 8, ver_c + 8, 0);

    Quartet qbuf[64];
    int nq = 0;
    uint64_t structs_done = 0;
    int ng = 0, nt_per = 0, K = 0;

    size_t ram_bytes = run_streaming_collect(
        R, threads, target_tau, max_structs, seed,
        enc_fn, dec_fn, qbuf, &nq, &structs_done, &ng, &nt_per, &K
    );
    out_stats->num_groups = ng;
    out_stats->threads_per_group = nt_per;
    out_stats->k_shifts = K;
    out_stats->hash_buffer_bytes = (uint64_t)ram_bytes;

    clock_gettime(CLOCK_MONOTONIC, &t_mid);
    double collect_sec = (t_mid.tv_sec - t_start.tv_sec) + 1e-9 * (t_mid.tv_nsec - t_start.tv_nsec);
    double solve_sec = 0.0;

    int solved = 0;
    int cands_checked = 0;
    int attempt_round = 0;

    int max_attempts = (R == 16) ? 8 : 4;
    while (!solved && attempt_round < max_attempts && ((R == 16 && nq >= 7) || (R != 16 && nq >= 4))) {
        struct timespec s0_t, s1_t;
        clock_gettime(CLOCK_MONOTONIC, &s0_t);
        if (R == 16) {
            solved = run_consensus_r16_solve(
                qbuf, nq, threads, seed ^ (0x12345678ULL * (uint64_t)(attempt_round + 1)),
                dmk1, dmk2, vs0, vs4, vs12, vs3_16, vs7_16, vs11_16,
                ver_p, ver_c, out_recovered_mk, &cands_checked
            );
        } else {
            solved = run_ranked_r20_solve(
                qbuf, nq, threads, dmk1, dmk2, vs0, vs4, vs12, vs7_20,
                ver_p, ver_c, out_recovered_mk, &cands_checked
            );
        }
        clock_gettime(CLOCK_MONOTONIC, &s1_t);
        solve_sec += (s1_t.tv_sec - s0_t.tv_sec) + 1e-9 * (s1_t.tv_nsec - s0_t.tv_nsec);

        if (!solved && structs_done < max_structs && attempt_round + 1 < max_attempts) {
            attempt_round++;
            struct timespec c0_t, c1_t;
            clock_gettime(CLOCK_MONOTONIC, &c0_t);
            if (R == 16) {
                /* run_consensus_r16_solve uses uint32_t mask over qbuf[0..31]; collect a fresh 32-quartet window */
                nq = 0;
                uint64_t s_extra = 0;
                run_streaming_collect(
                    R, threads, target_tau, max_structs - structs_done,
                    seed ^ (0xfeedfaceULL * (uint64_t)attempt_round),
                    enc_fn, dec_fn, qbuf, &nq, &s_extra, &ng, &nt_per, &K
                );
                structs_done += s_extra;
            } else {
                int extra_target = nq + 4;
                if (extra_target > 64) extra_target = 64;
                run_streaming_collect(
                    R, threads, extra_target, max_structs,
                    seed ^ (0xfeedfaceULL * (uint64_t)attempt_round),
                    enc_fn, dec_fn, qbuf, &nq, &structs_done, &ng, &nt_per, &K
                );
            }
            clock_gettime(CLOCK_MONOTONIC, &c1_t);
            collect_sec += (c1_t.tv_sec - c0_t.tv_sec) + 1e-9 * (c1_t.tv_nsec - c0_t.tv_nsec);
        } else {
            break;
        }
    }

    clock_gettime(CLOCK_MONOTONIC, &t_end);
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru); /* On Darwin/macOS, ru_maxrss is in bytes */
    oracle_get_counts(out_stats->oracle_enc_calls, out_stats->oracle_dec_calls);
    out_stats->quartets_collected = nq;
    out_stats->structs_processed = structs_done;
    out_stats->collect_seconds = collect_sec;
    out_stats->solve_seconds = solve_sec;
    out_stats->total_seconds = (t_end.tv_sec - t_start.tv_sec) + 1e-9 * (t_end.tv_nsec - t_start.tv_nsec);
    out_stats->solved = solved;
    out_stats->candidate_tuples_checked = cands_checked;
    out_stats->peak_rss_bytes = (uint64_t)ru.ru_maxrss;
    return solved;
}

/* ============================================================================
 * BLACK-BOX ORACLE MODULE (Secret key declared ONLY below solver!)
 * ============================================================================ */

static uint8_t g_oracle_mk[4][16];
static uint8_t g_oracle_sk[4][128];
static int g_oracle_R = 20;

typedef struct OracleTlsCounts {
    uint64_t enc[4];
    uint64_t dec[4];
    struct OracleTlsCounts *next;
} OracleTlsCounts;

static _Thread_local OracleTlsCounts *g_tls_ptr = NULL;
static OracleTlsCounts *g_tls_head = NULL;
static pthread_mutex_t g_tls_mtx = PTHREAD_MUTEX_INITIALIZER;

static inline OracleTlsCounts *get_tls_counts(void) {
    if (__builtin_expect(g_tls_ptr == NULL, 0)) {
        OracleTlsCounts *p = calloc(1, sizeof(OracleTlsCounts));
        pthread_mutex_lock(&g_tls_mtx);
        p->next = g_tls_head;
        g_tls_head = p;
        pthread_mutex_unlock(&g_tls_mtx);
        g_tls_ptr = p;
    }
    return g_tls_ptr;
}

void oracle_init(const uint8_t secret_mk0[16], int R, const uint8_t dmk1[16], const uint8_t dmk2[16]) {
    pthread_once(&g_init_once, init_public_tables);
    g_oracle_R = R;
    for (int j = 0; j < 16; j++) {
        g_oracle_mk[0][j] = secret_mk0[j];
        g_oracle_mk[1][j] = secret_mk0[j] ^ dmk1[j];
        g_oracle_mk[2][j] = secret_mk0[j] ^ dmk2[j];
        g_oracle_mk[3][j] = g_oracle_mk[1][j] ^ dmk2[j];
    }
    for (int kid = 0; kid < 4; kid++) {
        public_key_schedule(g_oracle_mk[kid], g_oracle_sk[kid]);
    }
}

void oracle_reset_counts(void) {
    pthread_mutex_lock(&g_tls_mtx);
    for (OracleTlsCounts *p = g_tls_head; p; p = p->next) {
        memset(p->enc, 0, sizeof(p->enc));
        memset(p->dec, 0, sizeof(p->dec));
    }
    pthread_mutex_unlock(&g_tls_mtx);
}

void oracle_get_counts(uint64_t out_enc[4], uint64_t out_dec[4]) {
    memset(out_enc, 0, 4 * sizeof(uint64_t));
    memset(out_dec, 0, 4 * sizeof(uint64_t));
    pthread_mutex_lock(&g_tls_mtx);
    for (OracleTlsCounts *p = g_tls_head; p; p = p->next) {
        for (int k = 0; k < 4; k++) {
            out_enc[k] += p->enc[k];
            out_dec[k] += p->dec[k];
        }
    }
    pthread_mutex_unlock(&g_tls_mtx);
}

void oracle_enc(const uint8_t p[8], uint8_t out_c[8], int key_id) {
    get_tls_counts()->enc[key_id & 3]++;
    hight_encrypt_r(p, out_c, g_oracle_mk[key_id & 3], g_oracle_sk[key_id & 3], g_oracle_R);
}

void oracle_dec(const uint8_t c[8], uint8_t out_p[8], int key_id) {
    get_tls_counts()->dec[key_id & 3]++;
    hight_decrypt_r(c, out_p, g_oracle_mk[key_id & 3], g_oracle_sk[key_id & 3], g_oracle_R);
}

/* Convenience wrapper for Python ctypes/CLI driver forwarding ONLY function pointers */
int run_blackbox_trial(
    const uint8_t secret_mk0[16], int R,
    const uint8_t dmk1[16], const uint8_t dmk2[16],
    const uint8_t vs0[4], const uint8_t vs4[28], const uint8_t vs12[64],
    const uint8_t vs3_16[96], const uint8_t vs7_16[8], const uint8_t vs11_16[20],
    const uint8_t vs7_20[4],
    int threads, int target_tau, uint64_t max_structs, uint64_t seed,
    uint8_t out_recovered_mk[16], LiveSolveStats *out_stats
) {
    oracle_init(secret_mk0, R, dmk1, dmk2);
    return solve_hight_live_5mb(
        R, oracle_enc, oracle_dec, dmk1, dmk2,
        vs0, vs4, vs12, vs3_16, vs7_16, vs11_16, vs7_20,
        threads, target_tau, max_structs, seed,
        out_recovered_mk, out_stats
    );
}
