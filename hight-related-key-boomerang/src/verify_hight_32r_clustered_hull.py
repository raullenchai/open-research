#!/usr/bin/env python3
"""Clustered Multi-Bridge Boomerang Hull Audit & Unified 5.0 MB Complexity
Update for Full 32-Round ISO/IEC 18033-3 HIGHT ([2, 31) = 2+29+1).

Runs heavy C11 multi-threaded evaluations on the 28-core M3 Ultra host
(configured via HIGHT_REMOTE_HOST, /tmp/hight_chull_*) and computes exact updated
5.0 MB full 32-round complexities for:
  1. Baseline dmk2[15] = 0x58 (2^103.39 weak-key subset)
  2. Upgraded dmk2[15] = 0xe8 (2^104.98 [19,32)-compatible weak-key subset)
alongside 2^64-space birthday collision closure, m0 in {14, 15, 16} split-point
invariance, Stage-B1+T1+B2 compatibility fractions, and end-to-end 16r [6, 22),
[8, 24) & 18r [6, 24) live cross-validations.
"""
import json
import os
import math
from pathlib import Path
import random
import subprocess
import time

from hight_32r_sub60_relay import outer_boundary_pair_ref
from hight_path1_relay_boomerang import compute_exact_weak_key_sets, wilson_ci

HERE = Path(__file__).resolve().parent
FLAGSHIP_JSON = (
    HERE / "hight_30r_flagship.json"
    if (HERE / "hight_30r_flagship.json").exists()
    else HERE.parent / "results" / "hight_30r_flagship.json"
)
OUT_JSON = HERE / "hight_32r_clustered_hull_results.json"

REMOTE_HOST = os.environ.get("HIGHT_REMOTE_HOST", "localhost")
SSH_OPTS = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "ServerAliveInterval=10"]

LOCAL_C_PATH = Path("/tmp/hight_chull_eval.c")
LOCAL_RUNNER_PATH = Path("/tmp/hight_chull_remote_runner.py")
LOCAL_CFG_PATH = Path("/tmp/hight_chull_cfg.json")
LOCAL_REMOTE_OUT_PATH = Path("/tmp/hight_chull_remote_out.json")


CHULL_C_SRC = r"""/* C11 multi-threaded HIGHT Clustered Boomerang Hull discovery, exact 4-branch
 * per-key probability, E_M cross/diagonal bridge matrix, 2^64 birthday collision,
 * and live quartet engine.
 * All byte arrays use ascending index order: X0..X7, MK0..MK15.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <math.h>
#include <time.h>

static uint8_t f0[256], f1[256], delta[128];
static pthread_once_t once = PTHREAD_ONCE_INIT;

static inline uint8_t rol(uint8_t x, int n) {
    return (uint8_t)((x << n) | (x >> (8 - n)));
}

static void init_tables(void) {
    for (int i = 0; i < 256; i++) {
        f0[i] = rol((uint8_t)i, 1) ^ rol((uint8_t)i, 2) ^ rol((uint8_t)i, 7);
        f1[i] = rol((uint8_t)i, 3) ^ rol((uint8_t)i, 4) ^ rol((uint8_t)i, 6);
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) {
        delta[i] = d;
        d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6));
    }
}

static void schedule(const uint8_t *k, uint8_t *s) {
    for (int i = 0; i < 8; i++) {
        for (int j = 0; j < 8; j++) {
            s[16 * i + j] = (uint8_t)(k[(j - i + 8) % 8] + delta[16 * i + j]);
            s[16 * i + j + 8] = (uint8_t)(k[(j - i + 8) % 8 + 8] + delta[16 * i + j + 8]);
        }
    }
}

static inline void crypt_range(uint8_t *x, const uint8_t *s, int start, int n, int inv) {
    uint8_t x0 = x[0], x1 = x[1], x2 = x[2], x3 = x[3];
    uint8_t x4 = x[4], x5 = x[5], x6 = x[6], x7 = x[7];
    if (inv) {
        for (int t = n - 1; t >= 0; t--) {
            int r = start + t;
            if (r != 31) {
                uint8_t z = x0; x0 = x1; x1 = x2; x2 = x3; x3 = x4; x4 = x5; x5 = x6; x6 = x7; x7 = z;
            }
            const uint8_t *sr = s + 4 * r;
            x1 = (uint8_t)(x1 - (f1[x0] ^ sr[0]));
            x3 ^= (uint8_t)(f0[x2] + sr[1]);
            x5 = (uint8_t)(x5 - (f1[x4] ^ sr[2]));
            x7 ^= (uint8_t)(f0[x6] + sr[3]);
        }
    } else {
        for (int t = 0; t < n; t++) {
            int r = start + t;
            const uint8_t *sr = s + 4 * r;
            x1 = (uint8_t)(x1 + (f1[x0] ^ sr[0]));
            x3 ^= (uint8_t)(f0[x2] + sr[1]);
            x5 = (uint8_t)(x5 + (f1[x4] ^ sr[2]));
            x7 ^= (uint8_t)(f0[x6] + sr[3]);
            if (r != 31) {
                uint8_t z = x7; x7 = x6; x6 = x5; x5 = x4; x4 = x3; x3 = x2; x2 = x1; x1 = x0; x0 = z;
            }
        }
    }
    x[0] = x0; x[1] = x1; x[2] = x2; x[3] = x3;
    x[4] = x4; x[5] = x5; x[6] = x6; x[7] = x7;
}

static inline void crypt_range_compat(uint8_t *x1, uint8_t *x2, const uint8_t *s1, const uint8_t *s2,
                                      int start, int n, int inv, int compat_mode, int *ok_compat) {
    int ok = 1;
    uint8_t a0 = x1[0], a1 = x1[1], a2 = x1[2], a3 = x1[3], a4 = x1[4], a5 = x1[5], a6 = x1[6], a7 = x1[7];
    uint8_t b0 = x2[0], b1 = x2[1], b2 = x2[2], b3 = x2[3], b4 = x2[4], b5 = x2[5], b6 = x2[6], b7 = x2[7];
    for (int t = 0; t < n; t++) {
        int r = inv ? start + n - 1 - t : start + t;
        if (inv && r != 31) {
            uint8_t za = a0; a0 = a1; a1 = a2; a2 = a3; a3 = a4; a4 = a5; a5 = a6; a6 = a7; a7 = za;
            uint8_t zb = b0; b0 = b1; b1 = b2; b2 = b3; b3 = b4; b4 = b5; b5 = b6; b6 = b7; b7 = zb;
        }
        const uint8_t *sr1 = s1 + 4 * r, *sr2 = s2 + 4 * r;
        if (inv) {
            a1 = (uint8_t)(a1 - (f1[a0] ^ sr1[0]));
            a5 = (uint8_t)(a5 - (f1[a4] ^ sr1[2]));
            b1 = (uint8_t)(b1 - (f1[b0] ^ sr2[0]));
            b5 = (uint8_t)(b5 - (f1[b4] ^ sr2[2]));
        } else {
            a1 = (uint8_t)(a1 + (f1[a0] ^ sr1[0]));
            a5 = (uint8_t)(a5 + (f1[a4] ^ sr1[2]));
            b1 = (uint8_t)(b1 + (f1[b0] ^ sr2[0]));
            b5 = (uint8_t)(b5 + (f1[b4] ^ sr2[2]));
        }
        a3 ^= (uint8_t)(f0[a2] + sr1[1]);
        a7 ^= (uint8_t)(f0[a6] + sr1[3]);
        b3 ^= (uint8_t)(f0[b2] + sr2[1]);
        b7 ^= (uint8_t)(f0[b6] + sr2[3]);
        if (!inv && r != 31) {
            uint8_t za = a7; a7 = a6; a6 = a5; a5 = a4; a4 = a3; a3 = a2; a2 = a1; a1 = a0; a0 = za;
            uint8_t zb = b7; b7 = b6; b6 = b5; b5 = b4; b4 = b3; b3 = b2; b2 = b1; b1 = b0; b0 = zb;
        }
        if (compat_mode == 1) {
            if (r == 3) {
                uint8_t d2 = a2 ^ b2;
                uint8_t o = (a0^b0) | (a1^b1) | (a3^b3) | (a4^b4) | (a5^b5) | (a6^b6) | (a7^b7);
                if (o != 0 || (d2 != 0x10 && d2 != 0x30)) ok = 0;
            } else if (r == 5) {
                uint8_t o = (a0^b0) | (a1^b1) | (a2^b2) | (a3^b3) | (a4^b4) | (a5^b5) | (a6^b6) | (a7^b7);
                if (o != 0) ok = 0;
            }
        } else if (compat_mode == 2) {
            if (r == 29) {
                uint8_t d5 = a5 ^ b5;
                uint8_t o = (a0^b0) | (a1^b1) | (a2^b2) | (a3^b3) | (a4^b4) | (a6^b6) | (a7^b7);
                if (o != 0 || d5 != 0xa8) ok = 0;
            } else if (r == 27) {
                uint8_t o = (a0^b0) | (a1^b1) | (a2^b2) | (a3^b3) | (a4^b4) | (a5^b5) | (a6^b6) | (a7^b7);
                if (o != 0) ok = 0;
            }
        }
    }
    x1[0]=a0; x1[1]=a1; x1[2]=a2; x1[3]=a3; x1[4]=a4; x1[5]=a5; x1[6]=a6; x1[7]=a7;
    x2[0]=b0; x2[1]=b1; x2[2]=b2; x2[3]=b3; x2[4]=b4; x2[5]=b5; x2[6]=b6; x2[7]=b7;
    *ok_compat = ok;
}

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static inline uint64_t hash64(uint64_t x) {
    x ^= x >> 30; x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27; x *= UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static inline void u64_to_bytes(uint64_t v, uint8_t *x) {
    for (int j = 0; j < 8; j++) x[j] = (uint8_t)(v >> (8 * j));
}

static inline uint64_t bytes_to_u64(const uint8_t *x) {
    uint64_t v = 0;
    for (int j = 0; j < 8; j++) v |= (uint64_t)x[j] << (8 * j);
    return v;
}

static void sample_wk_key(uint64_t *ks, const uint16_t *wk_counts, const uint8_t *wk_vals, uint8_t *k) {
    u64_to_bytes(splitmix64(ks), k);
    u64_to_bytes(splitmix64(ks), k + 8);
    for (int j = 0; j < 16; j++) {
        uint16_t cnt = wk_counts ? wk_counts[j] : 0;
        if (cnt > 0 && cnt < 256) {
            uint64_t r = splitmix64(ks);
            k[j] = wk_vals[j * 256 + (r % cnt)];
        }
    }
}

#define BLOOM_BITS (1ULL << 29)
#define BLOOM_MASK (BLOOM_BITS - 1ULL)
#define HT_DISC_SZ (1u << 20)
#define HT_DISC_MASK (HT_DISC_SZ - 1u)

typedef struct {
    uint64_t key;
    uint32_t cnt;
    uint8_t used;
} DiscSlot;

typedef struct {
    int tid, nt, start, rounds, inv;
    uint64_t N, M, seed_keys;
    uint64_t din;
    const uint8_t *dk;
    const uint16_t *wk_counts;
    const uint8_t *wk_vals;
    DiscSlot *ht;
} DiscJob;

static void *disc_worker(void *arg) {
    DiscJob *a = (DiscJob *)arg;
    uint64_t *bloom = calloc(BLOOM_BITS >> 6, sizeof(uint64_t));
    DiscSlot *ht = calloc(HT_DISC_SZ, sizeof(DiscSlot));
    a->ht = ht;
    if (!bloom || !ht) { free(bloom); return NULL; }
    uint32_t ht_fill = 0;

    for (uint64_t m = (uint64_t)a->tid; m < a->M; m += (uint64_t)a->nt) {
        uint64_t ks = a->seed_keys ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k0[16], k1[16], s0[128], s1[128];
        sample_wk_key(&ks, a->wk_counts, a->wk_vals, k0);
        for (int j = 0; j < 16; j++) k1[j] = k0[j] ^ a->dk[j];
        schedule(k0, s0);
        schedule(k1, s1);

        uint64_t ds = ks ^ UINT64_C(0x94d049bb133111eb) ^ UINT64_C(0x5555555555555555);
        for (uint64_t i = 0; i < a->N; i++) {
            uint64_t p = splitmix64(&ds);
            uint8_t x1[8], x2[8];
            u64_to_bytes(p, x1);
            u64_to_bytes(p ^ a->din, x2);
            crypt_range(x1, s0, a->start, a->rounds, a->inv);
            crypt_range(x2, s1, a->start, a->rounds, a->inv);
            uint64_t dx = bytes_to_u64(x1) ^ bytes_to_u64(x2);

            uint64_t h1 = hash64(dx ^ UINT64_C(0x1111111111111111));
            uint64_t h2 = hash64(dx ^ UINT64_C(0x2222222222222222));
            uint64_t h3 = hash64(dx ^ UINT64_C(0x3333333333333333));
            uint32_t b1 = (uint32_t)(h1 & BLOOM_MASK);
            uint32_t b2 = (uint32_t)(h2 & BLOOM_MASK);
            uint32_t b3 = (uint32_t)(h3 & BLOOM_MASK);
            int seen = ((bloom[b1 >> 6] >> (b1 & 63)) & 1) &&
                       ((bloom[b2 >> 6] >> (b2 & 63)) & 1) &&
                       ((bloom[b3 >> 6] >> (b3 & 63)) & 1);
            if (!seen) {
                bloom[b1 >> 6] |= UINT64_C(1) << (b1 & 63);
                bloom[b2 >> 6] |= UINT64_C(1) << (b2 & 63);
                bloom[b3 >> 6] |= UINT64_C(1) << (b3 & 63);
            } else {
                uint32_t pos = (uint32_t)(h1 & HT_DISC_MASK);
                while (ht[pos].used && ht[pos].key != dx) {
                    pos = (pos + 1) & HT_DISC_MASK;
                }
                if (!ht[pos].used) {
                    if (ht_fill < (HT_DISC_SZ * 3) / 4) {
                        ht[pos].used = 1;
                        ht[pos].key = dx;
                        ht[pos].cnt = 2;
                        ht_fill++;
                    }
                } else {
                    ht[pos].cnt++;
                }
            }
        }
    }
    free(bloom);
    return NULL;
}

typedef struct {
    uint64_t key;
    uint32_t cnt;
} CandCnt;

static int cmp_cand_cnt(const void *p, const void *q) {
    const CandCnt *a = (const CandCnt *)p, *b = (const CandCnt *)q;
    if (b->cnt != a->cnt) return (b->cnt > a->cnt) ? 1 : -1;
    return (a->key > b->key) ? 1 : ((a->key < b->key) ? -1 : 0);
}

int chull_discover(
    int start, int rounds, int inv, const uint8_t *d_in, const uint8_t *dk,
    const uint16_t *wk_counts, const uint8_t *wk_vals,
    uint64_t N_per_key, uint64_t M_keys, int threads, uint64_t seed_keys,
    uint64_t *out_diffs, uint32_t *out_counts, int max_out
) {
    pthread_once(&once, init_tables);
    if (M_keys < (uint64_t)threads) threads = (int)M_keys;
    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    DiscJob *jobs = calloc((size_t)threads, sizeof(DiscJob));
    uint64_t din = bytes_to_u64(d_in);
    for (int t = 0; t < threads; t++) {
        jobs[t] = (DiscJob){t, threads, start, rounds, inv, N_per_key, M_keys, seed_keys, din, dk, wk_counts, wk_vals, NULL};
        pthread_create(&ts[t], NULL, disc_worker, &jobs[t]);
    }
    for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);

    uint32_t gsz = 1u << 21, gmask = gsz - 1u;
    DiscSlot *ght = calloc(gsz, sizeof(DiscSlot));
    for (int t = 0; t < threads; t++) {
        DiscSlot *ht = jobs[t].ht;
        if (!ht) continue;
        for (uint32_t i = 0; i < HT_DISC_SZ; i++) {
            if (!ht[i].used || ht[i].cnt < 2) continue;
            uint32_t pos = (uint32_t)(hash64(ht[i].key) & gmask);
            while (ght[pos].used && ght[pos].key != ht[i].key) pos = (pos + 1) & gmask;
            if (!ght[pos].used) { ght[pos].used = 1; ght[pos].key = ht[i].key; ght[pos].cnt = ht[i].cnt; }
            else ght[pos].cnt += ht[i].cnt;
        }
        free(ht);
    }
    free(ts); free(jobs);

    CandCnt *arr = malloc(gsz * sizeof(CandCnt));
    int n_arr = 0;
    for (uint32_t i = 0; i < gsz; i++) {
        if (ght[i].used && ght[i].cnt >= 4) {
            arr[n_arr++] = (CandCnt){ght[i].key, ght[i].cnt};
        }
    }
    free(ght);
    qsort(arr, (size_t)n_arr, sizeof(CandCnt), cmp_cand_cnt);
    int ret = (n_arr < max_out) ? n_arr : max_out;
    for (int i = 0; i < ret; i++) {
        out_diffs[i] = arr[i].key;
        out_counts[i] = arr[i].cnt;
    }
    free(arr);
    return ret;
}

#define HT_EX_SZ 4096
#define HT_EX_MASK (HT_EX_SZ - 1)

typedef struct {
    int tid, nt, start, rounds, inv, compat_mode, n_cands;
    uint64_t N, M, seed_keys, stream_salt, din;
    const uint8_t *dk_main, *dk_cross;
    const uint16_t *wk_counts;
    const uint8_t *wk_vals;
    const uint64_t *ht_keys;
    const int16_t *ht_idx;
    uint32_t *out_tot_A, *out_compat_A, *out_tot_B, *out_compat_B;
} ExactLegJob;

static void *exact_leg_worker(void *arg) {
    ExactLegJob *a = (ExactLegJob *)arg;
    int nc = a->n_cands;
    for (uint64_t m = (uint64_t)a->tid; m < a->M; m += (uint64_t)a->nt) {
        uint64_t ks = a->seed_keys ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k0[16], k1[16], k2[16], k3[16], s0[128], s1[128], s2[128], s3[128];
        sample_wk_key(&ks, a->wk_counts, a->wk_vals, k0);
        for (int j = 0; j < 16; j++) {
            k1[j] = k0[j] ^ a->dk_main[j];
            k2[j] = k0[j] ^ a->dk_cross[j];
            k3[j] = k1[j] ^ a->dk_cross[j];
        }
        schedule(k0, s0); schedule(k1, s1); schedule(k2, s2); schedule(k3, s3);

        uint32_t *tA = &a->out_tot_A[m * nc], *cA = &a->out_compat_A[m * nc];
        uint32_t *tB = &a->out_tot_B[m * nc], *cB = &a->out_compat_B[m * nc];

        uint64_t dsA = ks ^ a->stream_salt ^ UINT64_C(0x123456789abcdef0);
        for (uint64_t i = 0; i < a->N; i++) {
            uint64_t p = splitmix64(&dsA);
            uint8_t x1[8], x2[8];
            u64_to_bytes(p, x1); u64_to_bytes(p ^ a->din, x2);
            int ok_c = 1;
            crypt_range_compat(x1, x2, s0, s1, a->start, a->rounds, a->inv, a->compat_mode, &ok_c);
            uint64_t dx = bytes_to_u64(x1) ^ bytes_to_u64(x2);
            uint32_t pos = (uint32_t)(hash64(dx) & HT_EX_MASK);
            while (a->ht_idx[pos] >= 0) {
                if (a->ht_keys[pos] == dx) {
                    int id = a->ht_idx[pos];
                    tA[id]++;
                    if (ok_c) cA[id]++;
                    break;
                }
                pos = (pos + 1) & HT_EX_MASK;
            }
        }

        uint64_t dsB = ks ^ a->stream_salt ^ UINT64_C(0x0fedcba987654321);
        for (uint64_t i = 0; i < a->N; i++) {
            uint64_t p = splitmix64(&dsB);
            uint8_t x1[8], x2[8];
            u64_to_bytes(p, x1); u64_to_bytes(p ^ a->din, x2);
            int ok_c = 1;
            crypt_range_compat(x1, x2, s2, s3, a->start, a->rounds, a->inv, a->compat_mode, &ok_c);
            uint64_t dx = bytes_to_u64(x1) ^ bytes_to_u64(x2);
            uint32_t pos = (uint32_t)(hash64(dx) & HT_EX_MASK);
            while (a->ht_idx[pos] >= 0) {
                if (a->ht_keys[pos] == dx) {
                    int id = a->ht_idx[pos];
                    tB[id]++;
                    if (ok_c) cB[id]++;
                    break;
                }
                pos = (pos + 1) & HT_EX_MASK;
            }
        }
    }
    return NULL;
}

int chull_measure_leg(
    int start, int rounds, int inv, int compat_mode,
    const uint8_t *d_in, const uint8_t *dk_main, const uint8_t *dk_cross,
    const uint16_t *wk_counts, const uint8_t *wk_vals,
    const uint64_t *cands, int n_cands,
    uint64_t N_per_key, uint64_t M_keys, int threads, uint64_t seed_keys, uint64_t stream_salt,
    uint32_t *out_tot_A, uint32_t *out_compat_A, uint32_t *out_tot_B, uint32_t *out_compat_B
) {
    pthread_once(&once, init_tables);
    if (n_cands <= 0 || n_cands > 1024) return -1;
    uint64_t *ht_keys = calloc(HT_EX_SZ, sizeof(uint64_t));
    int16_t *ht_idx = malloc(HT_EX_SZ * sizeof(int16_t));
    for (int i = 0; i < HT_EX_SZ; i++) ht_idx[i] = -1;
    for (int i = 0; i < n_cands; i++) {
        uint32_t pos = (uint32_t)(hash64(cands[i]) & HT_EX_MASK);
        while (ht_idx[pos] >= 0) pos = (pos + 1) & HT_EX_MASK;
        ht_keys[pos] = cands[i];
        ht_idx[pos] = (int16_t)i;
    }

    memset(out_tot_A, 0, (size_t)M_keys * n_cands * sizeof(uint32_t));
    memset(out_compat_A, 0, (size_t)M_keys * n_cands * sizeof(uint32_t));
    memset(out_tot_B, 0, (size_t)M_keys * n_cands * sizeof(uint32_t));
    memset(out_compat_B, 0, (size_t)M_keys * n_cands * sizeof(uint32_t));

    if (M_keys < (uint64_t)threads) threads = (int)M_keys;
    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    ExactLegJob *jobs = calloc((size_t)threads, sizeof(ExactLegJob));
    uint64_t din = bytes_to_u64(d_in);
    for (int t = 0; t < threads; t++) {
        jobs[t] = (ExactLegJob){
            t, threads, start, rounds, inv, compat_mode, n_cands, N_per_key, M_keys, seed_keys, stream_salt, din,
            dk_main, dk_cross, wk_counts, wk_vals, ht_keys, ht_idx,
            out_tot_A, out_compat_A, out_tot_B, out_compat_B
        };
        pthread_create(&ts[t], NULL, exact_leg_worker, &jobs[t]);
    }
    for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
    free(ts); free(jobs); free(ht_keys); free(ht_idx);
    return 0;
}

typedef struct {
    int tid, nt, start, rounds, Ma, Mb, n_pairs;
    const uint64_t *alphas, *betas;
    const int *pair_a, *pair_b;
    const uint32_t *pair_N;
    const uint8_t *dk1, *dk2;
    const uint16_t *wk_counts;
    const uint8_t *wk_vals;
    uint64_t M, seed_keys, salt;
    const uint64_t *ht_keys;
    const int16_t *ht_idx;
    uint32_t *out_diag;
    uint64_t *out_cross;
} BridgeJob;

static void *bridge_worker(void *arg) {
    BridgeJob *a = (BridgeJob *)arg;
    size_t cross_sz = (size_t)a->Ma * (size_t)a->Ma * (size_t)a->Mb;
    uint64_t *loc_cross = calloc(cross_sz, sizeof(uint64_t));

    int *deg = calloc((size_t)a->Ma, sizeof(int));
    for (int p = 0; p < a->n_pairs; p++) deg[a->pair_a[p]]++;
    int *off = calloc((size_t)(a->Ma + 1), sizeof(int));
    for (int i = 0; i < a->Ma; i++) off[i + 1] = off[i] + deg[i];
    int *plist = malloc((size_t)a->n_pairs * sizeof(int));
    int *cur = calloc((size_t)a->Ma, sizeof(int));
    for (int p = 0; p < a->n_pairs; p++) {
        int i = a->pair_a[p];
        plist[off[i] + cur[i]++] = p;
    }
    free(deg); free(cur);

    for (uint64_t m = (uint64_t)a->tid; m < a->M; m += (uint64_t)a->nt) {
        uint64_t ks = a->seed_keys ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k[4][16], s[4][128];
        sample_wk_key(&ks, a->wk_counts, a->wk_vals, k[0]);
        for (int j = 0; j < 16; j++) {
            k[1][j] = k[0][j] ^ a->dk1[j];
            k[2][j] = k[0][j] ^ a->dk2[j];
            k[3][j] = k[1][j] ^ a->dk2[j];
        }
        for (int b = 0; b < 4; b++) schedule(k[b], s[b]);

        uint64_t ds = ks ^ a->salt;
        for (int i = 0; i < a->Ma; i++) {
            int st_p = off[i], en_p = off[i + 1];
            if (st_p == en_p) continue;
            uint32_t max_N = 0;
            for (int q = st_p; q < en_p; q++) {
                uint32_t nv = a->pair_N[plist[q]];
                if (nv > max_N) max_N = nv;
            }
            uint64_t ai = a->alphas[i];
            for (uint32_t it = 0; it < max_N; it++) {
                uint64_t xval = splitmix64(&ds);
                uint8_t y1[8], y2[8];
                u64_to_bytes(xval, y1);
                u64_to_bytes(xval ^ ai, y2);
                crypt_range(y1, s[0], a->start, a->rounds, 0);
                crypt_range(y2, s[1], a->start, a->rounds, 0);
                uint64_t u1 = bytes_to_u64(y1), u2 = bytes_to_u64(y2);

                for (int q = st_p; q < en_p; q++) {
                    int pid = plist[q];
                    if (it >= a->pair_N[pid]) continue;
                    int j = a->pair_b[pid];
                    uint64_t bj = a->betas[j];
                    uint8_t z3[8], z4[8];
                    u64_to_bytes(u1 ^ bj, z3);
                    u64_to_bytes(u2 ^ bj, z4);
                    crypt_range(z3, s[2], a->start, a->rounds, 1);
                    crypt_range(z4, s[3], a->start, a->rounds, 1);
                    uint64_t ret = bytes_to_u64(z3) ^ bytes_to_u64(z4);
                    if (ret == ai) {
                        a->out_diag[m * a->n_pairs + pid]++;
                    } else if (loc_cross) {
                        uint32_t pos = (uint32_t)(hash64(ret) & HT_EX_MASK);
                        while (a->ht_idx[pos] >= 0) {
                            if (a->ht_keys[pos] == ret) {
                                int k_idx = a->ht_idx[pos];
                                loc_cross[((size_t)i * a->Ma + k_idx) * a->Mb + j]++;
                                break;
                            }
                            pos = (pos + 1) & HT_EX_MASK;
                        }
                    }
                }
            }
        }
    }

    if (loc_cross) {
        for (size_t z = 0; z < cross_sz; z++) {
            if (loc_cross[z]) __sync_fetch_and_add(&a->out_cross[z], loc_cross[z]);
        }
        free(loc_cross);
    }
    free(off); free(plist);
    return NULL;
}

int chull_bridge_em(
    int start, int rounds, int Ma, const uint64_t *alphas, int Mb, const uint64_t *betas,
    int n_pairs, const int *pair_a, const int *pair_b, const uint32_t *pair_N,
    const uint8_t *dk1, const uint8_t *dk2, const uint16_t *wk_counts, const uint8_t *wk_vals,
    uint64_t M_keys, int threads, uint64_t seed_keys, uint64_t salt,
    uint32_t *out_diag, uint64_t *out_cross
) {
    pthread_once(&once, init_tables);
    uint64_t *ht_keys = calloc(HT_EX_SZ, sizeof(uint64_t));
    int16_t *ht_idx = malloc(HT_EX_SZ * sizeof(int16_t));
    for (int i = 0; i < HT_EX_SZ; i++) ht_idx[i] = -1;
    for (int i = 0; i < Ma; i++) {
        uint32_t pos = (uint32_t)(hash64(alphas[i]) & HT_EX_MASK);
        while (ht_idx[pos] >= 0) pos = (pos + 1) & HT_EX_MASK;
        ht_keys[pos] = alphas[i];
        ht_idx[pos] = (int16_t)i;
    }

    memset(out_diag, 0, (size_t)M_keys * n_pairs * sizeof(uint32_t));
    memset(out_cross, 0, (size_t)Ma * Ma * Mb * sizeof(uint64_t));
    if (M_keys < (uint64_t)threads) threads = (int)M_keys;
    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    BridgeJob *jobs = calloc((size_t)threads, sizeof(BridgeJob));
    for (int t = 0; t < threads; t++) {
        jobs[t] = (BridgeJob){
            t, threads, start, rounds, Ma, Mb, n_pairs, alphas, betas, pair_a, pair_b, pair_N,
            dk1, dk2, wk_counts, wk_vals, M_keys, seed_keys, salt, ht_keys, ht_idx, out_diag, out_cross
        };
        pthread_create(&ts[t], NULL, bridge_worker, &jobs[t]);
    }
    for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
    free(ts); free(jobs); free(ht_keys); free(ht_idx);
    return 0;
}

typedef struct {
    int tid, nt, start, rounds, Ma, Mb;
    const uint64_t *alphas, *betas;
    const uint8_t *dk1, *dk2;
    const uint16_t *wk_counts;
    const uint8_t *wk_vals;
    uint64_t M, N_per_key, seed_keys;
    uint64_t *out_counts;
} CrossBetaJob;

static void *cross_beta_worker(void *arg) {
    CrossBetaJob *a = (CrossBetaJob *)arg;
    size_t tot = (size_t)a->Ma * a->Mb * a->Mb;
    uint64_t *loc = calloc(tot, sizeof(uint64_t));
    for (uint64_t m = (uint64_t)a->tid; m < a->M; m += (uint64_t)a->nt) {
        uint64_t ks = a->seed_keys ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k[4][16], s[4][128];
        sample_wk_key(&ks, a->wk_counts, a->wk_vals, k[0]);
        for (int j = 0; j < 16; j++) {
            k[1][j] = k[0][j] ^ a->dk1[j];
            k[2][j] = k[0][j] ^ a->dk2[j];
            k[3][j] = k[1][j] ^ a->dk2[j];
        }
        for (int b = 0; b < 4; b++) schedule(k[b], s[b]);
        uint64_t ds = ks ^ UINT64_C(0x777788889999aaaa);
        for (int i = 0; i < a->Ma; i++) {
            uint64_t ai = a->alphas[i];
            for (uint64_t it = 0; it < a->N_per_key; it++) {
                uint64_t xv = splitmix64(&ds);
                uint8_t y1[8], y2[8];
                u64_to_bytes(xv, y1); u64_to_bytes(xv ^ ai, y2);
                crypt_range(y1, s[0], a->start, a->rounds, 0);
                crypt_range(y2, s[1], a->start, a->rounds, 0);
                uint64_t u1 = bytes_to_u64(y1), u2 = bytes_to_u64(y2);
                uint64_t rx3[32], rx4[32];
                for (int j = 0; j < a->Mb; j++) {
                    uint8_t z3[8], z4[8];
                    u64_to_bytes(u1 ^ a->betas[j], z3);
                    u64_to_bytes(u2 ^ a->betas[j], z4);
                    crypt_range(z3, s[2], a->start, a->rounds, 1);
                    crypt_range(z4, s[3], a->start, a->rounds, 1);
                    rx3[j] = bytes_to_u64(z3);
                    rx4[j] = bytes_to_u64(z4);
                }
                for (int j = 0; j < a->Mb; j++) {
                    uint64_t target = rx3[j] ^ ai;
                    for (int l = 0; l < a->Mb; l++) {
                        if (rx4[l] == target) loc[((size_t)i * a->Mb + j) * a->Mb + l]++;
                    }
                }
            }
        }
    }
    for (size_t z = 0; z < tot; z++) if (loc[z]) __sync_fetch_and_add(&a->out_counts[z], loc[z]);
    free(loc);
    return NULL;
}

int chull_cross_beta_em(
    int start, int rounds, int Ma, const uint64_t *alphas, int Mb, const uint64_t *betas,
    const uint8_t *dk1, const uint8_t *dk2, const uint16_t *wk_counts, const uint8_t *wk_vals,
    uint64_t M_keys, uint64_t N_per_key, int threads, uint64_t seed_keys, uint64_t *out_counts
) {
    pthread_once(&once, init_tables);
    if (Mb > 32) return -1;
    memset(out_counts, 0, (size_t)Ma * Mb * Mb * sizeof(uint64_t));
    if (M_keys < (uint64_t)threads) threads = (int)M_keys;
    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    CrossBetaJob *jobs = calloc((size_t)threads, sizeof(CrossBetaJob));
    for (int t = 0; t < threads; t++) {
        jobs[t] = (CrossBetaJob){t, threads, start, rounds, Ma, Mb, alphas, betas, dk1, dk2, wk_counts, wk_vals, M_keys, N_per_key, seed_keys, out_counts};
        pthread_create(&ts[t], NULL, cross_beta_worker, &jobs[t]);
    }
    for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
    free(ts); free(jobs);
    return 0;
}

typedef struct {
    int tid, nt, start, rounds;
    uint64_t dp, db, N_per_key, M, seed_keys;
    const uint8_t *dk1, *dk2;
    const uint16_t *wk_counts;
    const uint8_t *wk_vals;
    uint64_t *out_hits;
} LiveJob;

static void *live_worker(void *arg) {
    LiveJob *a = (LiveJob *)arg;
    for (uint64_t m = (uint64_t)a->tid; m < a->M; m += (uint64_t)a->nt) {
        uint64_t ks = a->seed_keys ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k[4][16], s[4][128];
        sample_wk_key(&ks, a->wk_counts, a->wk_vals, k[0]);
        for (int j = 0; j < 16; j++) {
            k[1][j] = k[0][j] ^ a->dk1[j];
            k[2][j] = k[0][j] ^ a->dk2[j];
            k[3][j] = k[1][j] ^ a->dk2[j];
        }
        for (int b = 0; b < 4; b++) schedule(k[b], s[b]);
        uint64_t ds = ks ^ UINT64_C(0x94d049bb133111eb);
        uint64_t hits = 0;
        for (uint64_t i = 0; i < a->N_per_key; i++) {
            uint64_t pv = splitmix64(&ds);
            uint8_t x1[8], x2[8];
            u64_to_bytes(pv, x1); u64_to_bytes(pv ^ a->dp, x2);
            crypt_range(x1, s[0], a->start, a->rounds, 0);
            crypt_range(x2, s[1], a->start, a->rounds, 0);
            uint8_t y3[8], y4[8];
            u64_to_bytes(bytes_to_u64(x1) ^ a->db, y3);
            u64_to_bytes(bytes_to_u64(x2) ^ a->db, y4);
            crypt_range(y3, s[2], a->start, a->rounds, 1);
            crypt_range(y4, s[3], a->start, a->rounds, 1);
            if ((bytes_to_u64(y3) ^ bytes_to_u64(y4)) == a->dp) hits++;
        }
        a->out_hits[m] = hits;
    }
    return NULL;
}

int chull_live_boom(
    int start, int rounds, const uint8_t *dp, const uint8_t *dk1, const uint8_t *db, const uint8_t *dk2,
    const uint16_t *wk_counts, const uint8_t *wk_vals,
    uint64_t N_per_key, uint64_t M_keys, int threads, uint64_t seed_keys, uint64_t *out_hits
) {
    pthread_once(&once, init_tables);
    memset(out_hits, 0, (size_t)M_keys * sizeof(uint64_t));
    if (M_keys < (uint64_t)threads) threads = (int)M_keys;
    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    LiveJob *jobs = calloc((size_t)threads, sizeof(LiveJob));
    uint64_t dpv = bytes_to_u64(dp), dbv = bytes_to_u64(db);
    for (int t = 0; t < threads; t++) {
        jobs[t] = (LiveJob){t, threads, start, rounds, dpv, dbv, N_per_key, M_keys, seed_keys, dk1, dk2, wk_counts, wk_vals, out_hits};
        pthread_create(&ts[t], NULL, live_worker, &jobs[t]);
    }
    for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
    free(ts); free(jobs);
    return 0;
}

static void radix_sort_u64(uint64_t *arr, uint64_t *tmp, uint64_t n) {
    uint64_t *src = arr, *dst = tmp;
    for (int pass = 0; pass < 8; pass++) {
        uint64_t cnt[256] = {0};
        int sh = pass * 8;
        for (uint64_t i = 0; i < n; i++) cnt[(src[i] >> sh) & 0xff]++;
        uint64_t off = 0;
        for (int b = 0; b < 256; b++) { uint64_t c = cnt[b]; cnt[b] = off; off += c; }
        for (uint64_t i = 0; i < n; i++) {
            uint8_t byte = (uint8_t)((src[i] >> sh) & 0xff);
            dst[cnt[byte]++] = src[i];
        }
        uint64_t *sw = src; src = dst; dst = sw;
    }
}

typedef struct {
    int tid, nt, start, rounds, inv;
    uint64_t N_per_key, M, seed_keys, salt, din, d_known;
    const uint8_t *dk_main, *dk_cross;
    const uint16_t *wk_counts;
    const uint8_t *wk_vals;
    uint64_t *out_tot_coll, *out_known_coll;
} BdayJob;

static void *bday_worker(void *arg) {
    BdayJob *a = (BdayJob *)arg;
    uint64_t n = a->N_per_key;
    uint64_t *bufA = malloc((size_t)n * sizeof(uint64_t));
    uint64_t *bufB = malloc((size_t)n * sizeof(uint64_t));
    uint64_t *tmp = malloc((size_t)n * sizeof(uint64_t));
    if (!bufA || !bufB || !tmp) { free(bufA); free(bufB); free(tmp); return NULL; }

    for (uint64_t m = (uint64_t)a->tid; m < a->M; m += (uint64_t)a->nt) {
        uint64_t ks = a->seed_keys ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k0[16], k1[16], k2[16], k3[16], s0[128], s1[128], s2[128], s3[128];
        sample_wk_key(&ks, a->wk_counts, a->wk_vals, k0);
        for (int j = 0; j < 16; j++) {
            k1[j] = k0[j] ^ a->dk_main[j];
            k2[j] = k0[j] ^ a->dk_cross[j];
            k3[j] = k1[j] ^ a->dk_cross[j];
        }
        schedule(k0, s0); schedule(k1, s1); schedule(k2, s2); schedule(k3, s3);

        uint64_t dsA = ks ^ a->salt ^ UINT64_C(0x13572468ace0bdf9);
        for (uint64_t i = 0; i < n; i++) {
            uint64_t pv = splitmix64(&dsA);
            uint8_t x1[8], x2[8];
            u64_to_bytes(pv, x1); u64_to_bytes(pv ^ a->din, x2);
            crypt_range(x1, s0, a->start, a->rounds, a->inv);
            crypt_range(x2, s1, a->start, a->rounds, a->inv);
            bufA[i] = bytes_to_u64(x1) ^ bytes_to_u64(x2);
        }
        uint64_t dsB = ks ^ a->salt ^ UINT64_C(0xfdb9753102468ace);
        for (uint64_t i = 0; i < n; i++) {
            uint64_t pv = splitmix64(&dsB);
            uint8_t x1[8], x2[8];
            u64_to_bytes(pv, x1); u64_to_bytes(pv ^ a->din, x2);
            crypt_range(x1, s2, a->start, a->rounds, a->inv);
            crypt_range(x2, s3, a->start, a->rounds, a->inv);
            bufB[i] = bytes_to_u64(x1) ^ bytes_to_u64(x2);
        }

        radix_sort_u64(bufA, tmp, n);
        radix_sort_u64(bufB, tmp, n);

        uint64_t ia = 0, ib = 0, tot_c = 0, known_c = 0;
        while (ia < n && ib < n) {
            if (bufA[ia] < bufB[ib]) { ia++; continue; }
            if (bufA[ia] > bufB[ib]) { ib++; continue; }
            uint64_t val = bufA[ia], ca = 0, cb = 0;
            while (ia < n && bufA[ia] == val) { ia++; ca++; }
            while (ib < n && bufB[ib] == val) { ib++; cb++; }
            uint64_t prod = ca * cb;
            tot_c += prod;
            if (val == a->d_known) known_c += prod;
        }
        a->out_tot_coll[m] = tot_c;
        a->out_known_coll[m] = known_c;
    }
    free(bufA); free(bufB); free(tmp);
    return NULL;
}

int chull_birthday_collision(
    int start, int rounds, int inv, const uint8_t *d_in, const uint8_t *d_known,
    const uint8_t *dk_main, const uint8_t *dk_cross,
    const uint16_t *wk_counts, const uint8_t *wk_vals,
    uint64_t N_per_key, uint64_t M_keys, int threads, uint64_t seed_keys, uint64_t salt,
    uint64_t *out_tot_coll, uint64_t *out_known_coll
) {
    pthread_once(&once, init_tables);
    memset(out_tot_coll, 0, (size_t)M_keys * sizeof(uint64_t));
    memset(out_known_coll, 0, (size_t)M_keys * sizeof(uint64_t));
    if (M_keys < (uint64_t)threads) threads = (int)M_keys;
    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    BdayJob *jobs = calloc((size_t)threads, sizeof(BdayJob));
    uint64_t din = bytes_to_u64(d_in), dk_v = bytes_to_u64(d_known);
    for (int t = 0; t < threads; t++) {
        jobs[t] = (BdayJob){t, threads, start, rounds, inv, N_per_key, M_keys, seed_keys, salt, din, dk_v, dk_main, dk_cross, wk_counts, wk_vals, out_tot_coll, out_known_coll};
        pthread_create(&ts[t], NULL, bday_worker, &jobs[t]);
    }
    for (int t = 0; t < threads; t++) pthread_join(ts[t], NULL);
    free(ts); free(jobs);
    return 0;
}
"""


REMOTE_RUNNER_PY = r'''#!/usr/bin/env python3
"""Remote 28-core M3 Ultra C11 execution script for Clustered Boomerang Hull audit."""
import ctypes as C
import json
import math
import time

LIB = C.CDLL("/tmp/hight_chull_eval.so")
u8p = C.POINTER(C.c_uint8)
u16p = C.POINTER(C.c_uint16)
u32p = C.POINTER(C.c_uint32)
u64p = C.POINTER(C.c_uint64)
i32p = C.POINTER(C.c_int)

LIB.chull_discover.argtypes = [C.c_int, C.c_int, C.c_int, u8p, u8p, u16p, u8p, C.c_uint64, C.c_uint64, C.c_int, C.c_uint64, u64p, u32p, C.c_int]
LIB.chull_discover.restype = C.c_int
LIB.chull_measure_leg.argtypes = [C.c_int, C.c_int, C.c_int, C.c_int, u8p, u8p, u8p, u16p, u8p, u64p, C.c_int, C.c_uint64, C.c_uint64, C.c_int, C.c_uint64, C.c_uint64, u32p, u32p, u32p, u32p]
LIB.chull_measure_leg.restype = C.c_int
LIB.chull_bridge_em.argtypes = [C.c_int, C.c_int, C.c_int, u64p, C.c_int, u64p, C.c_int, i32p, i32p, u32p, u8p, u8p, u16p, u8p, C.c_uint64, C.c_int, C.c_uint64, C.c_uint64, u32p, u64p]
LIB.chull_bridge_em.restype = C.c_int
LIB.chull_cross_beta_em.argtypes = [C.c_int, C.c_int, C.c_int, u64p, C.c_int, u64p, u8p, u8p, u16p, u8p, C.c_uint64, C.c_uint64, C.c_int, C.c_uint64, u64p]
LIB.chull_cross_beta_em.restype = C.c_int
LIB.chull_live_boom.argtypes = [C.c_int, C.c_int, u8p, u8p, u8p, u8p, u16p, u8p, C.c_uint64, C.c_uint64, C.c_int, C.c_uint64, u64p]
LIB.chull_live_boom.restype = C.c_int
LIB.chull_birthday_collision.argtypes = [C.c_int, C.c_int, C.c_int, u8p, u8p, u8p, u8p, u16p, u8p, C.c_uint64, C.c_uint64, C.c_int, C.c_uint64, C.c_uint64, u64p, u64p]
LIB.chull_birthday_collision.restype = C.c_int


def to_u8(arr):
    return (C.c_uint8 * len(arr))(*arr)


def bytes_to_u64(b):
    return sum((b[j] & 0xff) << (8 * j) for j in range(8))


def u64_to_hexbytes(v):
    return [hex((v >> (8 * j)) & 0xff) for j in range(8)]


def build_wk(valid_sets):
    wk_c = (C.c_uint16 * 16)()
    wk_v = (C.c_uint8 * (16 * 256))()
    for k_str, lst in valid_sets.items():
        j = int(k_str)
        wk_c[j] = len(lst)
        for i, v in enumerate(lst):
            wk_v[j * 256 + i] = v
    return wk_c, wk_v


def run_disc_and_measure(st, r, inv, compat_mode, din_bytes, dkm, dkc, wk_c, wk_v, force_val, N_disc, N_meas, M_K, THR, seed_keys, salt, max_cands=128):
    din = to_u8(din_bytes)
    od = (C.c_uint64 * 512)()
    oc = (C.c_uint32 * 512)()
    nf = LIB.chull_discover(st, r, inv, din, dkm, wk_c, wk_v, N_disc, M_K, THR, seed_keys, od, oc, 512)
    cands = [force_val] + [int(od[i]) for i in range(nf) if int(od[i]) != force_val]
    cands = cands[:max_cands]
    nc = len(cands)
    tA = (C.c_uint32 * (M_K * nc))()
    cA = (C.c_uint32 * (M_K * nc))()
    tB = (C.c_uint32 * (M_K * nc))()
    cB = (C.c_uint32 * (M_K * nc))()
    LIB.chull_measure_leg(
        st, r, inv, compat_mode, din, dkm, dkc, wk_c, wk_v,
        (C.c_uint64 * nc)(*cands), nc, N_meas, M_K, THR, seed_keys, salt,
        tA, cA, tB, cB,
    )
    rows = []
    for idx in range(nc):
        pA = [tA[m * nc + idx] / N_meas for m in range(M_K)]
        pB = [tB[m * nc + idx] / N_meas for m in range(M_K)]
        pcA = [cA[m * nc + idx] / N_meas for m in range(M_K)]
        pcB = [cB[m * nc + idx] / N_meas for m in range(M_K)]
        rows.append(dict(
            diff_u64=cands[idx],
            diff_hex=u64_to_hexbytes(cands[idx]),
            mean_pA=sum(pA) / M_K,
            mean_pB=sum(pB) / M_K,
            mean_compatA=sum(pcA) / M_K,
            mean_compatB=sum(pcB) / M_K,
            pA=pA, pB=pB, pcA=pcA, pcB=pcB,
        ))
    return [rows[0]] + sorted(rows[1:], key=lambda x: -(x["mean_pA"] * x["mean_pB"]))


def eval_clustered_interval(s0, m0, m1, s1, compat_e0, compat_e1, dT_bytes, dB_bytes, dmk1, dmk2, wk_c, wk_v, force_a, force_b, N_disc, N_meas, pq2_cut, M_K, THR, seed_keys, salt_base):
    t0 = time.perf_counter()
    a_rows = run_disc_and_measure(s0, m0 - s0, 0, compat_e0, dT_bytes, dmk1, dmk2, wk_c, wk_v, force_a, N_disc, N_meas, M_K, THR, seed_keys, salt_base + 1)
    b_rows = run_disc_and_measure(m1, s1 - m1, 1, compat_e1, dB_bytes, dmk2, dmk1, wk_c, wk_v, force_b, N_disc, N_meas, M_K, THR, seed_keys, salt_base + 2)
    Ma, Mb = len(a_rows), len(b_rows)

    pa, pb, pN = [], [], []
    for i in range(Ma):
        if a_rows[i]["mean_pA"] == 0 and a_rows[i]["mean_pB"] == 0:
            continue
        for j in range(Mb):
            if b_rows[j]["mean_pA"] == 0 and b_rows[j]["mean_pB"] == 0:
                continue
            pq2 = (a_rows[i]["mean_pA"] * a_rows[i]["mean_pB"]) * (b_rows[j]["mean_pA"] * b_rows[j]["mean_pB"])
            if (i == 0 and j == 0) or pq2 >= pq2_cut:
                pa.append(i)
                pb.append(j)
                pN.append((1 << 14) if pq2 >= pq2_cut * (2.0 ** 12) else (1 << 11))
    npairs = len(pa)
    diag = (C.c_uint32 * (M_K * npairs))()
    cross = (C.c_uint64 * (Ma * Ma * Mb))()
    LIB.chull_bridge_em(
        m0, m1 - m0, Ma, (C.c_uint64 * Ma)(*[r["diff_u64"] for r in a_rows]),
        Mb, (C.c_uint64 * Mb)(*[r["diff_u64"] for r in b_rows]),
        npairs, (C.c_int * npairs)(*pa), (C.c_int * npairs)(*pb), (C.c_uint32 * npairs)(*pN),
        dmk1, dmk2, wk_c, wk_v, M_K, THR, seed_keys, salt_base + 3, diag, cross,
    )

    p_single = p_sym_pk = p_sym_mf = p_compat_pk = p_cross_a = 0.0
    p_single_compat = 0.0
    bridges = []
    for pid in range(npairs):
        i, j, nq = pa[pid], pb[pid], pN[pid]
        rm_k = [diag[m * npairs + pid] / nq for m in range(M_K)]
        rm_mean = sum(rm_k) / M_K
        v_pk = sum(a_rows[i]["pA"][m] * a_rows[i]["pB"][m] * rm_k[m] * b_rows[j]["pA"][m] * b_rows[j]["pB"][m] for m in range(M_K)) / M_K
        v_cp = sum(a_rows[i]["pcA"][m] * a_rows[i]["pcB"][m] * rm_k[m] * b_rows[j]["pcA"][m] * b_rows[j]["pcB"][m] for m in range(M_K)) / M_K
        v_mf = (a_rows[i]["mean_pA"] * a_rows[i]["mean_pB"]) * rm_mean * (b_rows[j]["mean_pA"] * b_rows[j]["mean_pB"])
        p_sym_pk += v_pk
        p_compat_pk += v_cp
        p_sym_mf += v_mf
        if i == 0 and j == 0:
            p_single = v_pk
            p_single_compat = v_cp
        if v_pk > 0:
            bridges.append(dict(
                a_idx=i, b_idx=j,
                alpha_hex=a_rows[i]["diff_hex"],
                beta_hex=b_rows[j]["diff_hex"],
                p0_mean=a_rows[i]["mean_pA"],
                p1_mean=b_rows[j]["mean_pA"],
                rM_mean=rm_mean,
                contrib_per_key=v_pk,
                contrib_compat=v_cp,
            ))
        for k in range(Ma):
            if k == i:
                continue
            cc = cross[(i * Ma + k) * Mb + j]
            if cc > 0:
                p_cross_a += (a_rows[i]["mean_pA"] * a_rows[k]["mean_pB"]) * (cc / (M_K * nq)) * (b_rows[j]["mean_pA"] * b_rows[j]["mean_pB"])

    Ma16, Mb16 = min(16, Ma), min(16, Mb)
    cb_cnts = (C.c_uint64 * (Ma16 * Mb16 * Mb16))()
    LIB.chull_cross_beta_em(
        m0, m1 - m0, Ma16, (C.c_uint64 * Ma16)(*[r["diff_u64"] for r in a_rows[:Ma16]]),
        Mb16, (C.c_uint64 * Mb16)(*[r["diff_u64"] for r in b_rows[:Mb16]]),
        dmk1, dmk2, wk_c, wk_v, M_K, 1 << 11, THR, seed_keys, cb_cnts,
    )
    p_cross_b = 0.0
    for i in range(Ma16):
        for j in range(Mb16):
            for l in range(Mb16):
                if j == l:
                    continue
                cc = cb_cnts[(i * Mb16 + j) * Mb16 + l]
                if cc > 0:
                    p_cross_b += (a_rows[i]["mean_pA"] * a_rows[i]["mean_pB"]) * (cc / (M_K * (1 << 11))) * (b_rows[j]["mean_pA"] * b_rows[l]["mean_pB"])

    p_tot = p_sym_pk + p_cross_a + p_cross_b
    compat_frac = (p_compat_pk / p_sym_pk) if p_sym_pk > 0 else 0.0
    p_tot_compat = p_tot * compat_frac if p_tot > 0 else 0.0
    bridges.sort(key=lambda x: -x["contrib_per_key"])
    for br in bridges:
        br["frac_pct"] = round(100.0 * br["contrib_per_key"] / p_sym_pk, 4) if p_sym_pk > 0 else 0.0

    dt = round(time.perf_counter() - t0, 2)
    return dict(
        window=f"[{s0},{s1})",
        split=f"[{s0},{m0})+[{m0},{m1})+[{m1},{s1})",
        Ma_discovered=Ma,
        Mb_discovered=Mb,
        bridge_pairs_evaluated=npairs,
        top_alphas=[dict(
            idx=i, diff_hex=r["diff_hex"],
            mean_pA=r["mean_pA"], mean_pB=r["mean_pB"],
            minus_log2=round(-math.log2(r["mean_pA"]), 4) if r["mean_pA"] > 0 else None,
            compat_frac_pct=round(100.0 * r["mean_compatA"] / r["mean_pA"], 2) if r["mean_pA"] > 0 else None,
        ) for i, r in enumerate(a_rows[:12])],
        top_betas=[dict(
            idx=j, diff_hex=r["diff_hex"],
            mean_pA=r["mean_pA"], mean_pB=r["mean_pB"],
            minus_log2=round(-math.log2(r["mean_pA"]), 4) if r["mean_pA"] > 0 else None,
            compat_frac_pct=round(100.0 * r["mean_compatA"] / r["mean_pA"], 2) if r["mean_pA"] > 0 else None,
        ) for j, r in enumerate(b_rows[:12])],
        single_bridge=dict(
            prob=p_single,
            minus_log2=round(-math.log2(p_single), 4) if p_single > 0 else None,
            compat_prob=p_single_compat,
            compat_minus_log2=round(-math.log2(p_single_compat), 4) if p_single_compat > 0 else None,
        ),
        clustered_sym_per_key=dict(
            prob=p_sym_pk,
            minus_log2=round(-math.log2(p_sym_pk), 4) if p_sym_pk > 0 else None,
            ratio_over_single=round(p_sym_pk / p_single, 5) if p_single > 0 else None,
        ),
        clustered_sym_mean_field=dict(
            prob=p_sym_mf,
            minus_log2=round(-math.log2(p_sym_mf), 4) if p_sym_mf > 0 else None,
            ratio_over_single=round(p_sym_mf / p_single, 5) if p_single > 0 else None,
        ),
        cross_alpha_prob=p_cross_a,
        cross_beta_prob=p_cross_b,
        clustered_total=dict(
            prob=p_tot,
            minus_log2=round(-math.log2(p_tot), 4) if p_tot > 0 else None,
            ratio_over_single=round(p_tot / p_single, 5) if p_single > 0 else None,
            gain_bits=round(math.log2(p_tot / p_single), 5) if p_single > 0 else None,
        ),
        clustered_compat=dict(
            prob=p_tot_compat,
            minus_log2=round(-math.log2(p_tot_compat), 4) if p_tot_compat > 0 else None,
            compat_frac_pct=round(100.0 * compat_frac, 3),
        ),
        top_bridges=bridges[:12],
        elapsed_seconds=dt,
    )


def run_bday(st, r, inv, din_b, dkn_b, dkm, dkc, wk_c, wk_v, N_bd, M_K, THR, seed_keys, salt):
    tot_c = (C.c_uint64 * M_K)()
    kn_c = (C.c_uint64 * M_K)()
    t0 = time.perf_counter()
    LIB.chull_birthday_collision(
        st, r, inv, to_u8(din_b), to_u8(dkn_b), dkm, dkc, wk_c, wk_v,
        N_bd, M_K, THR, seed_keys, salt, tot_c, kn_c,
    )
    tc = sum(int(tot_c[m]) for m in range(M_K))
    kc = sum(int(kn_c[m]) for m in range(M_K))
    denom = M_K * (N_bd * N_bd)
    return dict(
        window=f"[{st},{st+r})",
        inv=inv,
        total_pairs_per_side=M_K * N_bd,
        tot_collisions=tc,
        known_collisions=kc,
        R_col_sumP2_over_P0_sq=round(tc / kc, 6) if kc > 0 else None,
        tot_minus_log2=round(-math.log2(tc / denom), 4) if tc > 0 else None,
        known_minus_log2=round(-math.log2(kc / denom), 4) if kc > 0 else None,
        elapsed_seconds=round(time.perf_counter() - t0, 2),
    )


def run_live(st, r, dp_b, db_b, dmk1, dmk2, wk_c, wk_v, n_pow, M_K, THR, seed_keys):
    n_pk = 1 << n_pow
    lh = (C.c_uint64 * M_K)()
    t0 = time.perf_counter()
    LIB.chull_live_boom(st, r, to_u8(dp_b), dmk1, to_u8(db_b), dmk2, wk_c, wk_v, n_pk, M_K, THR, seed_keys, lh)
    hits = sum(int(lh[m]) for m in range(M_K))
    tot = M_K * n_pk
    p = hits / tot
    return dict(
        window=f"[{st},{st+r})",
        rounds=r,
        hits=hits,
        total=tot,
        M_keys=M_K,
        nz_keys=sum(1 for m in range(M_K) if int(lh[m]) > 0),
        prob=p,
        minus_log2=round(-math.log2(p), 4) if hits > 0 else None,
        seconds=round(time.perf_counter() - t0, 2),
    )


def main():
    t_all = time.perf_counter()
    cfg = json.loads(open("/tmp/hight_chull_cfg.json").read())
    M_K = 256
    THR = 28
    SEED_K = 0x20261201aabbccdd
    dmk1 = to_u8(cfg["dmk1"])
    zero8 = [0] * 8
    beta0 = [0, 0, 0, 0, 0, 0, 0, 0x98]
    beta0_u64 = 0x98 << 56

    out = {"configs": {}, "cross_validations": {}}

    for idx, c in enumerate(cfg["configs"]):
        name = c["name"]
        dmk2 = to_u8(c["dmk2"])
        wk_c, wk_v = build_wk(c["valid_sets"])
        salt = 0x1000 * (idx + 1)
        print(f"[Remote] Running 29r clustered hull for {name} (wk={c['wk_bits']:.4f}b)...", flush=True)
        res_29 = eval_clustered_interval(
            2, 15, 19, 31, 1, 2, zero8, zero8, dmk1, dmk2, wk_c, wk_v, 0, beta0_u64,
            1 << 21, 1 << 21, 2.0 ** (-76), M_K, THR, SEED_K, salt,
        )
        bday_e0 = run_bday(2, 13, 0, zero8, zero8, dmk1, dmk2, wk_c, wk_v, 1 << 20, M_K, THR, SEED_K, salt + 50)
        bday_e1 = run_bday(19, 12, 1, zero8, beta0, dmk2, dmk1, wk_c, wk_v, 1 << 20, M_K, THR, SEED_K, salt + 60)

        entry = dict(
            name=name,
            dmk2_15_hex=hex(c["dmk2"][15]),
            wk_bits=c["wk_bits"],
            subset_log2=round(128.0 - c["wk_bits"], 4),
            clustered_29r=res_29,
            birthday_2_64_E0=bday_e0,
            birthday_2_64_E1=bday_e1,
        )

        if idx == 0:
            # Forward vs backward bijection verification on E1 [19, 31)
            tA = (C.c_uint32 * M_K)(); cA = (C.c_uint32 * M_K)()
            tB = (C.c_uint32 * M_K)(); cB = (C.c_uint32 * M_K)()
            LIB.chull_measure_leg(19, 12, 0, 0, to_u8(beta0), dmk2, dmk1, wk_c, wk_v, (C.c_uint64 * 1)(0), 1, 1 << 20, M_K, THR, SEED_K, 0x4444, tA, cA, tB, cB)
            pf = sum(int(tA[m]) for m in range(M_K)) / (M_K * (1 << 20))
            LIB.chull_measure_leg(19, 12, 1, 0, to_u8(zero8), dmk2, dmk1, wk_c, wk_v, (C.c_uint64 * 1)(beta0_u64), 1, 1 << 20, M_K, THR, SEED_K, 0x4445, tA, cA, tB, cB)
            pb = sum(int(tA[m]) for m in range(M_K)) / (M_K * (1 << 20))
            entry["bijection_E1_fwd_vs_bwd"] = dict(
                fwd_beta0_to_0_prob=pf, fwd_minus_log2=round(-math.log2(pf), 4),
                bwd_0_to_beta0_prob=pb, bwd_minus_log2=round(-math.log2(pb), 4),
                rel_diff_pct=round(100.0 * abs(pf - pb) / pf, 3),
            )
            # Split sensitivity m0 = 14, 15, 16 against beta0
            splits = {}
            for m0 in (14, 15, 16):
                a_s = run_disc_and_measure(2, m0 - 2, 0, 0, zero8, dmk1, dmk2, wk_c, wk_v, 0, 1 << 19, 1 << 20, M_K, THR, SEED_K, 0x500 + m0, max_cands=64)
                nc = len(a_s)
                pa_s = list(range(nc)); pb_s = [0] * nc; pN_s = [1 << 12] * nc
                diag_s = (C.c_uint32 * (M_K * nc))()
                cross_s = (C.c_uint64 * (nc * nc))()
                LIB.chull_bridge_em(
                    m0, 19 - m0, nc, (C.c_uint64 * nc)(*[x["diff_u64"] for x in a_s]),
                    1, (C.c_uint64 * 1)(beta0_u64), nc, (C.c_int * nc)(*pa_s), (C.c_int * nc)(*pb_s), (C.c_uint32 * nc)(*pN_s),
                    dmk1, dmk2, wk_c, wk_v, M_K, THR, SEED_K, 0x600 + m0, diag_s, cross_s,
                )
                sym_s = sum(
                    sum(a_s[i]["pA"][m] * a_s[i]["pB"][m] * (diag_s[m * nc + i] / (1 << 12)) for m in range(M_K)) / M_K
                    for i in range(nc)
                )
                cross_a_s = 0.0
                for i in range(nc):
                    for k in range(nc):
                        if k != i and cross_s[i * nc + k] > 0:
                            cross_a_s += a_s[i]["mean_pA"] * a_s[k]["mean_pB"] * (cross_s[i * nc + k] / (M_K * (1 << 12)))
                splits[f"m0={m0}"] = dict(
                    Ma=nc,
                    E0_sym_with_EM_prob=sym_s,
                    E0_sym_with_EM_minus_log2=round(-math.log2(sym_s), 4) if sym_s > 0 else None,
                    cross_alpha_prob=cross_a_s,
                    total_minus_log2=round(-math.log2(sym_s + cross_a_s), 4) if (sym_s + cross_a_s) > 0 else None,
                )
            entry["split_sensitivity_m0_to_beta0"] = splits

        out["configs"][name] = entry
        print(
            f"[Remote] {name}: single=-{res_29['single_bridge']['minus_log2']}b, "
            f"clustered=-{res_29['clustered_total']['minus_log2']}b (ratio={res_29['clustered_total']['ratio_over_single']}x), "
            f"compat={res_29['clustered_compat']['compat_frac_pct']}%, "
            f"bday R_E0={bday_e0['R_col_sumP2_over_P0_sq']}x R_E1={bday_e1['R_col_sumP2_over_P0_sq']}x",
            flush=True,
        )

    # Cross-validations on 16-round [6, 22), [8, 24), and 18-round [6, 24)
    c0 = cfg["configs"][0]
    dmk2_0 = to_u8(c0["dmk2"])
    wk_c0, wk_v0 = build_wk(c0["valid_sets"])

    c1 = cfg["configs"][1]
    dmk2_1 = to_u8(c1["dmk2"])
    wk_c1, wk_v1 = build_wk(c1["valid_sets"])

    # 1. [6, 22) on baseline 0x58 (2^31 quartets!)
    print("[Remote] Cross-val 1/4: 16r [6, 22) baseline 0x58 (2^31 live)...", flush=True)
    cl_6_22 = eval_clustered_interval(6, 15, 19, 22, 0, 0, zero8, zero8, dmk1, dmk2_0, wk_c0, wk_v0, 0, beta0_u64, 1 << 19, 1 << 20, 2.0 ** (-42), M_K, THR, SEED_K, 0x7000)
    lv_6_22 = run_live(6, 16, zero8, zero8, dmk1, dmk2_0, wk_c0, wk_v0, 23, M_K, THR, SEED_K) # 2^31 quartets
    out["cross_validations"]["16r_6_22_0x58"] = dict(clustered=cl_6_22, live=lv_6_22)
    print(f"[Remote]   -> hits={lv_6_22['hits']}/{lv_6_22['total']} (-{lv_6_22['minus_log2']}b vs clus -{cl_6_22['clustered_total']['minus_log2']}b) in {lv_6_22['seconds']}s", flush=True)

    # 2. [6, 22) on upgraded 0xe8 (2^30 quartets!)
    print("[Remote] Cross-val 2/4: 16r [6, 22) upgraded 0xe8 (2^30 live)...", flush=True)
    cl_6_22_e8 = eval_clustered_interval(6, 15, 19, 22, 0, 0, zero8, zero8, dmk1, dmk2_1, wk_c1, wk_v1, 0, beta0_u64, 1 << 19, 1 << 20, 2.0 ** (-42), M_K, THR, SEED_K, 0x7100)
    lv_6_22_e8 = run_live(6, 16, zero8, zero8, dmk1, dmk2_1, wk_c1, wk_v1, 22, M_K, THR, SEED_K) # 2^30 quartets
    out["cross_validations"]["16r_6_22_0xe8"] = dict(clustered=cl_6_22_e8, live=lv_6_22_e8)
    print(f"[Remote]   -> hits={lv_6_22_e8['hits']}/{lv_6_22_e8['total']} (-{lv_6_22_e8['minus_log2']}b vs clus -{cl_6_22_e8['clustered_total']['minus_log2']}b) in {lv_6_22_e8['seconds']}s", flush=True)

    # 3. [8, 24) on baseline 0x58 (2^30 quartets -> ~35-46 hits!)
    print("[Remote] Cross-val 3/4: 16r [8, 24) baseline 0x58 (2^30 live)...", flush=True)
    dp_8 = [0, 0, 0, 0, 0x70, 0, 0, 0]
    db_24 = [0, 0, 0xa8, 0, 0, 0, 0, 0]
    cl_8_24 = eval_clustered_interval(8, 15, 19, 24, 0, 0, dp_8, db_24, dmk1, dmk2_0, wk_c0, wk_v0, 0, beta0_u64, 1 << 19, 1 << 20, 2.0 ** (-42), M_K, THR, SEED_K, 0x7200)
    lv_8_24 = run_live(8, 16, dp_8, db_24, dmk1, dmk2_0, wk_c0, wk_v0, 22, M_K, THR, SEED_K)
    out["cross_validations"]["16r_8_24_0x58"] = dict(clustered=cl_8_24, live=lv_8_24)
    print(f"[Remote]   -> hits={lv_8_24['hits']}/{lv_8_24['total']} (-{lv_8_24['minus_log2']}b vs clus -{cl_8_24['clustered_total']['minus_log2']}b) in {lv_8_24['seconds']}s", flush=True)

    # 4. 18-step [6, 24) on baseline 0x58 (2^31 quartets!)
    print("[Remote] Cross-val 4/4: 18r [6, 24) baseline 0x58 (2^31 live)...", flush=True)
    cl_6_24 = eval_clustered_interval(6, 15, 19, 24, 0, 0, zero8, db_24, dmk1, dmk2_0, wk_c0, wk_v0, 0, beta0_u64, 1 << 19, 1 << 20, 2.0 ** (-50), M_K, THR, SEED_K, 0x7300)
    lv_6_24 = run_live(6, 18, zero8, db_24, dmk1, dmk2_0, wk_c0, wk_v0, 23, M_K, THR, SEED_K) # 2^31 quartets
    out["cross_validations"]["18r_6_24_0x58"] = dict(clustered=cl_6_24, live=lv_6_24)
    print(f"[Remote]   -> hits={lv_6_24['hits']}/{lv_6_24['total']} (-{lv_6_24['minus_log2']}b vs clus -{cl_6_24['clustered_total']['minus_log2']}b) in {lv_6_24['seconds']}s", flush=True)

    out["remote_elapsed_seconds"] = round(time.perf_counter() - t_all, 2)
    open("/tmp/hight_chull_remote_out.json", "w").write(json.dumps(out, indent=2) + "\n")
    print(f"[Remote] Complete in {out['remote_elapsed_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
'''


def poisson_tail(lam, tau):
    if lam > 50.0:
        return 1.0
    s = 0.0
    term = math.exp(-lam)
    for k in range(tau):
        s += term
        term *= lam / (k + 1)
    return max(0.0, min(1.0, 1.0 - s))


def compute_unified_32r_bounds(p_boom, wk_bits, bot_info, vs_dict):
    """Exact stage-by-stage unified 5.0 MB adaptive boomerang & CP-rectangle complexity."""
    vs_sizes = {int(k): len(v) for k, v in vs_dict.items()}
    # Outer 6B: MK[0, 3, 4, 12, 15, 2], with MK[2] unconstrained (256) and 1-bit MSB ambiguity
    g_top5 = vs_sizes[0] * vs_sizes[4] * vs_sizes[12] * vs_sizes[3] * vs_sizes[15]
    outer_space = (g_top5 * 256.0) / 2.0
    outer_eff_classes = outer_space / 168.0
    g_top4_no15 = vs_sizes[0] * vs_sizes[4] * vs_sizes[12] * vs_sizes[3]
    bot_k2 = 256.0 * vs_sizes[15]
    rem_wk_bits = 128.0 - wk_bits - math.log2(outer_space)
    wk_scale = 2.0 ** (rem_wk_bits - (128.0 - 24.6076825772 - math.log2(117440512.0)))

    top_map = {e["k"]: e["coverage"] for e in bot_info["top_diff_coverage"]}
    s_max_k3 = 0.99 * (2.0 ** 64.0) * p_boom * (top_map[3] ** 2) / 3.0
    s_max_k5 = 0.99 * (2.0 ** 64.0) * p_boom * (top_map[5] ** 2) / 5.0
    s_max_k9 = 0.99 * (2.0 ** 64.0) * p_boom * (top_map[9] ** 2) / 9.0
    configs = [
        ("top3_smax", 3, top_map[3], round(min(1.60, s_max_k3), 4)),
        ("top5_smax", 5, top_map[5], round(min(1.60, s_max_k5), 4)),
        ("top5_s1.40", 5, top_map[5], 1.40),
        ("top5_s1.50", 5, top_map[5], 1.50),
        ("top5_s1.60", 5, top_map[5], 1.60),
        ("top9_smax", 9, top_map[9], round(min(1.55, s_max_k9), 4)),
    ]

    adaptive = {}
    for label, k, cum, s in configs:
        N = s / (p_boom * cum * cum)
        D_max = k * N
        dmax_ok = (D_max < (2.0 ** 64.0))
        D_tot = (2.0 + 2.0 * k) * N
        mem_blocks = k * (2 ** 16)
        mem_mb = (mem_blocks * 16.0) / (1024.0 * 1024.0)
        n_structs = N / (2.0 ** 16)
        coll_per_struct = (k * (2.0 ** 16)) ** 2 * (2.0 ** (-48))
        total_coll = n_structs * coll_per_struct
        fp_per_class = total_coll * ((cum / k) ** 2) * (2.0 ** (-32))

        rows = []
        for tau in (1, 2, 3, 4):
            np_pairs = 2 * tau
            p_succ = poisson_tail(s, tau)
            p_fa = poisson_tail(fp_per_class, tau)
            exp_false_outer = p_fa * outer_eff_classes
            n_classes = 1.0 + exp_false_outer

            T1 = D_tot
            T3 = total_coll * (bot_k2 / 2.0) * (cum / k) * (g_top4_no15 / 2.0) * (2.0 / 32.0)
            T_B1 = n_classes * (6.0 * 1572864.0 * 1.5 / 128.0)
            p_any_mk8 = 1.0 - (1.0 - (0.25 ** np_pairs)) ** 256
            T_T1a = n_classes * 12.0 * 24.0 * 256.0 * p_any_mk8 * (2.0 ** 18)
            surv_t1a_no4 = n_classes * 12.0 * 1572864.0 * (0.25 ** np_pairs) * (2.0 ** 32) * ((3.0 / 32.0) ** np_pairs) + 12.0 * 32.0
            T_T1b = surv_t1a_no4 * (7.0 * 256.0 * 16.0 / 32.0)

            false_15b = exp_false_outer * 168.0 * (24.0 * (2.0 ** 64)) * wk_scale * ((5.0 / 512.0) ** np_pairs)
            true_15b = 168.0 * (24.0 * (2.0 ** 64)) * wk_scale * ((5.0 / 512.0) ** np_pairs)
            T_B2 = (false_15b + true_15b) / 32.0
            T4 = (false_15b * (0.25 ** np_pairs) + max(1.0, true_15b * (0.25 ** np_pairs))) * 256.0
            T_tot = T1 + T3 + T_B1 + T_T1a + T_T1b + T_B2 + T4

            rows.append(dict(
                tau=tau, np_pairs=np_pairs, p_success=round(p_succ, 4),
                exp_false_outer_classes=round(exp_false_outer, 2),
                log2_T1_queries=round(math.log2(T1), 4),
                log2_T3_top_filter=round(math.log2(T3), 4),
                log2_T4_with_B2_r27=round(math.log2(T4), 4),
                log2_T_total_with_B2_r27=round(math.log2(T_tot), 4),
            ))

        adaptive[label] = dict(
            k_shifts=k, cum_coverage=cum, s=s,
            log2_D_K0_K1=round(math.log2(N), 4),
            log2_D_K2_K3=round(math.log2(D_max), 4),
            D_max_lt_2_64=dmax_ok,
            log2_D_total=round(math.log2(D_tot), 4),
            log2_M_blocks=round(math.log2(mem_blocks), 2),
            memory_MB=round(mem_mb, 2),
            memory_le_5MB=(mem_mb <= 5.0),
            fp_per_outer_class=round(fp_per_class, 4),
            SNR=round(s / fp_per_class, 2),
            tau_rows=rows,
        )
    return adaptive


def main():
    t0 = time.perf_counter()
    fl = json.loads(FLAGSHIP_JSON.read_text())
    dmk1 = fl["E0"]["dmk"]
    dmk2_58 = fl["E1"]["dmk"]
    vs_e0 = {int(k): v for k, v in fl["E0"]["valid_sets"].items()}
    vs_58 = {**vs_e0, **{int(k): v for k, v in fl["E1"]["valid_sets"].items()}}
    wk_58 = sum(8.0 - math.log2(len(v)) for v in vs_58.values())

    dmk2_e8 = list(dmk2_58)
    dmk2_e8[15] = 0xe8
    vs1_e8_24, _ = compute_exact_weak_key_sets(19, 13, dmk2_e8, fl["E1"]["dsk"], [])
    vs_e8_24 = {**vs_e0, **vs1_e8_24}
    wk_e8_24 = sum(8.0 - math.log2(len(v)) for v in vs_e8_24.values())

    cfg = dict(
        dmk1=dmk1,
        configs=[
            dict(name="baseline_0x58_2_103.39", dmk2=dmk2_58, valid_sets={str(k): v for k, v in vs_58.items()}, wk_bits=wk_58),
            dict(name="upgraded_0xe8_2_104.98", dmk2=dmk2_e8, valid_sets={str(k): v for k, v in vs_e8_24.items()}, wk_bits=wk_e8_24),
        ],
    )
    LOCAL_C_PATH.write_text(CHULL_C_SRC)
    LOCAL_RUNNER_PATH.write_text(REMOTE_RUNNER_PY)
    LOCAL_CFG_PATH.write_text(json.dumps(cfg))

    subprocess.run(
        ["scp", *SSH_OPTS, str(LOCAL_C_PATH), str(LOCAL_RUNNER_PATH), str(LOCAL_CFG_PATH), f"{REMOTE_HOST}:/tmp/"],
        check=True,
    )
    subprocess.run(
        [
            "ssh", *SSH_OPTS, REMOTE_HOST,
            "cc -O3 -Wall -Wextra -shared -fPIC /tmp/hight_chull_eval.c -o /tmp/hight_chull_eval.so -lpthread -lm && python3 -u /tmp/hight_chull_remote_runner.py",
        ],
        check=True,
    )
    subprocess.run(
        ["scp", *SSH_OPTS, f"{REMOTE_HOST}:/tmp/hight_chull_remote_out.json", str(LOCAL_REMOTE_OUT_PATH)],
        check=True,
    )
    remote_res = json.loads(LOCAL_REMOTE_OUT_PATH.read_text())

    # Local outer boundary verification & unified 5.0 MB complexity tables
    rng = random.Random(20261201)
    updated_complexity = {}
    for c in cfg["configs"]:
        name = c["name"]
        r_cfg = remote_res["configs"][name]
        doms = [vs_58.get(i, list(range(256))) if "0x58" in name else vs_e8_24.get(i, list(range(256))) for i in range(16)]
        bot_info = outer_boundary_pair_ref(rng, "bottom", 31, [0] * 8, c["dmk2"], doms, n_pairs=5000)

        p_sing = r_cfg["clustered_29r"]["single_bridge"]["prob"]
        p_clus = r_cfg["clustered_29r"]["clustered_total"]["prob"]
        p_comp = r_cfg["clustered_29r"]["clustered_compat"]["prob"]
        vs_cur = vs_58 if "0x58" in name else vs_e8_24

        updated_complexity[name] = dict(
            bot_outer_audit=dict(
                zB=bot_info["z_count"], fixB=bot_info["fixed_count"],
                uniq_diffs=bot_info["empirical_unique_diffs"],
                top_diff_coverage=bot_info["top_diff_coverage"],
            ),
            single_bridge_5mb=compute_unified_32r_bounds(p_sing, c["wk_bits"], bot_info, vs_cur),
            clustered_total_5mb=compute_unified_32r_bounds(p_clus, c["wk_bits"], bot_info, vs_cur),
            clustered_compat_5mb=compute_unified_32r_bounds(p_comp, c["wk_bits"], bot_info, vs_cur),
        )

    # Enrich cross-validations with Wilson 95% CI on ratio_live / pred_clustered
    for xk, xv in remote_res["cross_validations"].items():
        lv = xv["live"]
        cl = xv["clustered"]
        pred_tot = cl["clustered_total"]["prob"]
        pred_sgl = cl["single_bridge"]["prob"]
        lo, hi = wilson_ci(lv["hits"], lv["total"])
        xv["comparison"] = dict(
            live_prob=lv["prob"],
            live_minus_log2=lv["minus_log2"],
            live_wilson95=[lo, hi],
            pred_single_minus_log2=cl["single_bridge"]["minus_log2"],
            pred_clustered_minus_log2=cl["clustered_total"]["minus_log2"],
            ratio_live_over_clustered=round(lv["prob"] / pred_tot, 4) if pred_tot > 0 else None,
            ratio_wilson95=[round(lo / pred_tot, 4), round(hi / pred_tot, 4)] if pred_tot > 0 else None,
            ratio_live_over_single=round(lv["prob"] / pred_sgl, 4) if pred_sgl > 0 else None,
            within_95_ci=(lo <= pred_tot <= hi),
        )

    c_58 = remote_res["configs"]["baseline_0x58_2_103.39"]
    c_e8 = remote_res["configs"]["upgraded_0xe8_2_104.98"]

    def summarize_cfg(c_remote, comp_dict):
        t5s = comp_dict["clustered_compat_5mb"]["top5_smax"]
        t56 = comp_dict["clustered_compat_5mb"]["top5_s1.60"]
        t9s = comp_dict["clustered_compat_5mb"]["top9_smax"]
        return dict(
            subset_log2=c_remote["subset_log2"],
            single_bridge_minus_log2=c_remote["clustered_29r"]["single_bridge"]["minus_log2"],
            clustered_total_minus_log2=c_remote["clustered_29r"]["clustered_total"]["minus_log2"],
            clustered_compat_minus_log2=c_remote["clustered_29r"]["clustered_compat"]["minus_log2"],
            ratio_clustered_over_single=c_remote["clustered_29r"]["clustered_total"]["ratio_over_single"],
            gain_bits=c_remote["clustered_29r"]["clustered_total"]["gain_bits"],
            compat_frac_pct=c_remote["clustered_29r"]["clustered_compat"]["compat_frac_pct"],
            bday_2_64_R_E0=c_remote["birthday_2_64_E0"]["R_col_sumP2_over_P0_sq"],
            bday_2_64_R_E1=c_remote["birthday_2_64_E1"]["R_col_sumP2_over_P0_sq"],
            unified_top5_smax=dict(
                s=t5s["s"], memory_MB=t5s["memory_MB"],
                log2_D_K0_K1=t5s["log2_D_K0_K1"], log2_D_K2_K3=t5s["log2_D_K2_K3"],
                D_max_lt_2_64=t5s["D_max_lt_2_64"], log2_D_total=t5s["log2_D_total"],
                tau2=t5s["tau_rows"][1],
            ),
            unified_top5_s1_60=dict(
                s=t56["s"], memory_MB=t56["memory_MB"],
                log2_D_K2_K3=t56["log2_D_K2_K3"], D_max_lt_2_64=t56["D_max_lt_2_64"],
                log2_D_total=t56["log2_D_total"], tau2=t56["tau_rows"][1],
            ),
            unified_top9_smax=dict(
                s=t9s["s"], memory_MB=t9s["memory_MB"],
                log2_D_K0_K1=t9s["log2_D_K0_K1"], log2_D_K2_K3=t9s["log2_D_K2_K3"],
                D_max_lt_2_64=t9s["D_max_lt_2_64"], log2_D_total=t9s["log2_D_total"],
                tau2=t9s["tau_rows"][1],
            ),
        )

    report = dict(
        cipher="ISO/IEC 18033-3 HIGHT (full 32 rounds, [2, 31) = 2+29+1)",
        total_elapsed_seconds=round(time.perf_counter() - t0, 2),
        remote_host=REMOTE_HOST,
        remote_cores=28,
        summary=dict(
            baseline_0x58=summarize_cfg(c_58, updated_complexity["baseline_0x58_2_103.39"]),
            upgraded_0xe8=summarize_cfg(c_e8, updated_complexity["upgraded_0xe8_2_104.98"]),
            cross_validation_summary={k: v["comparison"] for k, v in remote_res["cross_validations"].items()},
        ),
        configurations=remote_res["configs"],
        cross_validations=remote_res["cross_validations"],
        updated_unified_5mb_complexity=updated_complexity,
    )

    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n[DONE] Saved full report to {OUT_JSON} in {report['total_elapsed_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
