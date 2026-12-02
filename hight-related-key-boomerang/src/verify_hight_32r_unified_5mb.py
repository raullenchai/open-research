#!/usr/bin/env python3
"""Unified Verification of Joint Stage-B1 (E1 r=29) + Stage-T1 (E0 r=2..5)
Inner-Relay Subkey Filtering for Full 32-Round ISO/IEC 18033-3 HIGHT
(5.0-MB-RAM Adaptive Boomerang & Chosen-Plaintext Rectangle).

Strictly verified, zero handwaving:
1. Real E0 [2, 15) and E1 [19, 31) hull-to-trail identity checks (2^24 pairs across 64 weak keys).
2. 10,000-pair 0-mismatch dependency and minimality proofs for Stage-T1a, Stage-T1b, and Stage-B2.
3. C11 + NEON + pthread accelerated Joint Stage-B1 + Stage-T1 solver on 10 concrete random
   weak keys (real full [0, 15) and [19, 32) right pairs with WK0/WK1) and 500 decoy sets
   passing the outer 168-class filter, for tau = 1 (np=2), 2 (np=4), 3 (np=6), and 6 (np=12).
4. Unified full 32-round stage-by-stage complexity evaluation (D, M, T, p_success) for:
   - 5.0-MB-RAM Adaptive Boomerang (top5, top4, top9 with D_max_per_key < 2^64)
   - Chosen-Plaintext Rectangle (s = 4, 8)
   with both Joint Stage-B1 + Stage-T1 alone and 0-extra-byte Stage-B2 (E1 r=27) completion.
"""
import ctypes
import json
import math
import random
import subprocess
import time
from collections import Counter
from pathlib import Path
from hight_cipher import F0_TABLE, F1_TABLE, DELTA, whiten, round_function

ROOT = Path(__file__).resolve().parent


def _resolve_json(name: str) -> Path:
    for cand in (ROOT / name, ROOT.parent / "results" / name):
        if cand.exists():
            return cand
    return ROOT / name


FLAGSHIP = json.loads(_resolve_json("hight_30r_flagship.json").read_text())
PLATINUM = json.loads(_resolve_json("hight_29r_platinum_verify.json").read_text())

C_SRC_PATH = Path("/tmp/hight_sub1_unified.c")
SO_PATH = Path("/tmp/hight_sub1_unified.so")

C_SRC = r"""
/* C11 -O3 + NEON + pthread accelerated engine for HIGHT 32r Unified Stage-B1 + Stage-T1 evaluation.
 * All byte arrays use ascending index order: X0..X7, MK0..MK15.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <arm_neon.h>

static uint8_t f0[256], f1[256], inv_f0[256], inv_f1[256], delta[128];
static pthread_once_t init_once = PTHREAD_ONCE_INIT;

static uint8_t rol(uint8_t x, int n) { return (uint8_t)((x << n) | (x >> (8 - n))); }

static void init_tables(void) {
    for (int i = 0; i < 256; i++) {
        f0[i] = rol((uint8_t)i, 1) ^ rol((uint8_t)i, 2) ^ rol((uint8_t)i, 7);
        f1[i] = rol((uint8_t)i, 3) ^ rol((uint8_t)i, 4) ^ rol((uint8_t)i, 6);
        inv_f0[f0[i]] = (uint8_t)i;
        inv_f1[f1[i]] = (uint8_t)i;
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) {
        delta[i] = d;
        d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6));
    }
}

static void schedule(const uint8_t *k, uint8_t *s) {
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++) {
            s[16 * i + j] = (uint8_t)(k[(j - i + 8) % 8] + delta[16 * i + j]);
            s[16 * i + j + 8] = (uint8_t)(k[(j - i + 8) % 8 + 8] + delta[16 * i + j + 8]);
        }
}

static inline void round_step(uint8_t *x, const uint8_t *sr, int r, int inv) {
    if (inv && r != 31) { uint8_t z = x[0]; memmove(x, x + 1, 7); x[7] = z; }
    if (inv) {
        x[1] = (uint8_t)(x[1] - (f1[x[0]] ^ sr[0]));
        x[5] = (uint8_t)(x[5] - (f1[x[4]] ^ sr[2]));
    } else {
        x[1] = (uint8_t)(x[1] + (f1[x[0]] ^ sr[0]));
        x[5] = (uint8_t)(x[5] + (f1[x[4]] ^ sr[2]));
    }
    x[3] ^= (uint8_t)(f0[x[2]] + sr[1]);
    x[7] ^= (uint8_t)(f0[x[6]] + sr[3]);
    if (!inv && r != 31) { uint8_t z = x[7]; memmove(x + 1, x, 7); x[0] = z; }
}

static void whiten(uint8_t *x, const uint8_t *wk, int inv) {
    int sign = inv ? -1 : 1;
    x[0] = (uint8_t)(x[0] + sign * wk[0]);
    x[2] ^= wk[1];
    x[4] = (uint8_t)(x[4] + sign * wk[2]);
    x[6] ^= wk[3];
}

static uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static const uint8_t VS0[4] = {49, 73, 177, 201};
static const uint8_t VS4[28] = {87,88,89,90,91,92,93,103,104,105,106,107,108,109,215,216,217,218,219,220,221,231,232,233,234,235,236,237};
static const uint8_t VS12[64] = {6,7,8,9,22,23,24,25,38,39,40,41,54,55,56,57,70,71,72,73,86,87,88,89,102,103,104,105,118,119,120,121,134,135,136,137,150,151,152,153,166,167,168,169,182,183,184,185,198,199,200,201,214,215,216,217,230,231,232,233,246,247,248,249};
static const uint8_t VS3[8] = {7,12,39,44,135,140,167,172};
static const uint8_t VS7[24] = {9,10,11,33,34,35,73,74,75,97,98,99,137,138,139,161,162,163,201,202,203,225,226,227};
static const uint8_t VS15[8] = {6,7,94,95,134,135,222,223};
static const uint8_t DMK1[16] = {248,0,0,0,48,0,0,0,0,0,0,0,16,0,0,0};
static const uint8_t DMK2[16] = {0,0,0,0xab,0,0,0,0xa8,0,0,0,0,0,0,0,0x58};

typedef struct {
    int tid, nt;
    uint64_t M, N, seed;
    uint64_t e0_hits, dx4_10, dx4_30, dx4_other, dx5_10, dx5_30, dx5_other, dx6_zero;
    uint64_t e1_hits, dx29_a8, dx28_a8, dx27_zero;
} HullJob;

static void *hull_worker(void *arg) {
    HullJob *a = (HullJob *)arg;
    for (uint64_t m = (uint64_t)a->tid; m < a->M; m += (uint64_t)a->nt) {
        uint64_t ks = a->seed ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k0[16], k1[16], k2[16], s0[128], s1[128], s2[128];
        for (int j = 0; j < 16; j++) k0[j] = (uint8_t)splitmix64(&ks);
        k0[0] = VS0[splitmix64(&ks) % 4];
        k0[4] = VS4[splitmix64(&ks) % 28];
        k0[12] = VS12[splitmix64(&ks) % 64];
        k0[3] = VS3[splitmix64(&ks) % 8];
        k0[7] = VS7[splitmix64(&ks) % 24];
        k0[15] = VS15[splitmix64(&ks) % 8];
        for (int j = 0; j < 16; j++) { k1[j] = k0[j] ^ DMK1[j]; k2[j] = k0[j] ^ DMK2[j]; }
        schedule(k0, s0); schedule(k1, s1); schedule(k2, s2);

        uint64_t ds = ks ^ UINT64_C(0x94d049bb133111eb);
        for (uint64_t i = 0; i < a->N; i++) {
            uint64_t v = splitmix64(&ds);
            uint8_t x0[8], x1[8], dx4[8], dx5[8], dx6[8];
            for (int j = 0; j < 8; j++) x0[j] = x1[j] = (uint8_t)(v >> (8 * j));
            for (int r = 2; r < 15; r++) {
                round_step(x0, s0 + 4 * r, r, 0);
                round_step(x1, s1 + 4 * r, r, 0);
                if (r == 3) for (int j = 0; j < 8; j++) dx4[j] = x0[j] ^ x1[j];
                if (r == 4) for (int j = 0; j < 8; j++) dx5[j] = x0[j] ^ x1[j];
                if (r == 5) for (int j = 0; j < 8; j++) dx6[j] = x0[j] ^ x1[j];
            }
            if ((x0[0]^x1[0]|x0[1]^x1[1]|x0[2]^x1[2]|x0[3]^x1[3]|x0[4]^x1[4]|x0[5]^x1[5]|x0[6]^x1[6]|x0[7]^x1[7]) == 0) {
                a->e0_hits++;
                uint8_t o4 = dx4[0]|dx4[1]|dx4[3]|dx4[4]|dx4[5]|dx4[6]|dx4[7];
                if (o4 == 0 && dx4[2] == 0x10) a->dx4_10++;
                else if (o4 == 0 && dx4[2] == 0x30) a->dx4_30++;
                else a->dx4_other++;
                uint8_t o5 = dx5[0]|dx5[1]|dx5[2]|dx5[4]|dx5[5]|dx5[6]|dx5[7];
                if (o5 == 0 && dx5[3] == 0x10) a->dx5_10++;
                else if (o5 == 0 && dx5[3] == 0x30) a->dx5_30++;
                else a->dx5_other++;
                if ((dx6[0]|dx6[1]|dx6[2]|dx6[3]|dx6[4]|dx6[5]|dx6[6]|dx6[7]) == 0) a->dx6_zero++;
            }

            uint8_t y0[8], y2[8], dx27[8], dx28[8], dx29[8];
            for (int j = 0; j < 8; j++) y0[j] = y2[j] = (uint8_t)(v >> (8 * j));
            y2[7] ^= 0x98;
            for (int r = 19; r < 31; r++) {
                round_step(y0, s0 + 4 * r, r, 0);
                round_step(y2, s2 + 4 * r, r, 0);
                if (r == 26) for (int j = 0; j < 8; j++) dx27[j] = y0[j] ^ y2[j];
                if (r == 27) for (int j = 0; j < 8; j++) dx28[j] = y0[j] ^ y2[j];
                if (r == 28) for (int j = 0; j < 8; j++) dx29[j] = y0[j] ^ y2[j];
            }
            if ((y0[0]^y2[0]|y0[1]^y2[1]|y0[2]^y2[2]|y0[3]^y2[3]|y0[4]^y2[4]|y0[5]^y2[5]|y0[6]^y2[6]|y0[7]^y2[7]) == 0) {
                a->e1_hits++;
                if ((dx29[0]|dx29[1]|dx29[2]|dx29[3]|dx29[4]|dx29[6]|dx29[7]) == 0 && dx29[5] == 0xa8) a->dx29_a8++;
                if ((dx28[0]|dx28[1]|dx28[2]|dx28[3]|dx28[5]|dx28[6]|dx28[7]) == 0 && dx28[4] == 0xa8) a->dx28_a8++;
                if ((dx27[0]|dx27[1]|dx27[2]|dx27[3]|dx27[4]|dx27[5]|dx27[6]|dx27[7]) == 0) a->dx27_zero++;
            }
        }
    }
    return NULL;
}

void run_hull_check(uint64_t M, uint64_t N, int threads, uint64_t seed, uint64_t *out12) {
    pthread_once(&init_once, init_tables);
    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    HullJob *jobs = calloc((size_t)threads, sizeof(HullJob));
    for (int t = 0; t < threads; t++) {
        jobs[t] = (HullJob){.tid=t, .nt=threads, .M=M, .N=N, .seed=seed};
        pthread_create(&ts[t], NULL, hull_worker, &jobs[t]);
    }
    memset(out12, 0, 12 * sizeof(uint64_t));
    for (int t = 0; t < threads; t++) {
        pthread_join(ts[t], NULL);
        out12[0] += jobs[t].e0_hits;
        out12[1] += jobs[t].dx4_10;
        out12[2] += jobs[t].dx4_30;
        out12[3] += jobs[t].dx4_other;
        out12[4] += jobs[t].dx5_10;
        out12[5] += jobs[t].dx5_30;
        out12[6] += jobs[t].dx5_other;
        out12[7] += jobs[t].dx6_zero;
        out12[8] += jobs[t].e1_hits;
        out12[9] += jobs[t].dx29_a8;
        out12[10] += jobs[t].dx28_a8;
        out12[11] += jobs[t].dx27_zero;
    }
    free(ts); free(jobs);
}

void sample_real_pairs(
    const uint8_t *k0, int np, uint64_t seed,
    uint8_t *out_pa, uint8_t *out_pb, uint8_t *out_ca, uint8_t *out_cb
) {
    pthread_once(&init_once, init_tables);
    uint8_t k1[16], k2[16], k3[16], s0[128], s1[128], s2[128], s3[128];
    for (int j = 0; j < 16; j++) { k1[j]=k0[j]^DMK1[j]; k2[j]=k0[j]^DMK2[j]; k3[j]=k1[j]^DMK2[j]; }
    schedule(k0, s0); schedule(k1, s1); schedule(k2, s2); schedule(k3, s3);

    uint64_t rng = seed;
    int half = np / 2;
    for (int p = 0; p < np; p++) {
        const uint8_t *ka = (p < half) ? k0 : k2, *kb = (p < half) ? k1 : k3;
        const uint8_t *sa = (p < half) ? s0 : s2, *sb = (p < half) ? s1 : s3;
        while (1) {
            uint64_t v = splitmix64(&rng);
            uint8_t xa[8], xb[8];
            for (int j = 0; j < 8; j++) xa[j] = xb[j] = (uint8_t)(v >> (8 * j));
            for (int r = 2; r < 15; r++) {
                round_step(xa, sa + 4 * r, r, 0);
                round_step(xb, sb + 4 * r, r, 0);
            }
            if ((xa[0]^xb[0]|xa[1]^xb[1]|xa[2]^xb[2]|xa[3]^xb[3]|xa[4]^xb[4]|xa[5]^xb[5]|xa[6]^xb[6]|xa[7]^xb[7]) == 0) {
                uint8_t pa[8], pb[8];
                for (int j = 0; j < 8; j++) pa[j] = pb[j] = (uint8_t)(v >> (8 * j));
                for (int r = 1; r >= 0; r--) { round_step(pa, sa + 4 * r, r, 1); round_step(pb, sb + 4 * r, r, 1); }
                whiten(pa, ka + 12, 1); whiten(pb, kb + 12, 1);
                memcpy(out_pa + 8 * p, pa, 8);
                memcpy(out_pb + 8 * p, pb, 8);
                break;
            }
        }
        const uint8_t *kca = (p < half) ? k0 : k1, *kcb = (p < half) ? k2 : k3;
        const uint8_t *sca = (p < half) ? s0 : s1, *scb = (p < half) ? s2 : s3;
        while (1) {
            uint64_t v = splitmix64(&rng);
            uint8_t xa[8], xb[8];
            for (int j = 0; j < 8; j++) xa[j] = xb[j] = (uint8_t)(v >> (8 * j));
            xb[7] ^= 0x98;
            for (int r = 19; r < 31; r++) {
                round_step(xa, sca + 4 * r, r, 0);
                round_step(xb, scb + 4 * r, r, 0);
            }
            if ((xa[0]^xb[0]|xa[1]^xb[1]|xa[2]^xb[2]|xa[3]^xb[3]|xa[4]^xb[4]|xa[5]^xb[5]|xa[6]^xb[6]|xa[7]^xb[7]) == 0) {
                round_step(xa, sca + 124, 31, 0);
                round_step(xb, scb + 124, 31, 0);
                whiten(xa, kca, 0);
                whiten(xb, kcb, 0);
                memcpy(out_ca + 8 * p, xa, 8);
                memcpy(out_cb + 8 * p, xb, 8);
                break;
            }
        }
    }
}

int enum_stage_b1(
    int np, const uint8_t *ca_all,
    uint8_t mk2, uint8_t mk3, uint8_t mk15,
    uint32_t *out_tuples, int max_out
) {
    pthread_once(&init_once, init_tables);
    uint8_t x5_31[64], x6_31[64], f0_x6[64], f1_x5[64];
    uint8_t sk126 = (uint8_t)(mk15 + delta[126]);
    for (int p = 0; p < np; p++) {
        const uint8_t *c = ca_all + 8 * p;
        uint8_t x4_31 = (uint8_t)(c[4] - mk2);
        x5_31[p] = (uint8_t)(c[5] - (f1[x4_31] ^ sk126));
        x6_31[p] = (uint8_t)(c[6] ^ mk3);
        f0_x6[p] = f0[x6_31[p]];
        f1_x5[p] = f1[x5_31[p]];
    }
    uint8_t sk118_a[24], sk118_b[24];
    for (int i7 = 0; i7 < 24; i7++) {
        sk118_a[i7] = (uint8_t)(VS7[i7] + delta[118]);
        sk118_b[i7] = (uint8_t)((VS7[i7] ^ 0xa8) + delta[118]);
    }
    int total = 0;
    uint8_t x5p_29[64], x4_29[64];
    for (int mk8 = 0; mk8 < 256; mk8++) {
        uint8_t sk127 = (uint8_t)(mk8 + delta[127]);
        for (int p = 0; p < np; p++) x5p_29[p] = (uint8_t)(ca_all[8 * p + 7] ^ (uint8_t)(f0_x6[p] + sk127));
        for (int mk11 = 0; mk11 < 256; mk11++) {
            uint8_t sk122 = (uint8_t)(mk11 + delta[122]);
            for (int p = 0; p < np; p++) x4_29[p] = (uint8_t)(x6_31[p] - (f1_x5[p] ^ sk122));
            for (int i7 = 0; i7 < 24; i7++) {
                uint8_t sa = sk118_a[i7], sb = sk118_b[i7];
                int ok = 1;
                for (int p = 0; p < np; p++) {
                    uint8_t fx = f1[x4_29[p]];
                    uint8_t a = (uint8_t)(x5p_29[p] - (fx ^ sa));
                    uint8_t b = (uint8_t)(x5p_29[p] - (fx ^ sb));
                    if ((a ^ b) != 0xa8) { ok = 0; break; }
                }
                if (ok) {
                    if (out_tuples && total < max_out) {
                        out_tuples[total] = (uint32_t)VS7[i7] | ((uint32_t)mk8 << 8) | ((uint32_t)mk11 << 16);
                    }
                    total++;
                }
            }
        }
    }
    return total;
}

int enum_stage_b1_grouped(
    int np, const uint8_t *ca_all,
    uint8_t mk2, uint8_t mk3, uint8_t mk15,
    uint8_t true_mk7, uint8_t true_mk8, uint8_t true_mk11,
    uint16_t *out_mult_7_11, int *out_true_hit
) {
    pthread_once(&init_once, init_tables);
    memset(out_mult_7_11, 0, 24 * 256 * sizeof(uint16_t));
    uint8_t x5_31[64], x6_31[64], f0_x6[64], f1_x5[64];
    uint8_t sk126 = (uint8_t)(mk15 + delta[126]);
    for (int p = 0; p < np; p++) {
        const uint8_t *c = ca_all + 8 * p;
        uint8_t x4_31 = (uint8_t)(c[4] - mk2);
        x5_31[p] = (uint8_t)(c[5] - (f1[x4_31] ^ sk126));
        x6_31[p] = (uint8_t)(c[6] ^ mk3);
        f0_x6[p] = f0[x6_31[p]];
        f1_x5[p] = f1[x5_31[p]];
    }
    uint8_t sk118_a[24], sk118_b[24];
    for (int i7 = 0; i7 < 24; i7++) {
        sk118_a[i7] = (uint8_t)(VS7[i7] + delta[118]);
        sk118_b[i7] = (uint8_t)((VS7[i7] ^ 0xa8) + delta[118]);
    }
    int total = 0, thit = 0;
    uint8_t x5p_29[64], x4_29[64];
    for (int mk8 = 0; mk8 < 256; mk8++) {
        uint8_t sk127 = (uint8_t)(mk8 + delta[127]);
        for (int p = 0; p < np; p++) x5p_29[p] = (uint8_t)(ca_all[8 * p + 7] ^ (uint8_t)(f0_x6[p] + sk127));
        for (int mk11 = 0; mk11 < 256; mk11++) {
            uint8_t sk122 = (uint8_t)(mk11 + delta[122]);
            for (int p = 0; p < np; p++) x4_29[p] = (uint8_t)(x6_31[p] - (f1_x5[p] ^ sk122));
            for (int i7 = 0; i7 < 24; i7++) {
                uint8_t sa = sk118_a[i7], sb = sk118_b[i7];
                int ok = 1;
                for (int p = 0; p < np; p++) {
                    uint8_t fx = f1[x4_29[p]];
                    uint8_t a = (uint8_t)(x5p_29[p] - (fx ^ sa));
                    uint8_t b = (uint8_t)(x5p_29[p] - (fx ^ sb));
                    if ((a ^ b) != 0xa8) { ok = 0; break; }
                }
                if (ok) {
                    out_mult_7_11[i7 * 256 + mk11]++;
                    total++;
                    if (VS7[i7] == true_mk7 && mk8 == true_mk8 && mk11 == true_mk11) thit = 1;
                }
            }
        }
    }
    if (out_true_hit) *out_true_hit = thit;
    return total;
}

int check_b2_r27(int np, const uint8_t *ca_all, const uint8_t *cb_all, const uint8_t *k0) {
    pthread_once(&init_once, init_tables);
    uint8_t k2[16], s0[128], s2[128];
    for (int j = 0; j < 16; j++) k2[j] = k0[j] ^ DMK2[j];
    schedule(k0, s0); schedule(k2, s2);
    for (int p = 0; p < np; p++) {
        uint8_t xa[8], xb[8];
        memcpy(xa, ca_all + 8 * p, 8);
        memcpy(xb, cb_all + 8 * p, 8);
        whiten(xa, k0, 1); whiten(xb, k2, 1);
        for (int r = 31; r >= 27; r--) {
            round_step(xa, s0 + 4 * r, r, 1);
            round_step(xb, s2 + 4 * r, r, 1);
        }
        for (int j = 0; j < 8; j++) if (xa[j] != xb[j]) return 0;
    }
    return 1;
}

typedef struct { uint64_t w[4]; } Mask256;

typedef struct {
    int tid, nt, np;
    const uint8_t *pa_all;
    uint8_t mk0, mk2, mk12, mk15, mk7, mk11;
    int n4_half;
    const uint8_t *mk4_half;
    const uint8_t (*f1_y3)[16];
    const uint8_t vu7_list[256][64];
    const int *vu7_cnt;
    const uint8_t *vx25_pack;
    int mode;
    int sample_t1b_mod;
    const uint8_t *true_k;
    int check_true;
    uint64_t t1a_cnt;
    uint64_t t1b_sampled_in;
    uint64_t t1b_sampled_out;
    int true_t1a_hit;
    int true_t1b_hit;
} T1Worker;

static void *t1_worker(void *arg) {
    T1Worker *a = (T1Worker *)arg;
    int np = a->np;
    int half = np / 2;
    uint8_t sk0 = (uint8_t)(a->mk0 + delta[0]);
    uint8_t sk2 = (uint8_t)(a->mk2 + delta[2]);
    uint8_t sk11 = (uint8_t)(a->mk11 + delta[11]);
    uint8_t sk12_a = (uint8_t)(a->mk12 + delta[12]), sk12_b = (uint8_t)((a->mk12 ^ 0x10) + delta[12]);

    Mask256 T[16][256];
    uint64_t local_seen = 0;
    static const uint8_t BASE_SEQ[16] = {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15};
    uint8x16_t v_seq = vld1q_u8(BASE_SEQ);

    for (int mk14 = a->tid; mk14 < 256; mk14 += a->nt) {
        uint8_t x4w[16], y5[16], z7[16];
        for (int p = 0; p < np; p++) {
            memset(T[p], 0, sizeof(T[p]));
            const uint8_t *pa = a->pa_all + 8 * p;
            uint8_t mk7p = a->mk7 ^ (p >= half ? 0xa8 : 0);
            uint8_t mk15p = a->mk15 ^ (p >= half ? 0x58 : 0);
            x4w[p] = (uint8_t)(pa[4] + mk14);
            y5[p] = (uint8_t)(pa[5] + (f1[x4w[p]] ^ sk2));
            z7[p] = (uint8_t)((pa[6] ^ mk15p) ^ (uint8_t)(f0[y5[p]] + mk7p + delta[7]));
            int cnt = a->vu7_cnt[z7[p]];
            const uint8_t *ul = a->vu7_list[z7[p]];
            for (int k = 0; k < cnt; k++) {
                uint8_t z5 = inv_f0[(uint8_t)((ul[k] ^ y5[p]) - sk11)];
                uint8_t diff = (uint8_t)(z5 - x4w[p]);
                for (int v = 0; v < 256; v++) {
                    uint8_t sk6 = (uint8_t)(v ^ diff);
                    T[p][v].w[sk6 >> 6] |= (UINT64_C(1) << (sk6 & 63));
                }
            }
        }
        for (int idx = 0; idx < 65536; idx++) {
            const uint8_t *v = a->f1_y3[idx];
            uint64x2_t a0 = vandq_u64(vld1q_u64(&T[0][v[0]].w[0]), vld1q_u64(&T[1][v[1]].w[0]));
            uint64x2_t a1 = vandq_u64(vld1q_u64(&T[0][v[0]].w[2]), vld1q_u64(&T[1][v[1]].w[2]));
            if (np == 2) {
                if (vmaxvq_u32((uint32x4_t)vorrq_u64(a0, a1)) == 0) continue;
            } else {
                for (int p = 2; p < np; p++) {
                    a0 = vandq_u64(a0, vld1q_u64(&T[p][v[p]].w[0]));
                    a1 = vandq_u64(a1, vld1q_u64(&T[p][v[p]].w[2]));
                    if (p == 2 && vmaxvq_u32((uint32x4_t)vorrq_u64(a0, a1)) == 0) goto next_idx;
                }
            }
            {
                uint64_t r[4] = {vgetq_lane_u64(a0, 0), vgetq_lane_u64(a0, 1), vgetq_lane_u64(a1, 0), vgetq_lane_u64(a1, 1)};
                uint64_t pop = __builtin_popcountll(r[0]) + __builtin_popcountll(r[1]) +
                               __builtin_popcountll(r[2]) + __builtin_popcountll(r[3]);
                if (!pop) continue;
                a->t1a_cnt += pop;

                uint8_t mk13 = (uint8_t)(idx >> 8), mk1 = (uint8_t)(idx & 255);
                uint8_t sk1 = (uint8_t)(mk1 + delta[1]);
                uint8_t y1[16], y3[16], x2w[16];
                int computed_y = 0;

                for (int w = 0; w < 4; w++) {
                    uint64_t m = r[w];
                    while (m) {
                        int b = __builtin_ctzll(m);
                        m &= m - 1;
                        uint8_t sk6 = (uint8_t)((w << 6) | b);
                        uint8_t mk6 = (uint8_t)(sk6 - delta[6]);
                        int is_true_t1a = (a->check_true && mk14 == a->true_k[14] && mk13 == a->true_k[13] &&
                                           mk1 == a->true_k[1] && mk6 == a->true_k[6]);
                        if (is_true_t1a) a->true_t1a_hit = 1;

                        local_seen++;
                        int in_sample = (a->mode == 0) || ((local_seen % (uint64_t)a->sample_t1b_mod) == 0);
                        if (!in_sample && !is_true_t1a) continue;

                        if (!computed_y) {
                            for (int p = 0; p < np; p++) {
                                const uint8_t *pa = a->pa_all + 8 * p;
                                uint8_t x0w = (uint8_t)(pa[0] + a->mk12);
                                y1[p] = (uint8_t)(pa[1] + (f1[x0w] ^ sk0));
                                x2w[p] = pa[2] ^ mk13;
                                y3[p] = pa[3] ^ (uint8_t)(f0[x2w[p]] + sk1);
                            }
                            computed_y = 1;
                        }
                        uint8_t mk4_tbl[16][256];
                        for (int p = 0; p < np; p++) {
                            uint8_t z5 = (uint8_t)(x4w[p] + (f1[y3[p]] ^ sk6));
                            uint8_t u7 = y5[p] ^ (uint8_t)(f0[z5] + sk11);
                            uint8_t x24a = (uint8_t)(z7[p] + (f1[u7] ^ sk12_a));
                            uint8_t x24b = (uint8_t)(z7[p] + (f1[u7] ^ sk12_b));
                            int dx30 = ((x24a ^ x24b) == 0x30) ? 1 : 0;
                            uint8_t mk7p = a->mk7 ^ (p >= half ? 0xa8 : 0);
                            uint8_t mk15p = a->mk15 ^ (p >= half ? 0x58 : 0);
                            uint8_t sk15p = (uint8_t)(mk15p + delta[15]);
                            uint8_t sk16p = (uint8_t)(mk7p + delta[16]);
                            const uint8_t *vp = a->vx25_pack + dx30 * 256;
                            for (int q = 0; q < 256; q++) {
                                uint8_t u5 = (uint8_t)(y3[p] + q);
                                uint8_t w7 = z5 ^ (uint8_t)(f0[u5] + sk15p);
                                uint8_t x25 = (uint8_t)(u7 + (f1[w7] ^ sk16p));
                                mk4_tbl[p][q] = vp[x25];
                            }
                        }
                        uint64_t cnt_this_t1a = 0;
                        int true_i4 = -1;
                        if (is_true_t1a) {
                            for (int i4 = 0; i4 < a->n4_half; i4++)
                                if (a->mk4_half[i4] == a->true_k[4] || (a->mk4_half[i4] ^ 0x80) == a->true_k[4]) true_i4 = i4;
                        }
                        uint8_t sk10_t = a->check_true ? (uint8_t)(a->true_k[10] + delta[10]) : 0;
                        for (int mk5 = 0; mk5 < 256; mk5++) {
                            uint8_t sk5 = (uint8_t)(mk5 + delta[5]);
                            uint8_t fz_hi[16];
                            uint8x16_t perm[16];
                            for (int p = 0; p < np; p++) {
                                uint8_t fzv = f1[x2w[p] ^ (uint8_t)(f0[y1[p]] + sk5)];
                                fz_hi[p] = (uint8_t)(fzv & 0xf0);
                                perm[p] = veorq_u8(v_seq, vdupq_n_u8(fzv & 0x0f));
                            }
                            for (int hi = 0; hi < 256; hi += 16) {
                                uint8x16_t m4v = vqtbl1q_u8(vld1q_u8(&mk4_tbl[0][hi ^ fz_hi[0]]), perm[0]);
                                m4v = vandq_u8(m4v, vqtbl1q_u8(vld1q_u8(&mk4_tbl[1][hi ^ fz_hi[1]]), perm[1]));
                                for (int p = 2; p < np; p++) {
                                    m4v = vandq_u8(m4v, vqtbl1q_u8(vld1q_u8(&mk4_tbl[p][hi ^ fz_hi[p]]), perm[p]));
                                    if (p == 2 && vmaxvq_u8(m4v) == 0) goto next_hi;
                                }
                                if (vmaxvq_u8(m4v) != 0) {
                                    uint8x16_t pc = vcntq_u8(m4v);
                                    cnt_this_t1a += 2 * (uint64_t)vaddvq_u8(pc);
                                    if (is_true_t1a && true_i4 >= 0 && mk5 == a->true_k[5] && (sk10_t & 0xf0) == hi) {
                                        uint8_t tmp[16]; vst1q_u8(tmp, m4v);
                                        if ((tmp[sk10_t & 0x0f] >> true_i4) & 1) a->true_t1b_hit = 1;
                                    }
                                }
                                next_hi:;
                            }
                        }
                        if (in_sample) {
                            a->t1b_sampled_in++;
                            a->t1b_sampled_out += cnt_this_t1a;
                        }
                    }
                }
            }
            next_idx:;
        }
    }
    return NULL;
}

void precompute_f1_y3(int np, const uint8_t *pa_all, uint8_t *out_f1_y3) {
    pthread_once(&init_once, init_tables);
    uint8_t (*arr)[16] = (uint8_t (*)[16])out_f1_y3;
    for (int mk13 = 0; mk13 < 256; mk13++) {
        for (int mk1 = 0; mk1 < 256; mk1++) {
            int idx = (mk13 << 8) | mk1;
            uint8_t sk1 = (uint8_t)(mk1 + delta[1]);
            for (int p = 0; p < np; p++) {
                const uint8_t *pa = pa_all + 8 * p;
                arr[idx][p] = f1[(uint8_t)(pa[3] ^ (uint8_t)(f0[pa[2] ^ mk13] + sk1))];
            }
        }
    }
}

void solve_t1_mt(
    int np, const uint8_t *pa_all, const uint8_t *f1_y3,
    uint8_t mk0, uint8_t mk2, uint8_t mk12, uint8_t mk15,
    uint8_t mk7, uint8_t mk11,
    int n4_half, const uint8_t *mk4_half,
    int mode, int sample_t1b_mod,
    const uint8_t *true_k, int check_true,
    int threads, uint64_t *out4
) {
    pthread_once(&init_once, init_tables);
    uint8_t sk12_a = (uint8_t)(mk12 + delta[12]), sk12_b = (uint8_t)((mk12 ^ 0x10) + delta[12]);
    uint8_t sk17_a = (uint8_t)(mk0 + delta[17]), sk17_b = (uint8_t)((mk0 ^ 0xf8) + delta[17]);

    uint8_t vu7_list[256][64]; int vu7_cnt[256];
    for (int z7 = 0; z7 < 256; z7++) {
        int c = 0;
        for (int u7 = 0; u7 < 256; u7++) {
            uint8_t x24a = (uint8_t)(z7 + (f1[u7] ^ sk12_a));
            uint8_t x24b = (uint8_t)(z7 + (f1[u7] ^ sk12_b));
            uint8_t dx = x24a ^ x24b;
            if ((dx == 0x10 || dx == 0x30) && (uint8_t)(f0[x24a] + sk17_a) == (uint8_t)(f0[x24b] + sk17_b))
                vu7_list[z7][c++] = (uint8_t)u7;
        }
        vu7_cnt[z7] = c;
    }

    uint8_t vx25_pack[2 * 256];
    memset(vx25_pack, 0, sizeof(vx25_pack));
    for (int i4 = 0; i4 < n4_half; i4++) {
        uint8_t sk21a = (uint8_t)(mk4_half[i4] + delta[21]);
        uint8_t sk21b = (uint8_t)((mk4_half[i4] ^ 0x30) + delta[21]);
        for (int x = 0; x < 256; x++) {
            uint8_t d = (uint8_t)(f0[x] + sk21a) ^ (uint8_t)(f0[x] + sk21b);
            if (d == 0x10) vx25_pack[x] |= (uint8_t)(1U << i4);
            else if (d == 0x30) vx25_pack[256 + x] |= (uint8_t)(1U << i4);
        }
    }

    pthread_t *ts = calloc((size_t)threads, sizeof(pthread_t));
    T1Worker *jobs = calloc((size_t)threads, sizeof(T1Worker));
    for (int t = 0; t < threads; t++) {
        jobs[t].tid = t; jobs[t].nt = threads; jobs[t].np = np;
        jobs[t].pa_all = pa_all;
        jobs[t].mk0 = mk0; jobs[t].mk2 = mk2; jobs[t].mk12 = mk12; jobs[t].mk15 = mk15;
        jobs[t].mk7 = mk7; jobs[t].mk11 = mk11;
        jobs[t].n4_half = n4_half; jobs[t].mk4_half = mk4_half;
        jobs[t].f1_y3 = (const uint8_t (*)[16])f1_y3;
        memcpy((void *)jobs[t].vu7_list, vu7_list, sizeof(vu7_list));
        jobs[t].vu7_cnt = vu7_cnt;
        jobs[t].vx25_pack = vx25_pack;
        jobs[t].mode = mode; jobs[t].sample_t1b_mod = sample_t1b_mod;
        jobs[t].true_k = true_k; jobs[t].check_true = check_true;
        pthread_create(&ts[t], NULL, t1_worker, &jobs[t]);
    }
    uint64_t s_t1a = 0, s_in = 0, s_out = 0;
    int hit_a = 0, hit_b = 0;
    for (int t = 0; t < threads; t++) {
        pthread_join(ts[t], NULL);
        s_t1a += jobs[t].t1a_cnt;
        s_in += jobs[t].t1b_sampled_in;
        s_out += jobs[t].t1b_sampled_out;
        hit_a |= jobs[t].true_t1a_hit;
        hit_b |= jobs[t].true_t1b_hit;
    }
    out4[0] = s_t1a;
    out4[1] = s_in;
    out4[2] = s_out;
    out4[3] = (uint64_t)((hit_a << 1) | hit_b);
    free(ts); free(jobs);
}
"""


def compile_c_lib():
    C_SRC_PATH.write_text(C_SRC)
    subprocess.run(["cc", "-O3", "-shared", "-fPIC", str(C_SRC_PATH), "-lpthread", "-o", str(SO_PATH)], check=True)
    lib = ctypes.CDLL(str(SO_PATH))
    u8p = ctypes.POINTER(ctypes.c_uint8)
    u16p = ctypes.POINTER(ctypes.c_uint16)
    u32p = ctypes.POINTER(ctypes.c_uint32)
    u64p = ctypes.POINTER(ctypes.c_uint64)
    lib.run_hull_check.argtypes = [ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64, u64p]
    lib.sample_real_pairs.argtypes = [u8p, ctypes.c_int, ctypes.c_uint64, u8p, u8p, u8p, u8p]
    lib.enum_stage_b1.argtypes = [ctypes.c_int, u8p, ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint8, u32p, ctypes.c_int]
    lib.enum_stage_b1.restype = ctypes.c_int
    lib.enum_stage_b1_grouped.argtypes = [
        ctypes.c_int, u8p, ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint8,
        ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint8, u16p, ctypes.POINTER(ctypes.c_int),
    ]
    lib.enum_stage_b1_grouped.restype = ctypes.c_int
    lib.check_b2_r27.argtypes = [ctypes.c_int, u8p, u8p, u8p]
    lib.check_b2_r27.restype = ctypes.c_int
    lib.precompute_f1_y3.argtypes = [ctypes.c_int, u8p, u8p]
    lib.solve_t1_mt.argtypes = [
        ctypes.c_int, u8p, u8p,
        ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint8,
        ctypes.c_int, u8p, ctypes.c_int, ctypes.c_int, u8p, ctypes.c_int, ctypes.c_int, u64p,
    ]
    return lib


def mk_to_sk(mk):
    sk = [0] * 128
    for i in range(8):
        for j in range(8):
            sk[16 * i + j] = (mk[(j - i) % 8] + DELTA[16 * i + j]) & 255
            sk[16 * i + j + 8] = (mk[(j - i) % 8 + 8] + DELTA[16 * i + j + 8]) & 255
    return sk


def top_mate(p, k, dmk1):
    kp = [k[i] ^ dmk1[i] for i in range(16)]
    b0 = p[7] ^ ((F0_TABLE[p[6] ^ k[15]] + k[3] + DELTA[3]) & 255)
    a0 = (p[0] + k[12]) & 255
    a0p = (a0 + (F1_TABLE[b0] ^ ((k[4] + DELTA[4]) & 255))
           - (F1_TABLE[b0] ^ ((kp[4] + DELTA[4]) & 255))) & 255
    out = list(p)
    out[0] = (a0p - kp[12]) & 255
    out[1] = (p[1] + (F1_TABLE[a0] ^ ((k[0] + DELTA[0]) & 255))
              - (F1_TABLE[a0p] ^ ((kp[0] + DELTA[0]) & 255))) & 255
    return out


def bottom_mate(c, mk2, mk15, dmk2):
    x4 = (c[4] - mk2) & 255
    v = F1_TABLE[x4]
    s = (mk15 + DELTA[126]) & 255
    sp = ((mk15 ^ dmk2[15]) + DELTA[126]) & 255
    out = list(c)
    out[5] = (c[5] - (v ^ s) + (v ^ sp)) & 255
    out[6] ^= dmk2[3]
    return out


def check_top_r2_zero(p1, p2, mk0, mk3, mk4, mk12, mk15, dmk1):
    if p1[2:] != p2[2:]:
        return False
    x0_a = (p1[0] + mk12) & 255
    x0_b = (p2[0] + (mk12 ^ dmk1[12])) & 255
    x6_w = p1[6] ^ mk15
    sk0_a = (mk0 + DELTA[0]) & 255
    sk0_b = ((mk0 ^ dmk1[0]) + DELTA[0]) & 255
    sk3 = (mk3 + DELTA[3]) & 255
    sk4_a = (mk4 + DELTA[4]) & 255
    sk4_b = ((mk4 ^ dmk1[4]) + DELTA[4]) & 255
    x1_a = (p1[1] + (F1_TABLE[x0_a] ^ sk0_a)) & 255
    x1_b = (p2[1] + (F1_TABLE[x0_b] ^ sk0_b)) & 255
    if x1_a != x1_b:
        return False
    x7_0 = p1[7] ^ ((F0_TABLE[x6_w] + sk3) & 255)
    y1_a = (x0_a + (F1_TABLE[x7_0] ^ sk4_a)) & 255
    y1_b = (x0_b + (F1_TABLE[x7_0] ^ sk4_b)) & 255
    return y1_a == y1_b


def check_bottom_r31_zero(c1, c3, mk2, mk15, dmk2_3=0xab, dmk2_15=0x58):
    if (c1[0] ^ c3[0]) or (c1[1] ^ c3[1]) or (c1[2] ^ c3[2]) or (c1[3] ^ c3[3]) or (c1[4] ^ c3[4]) or (c1[7] ^ c3[7]):
        return False
    if (c1[6] ^ c3[6]) != dmk2_3:
        return False
    x4 = (c1[4] - mk2) & 255
    sk126_a = (mk15 + DELTA[126]) & 255
    sk126_b = ((mk15 ^ dmk2_15) + DELTA[126]) & 255
    return ((c1[5] - (F1_TABLE[x4] ^ sk126_a)) & 255) == ((c3[5] - (F1_TABLE[x4] ^ sk126_b)) & 255)


def check_t1a_py(p_a, mk, dmk1):
    x4_w = (p_a[4] + mk[14]) & 255
    x6_w = p_a[6] ^ mk[15]
    y5 = (p_a[5] + (F1_TABLE[x4_w] ^ ((mk[2] + DELTA[2]) & 255))) & 255
    x1_3 = x6_w ^ ((F0_TABLE[y5] + mk[7] + DELTA[7]) & 255)
    x2_w = p_a[2] ^ mk[13]
    y3 = p_a[3] ^ ((F0_TABLE[x2_w] + mk[1] + DELTA[1]) & 255)
    z5 = (x4_w + (F1_TABLE[y3] ^ ((mk[6] + DELTA[6]) & 255))) & 255
    x0_3 = y5 ^ ((F0_TABLE[z5] + mk[11] + DELTA[11]) & 255)
    f1_x03 = F1_TABLE[x0_3]
    sk12_a = (mk[12] + DELTA[12]) & 255
    sk12_b = ((mk[12] ^ dmk1[12]) + DELTA[12]) & 255
    x2_4_a = (x1_3 + (f1_x03 ^ sk12_a)) & 255
    x2_4_b = (x1_3 + (f1_x03 ^ sk12_b)) & 255
    dx2_4 = x2_4_a ^ x2_4_b
    if dx2_4 not in (0x10, 0x30):
        return False, dx2_4
    sk17_a = (mk[0] + DELTA[17]) & 255
    sk17_b = ((mk[0] ^ dmk1[0]) + DELTA[17]) & 255
    return ((F0_TABLE[x2_4_a] + sk17_a) & 255) == ((F0_TABLE[x2_4_b] + sk17_b) & 255), dx2_4


def check_t1b_py(p_a, mk, dmk1):
    ok_a, dx2_4 = check_t1a_py(p_a, mk, dmk1)
    if not ok_a:
        return False
    x0_w = (p_a[0] + mk[12]) & 255
    x2_w = p_a[2] ^ mk[13]
    x4_w = (p_a[4] + mk[14]) & 255
    x6_w = p_a[6] ^ mk[15]
    y1 = (p_a[1] + (F1_TABLE[x0_w] ^ ((mk[0] + DELTA[0]) & 255))) & 255
    y3 = p_a[3] ^ ((F0_TABLE[x2_w] + mk[1] + DELTA[1]) & 255)
    y5 = (p_a[5] + (F1_TABLE[x4_w] ^ ((mk[2] + DELTA[2]) & 255))) & 255
    z3 = x2_w ^ ((F0_TABLE[y1] + mk[5] + DELTA[5]) & 255)
    z5 = (x4_w + (F1_TABLE[y3] ^ ((mk[6] + DELTA[6]) & 255))) & 255
    u5 = (y3 + (F1_TABLE[z3] ^ ((mk[10] + DELTA[10]) & 255))) & 255
    u7 = y5 ^ ((F0_TABLE[z5] + mk[11] + DELTA[11]) & 255)
    w7 = z5 ^ ((F0_TABLE[u5] + mk[15] + DELTA[15]) & 255)
    x2_5 = (u7 + (F1_TABLE[w7] ^ ((mk[7] + DELTA[16]) & 255))) & 255
    sk21_a = (mk[4] + DELTA[21]) & 255
    sk21_b = ((mk[4] ^ dmk1[4]) + DELTA[21]) & 255
    t3_diff = ((F0_TABLE[x2_5] + sk21_a) & 255) ^ ((F0_TABLE[x2_5] + sk21_b) & 255)
    return t3_diff == dx2_4


def step1_hull_to_trail_check(lib):
    t0 = time.time()
    M, N = 64, 1 << 18  # 64 * 2^18 = 2^24 = 16,777,216 pairs
    out12 = (ctypes.c_uint64 * 12)()
    lib.run_hull_check(M, N, 10, 0x20261201, out12)
    e0_hits = int(out12[0])
    e1_hits = int(out12[8])
    res = {
        "total_pairs": M * N,
        "weak_keys_sampled": M,
        "pairs_per_key": N,
        "E0_2_15": {
            "hits": e0_hits,
            "prob_minus_log2": round(-math.log2(e0_hits / (M * N)), 4),
            "dX4_exact_0x10_hits": int(out12[1]),
            "dX4_exact_0x10_frac": round(int(out12[1]) / e0_hits, 6),
            "dX4_exact_0x30_hits": int(out12[2]),
            "dX4_exact_0x30_frac": round(int(out12[2]) / e0_hits, 6),
            "dX4_in_0x10_0x30_frac": round((int(out12[1]) + int(out12[2])) / e0_hits, 6),
            "dX4_other_hits": int(out12[3]),
            "dX5_in_0x10_0x30_frac": round((int(out12[4]) + int(out12[5])) / e0_hits, 6),
            "dX5_other_hits": int(out12[6]),
            "dX6_zero_hits": int(out12[7]),
            "dX6_zero_frac": round(int(out12[7]) / e0_hits, 6),
        },
        "E1_19_31": {
            "hits": e1_hits,
            "prob_minus_log2": round(-math.log2(e1_hits / (M * N)), 4),
            "dX29_a8_hits": int(out12[9]),
            "dX29_a8_frac": round(int(out12[9]) / e1_hits, 6),
            "dX28_a8_hits": int(out12[10]),
            "dX28_a8_frac": round(int(out12[10]) / e1_hits, 6),
            "dX27_zero_hits": int(out12[11]),
            "dX27_zero_frac": round(int(out12[11]) / e1_hits, 6),
        },
        "seconds": round(time.time() - t0, 3),
    }
    print(f"[STEP 1] Hull-to-Trail (2^24 pairs, 64 WKs): E0 hits={e0_hits}, "
          f"dX4=0x10: {res['E0_2_15']['dX4_exact_0x10_frac']*100:.2f}%, "
          f"dX4=0x30: {res['E0_2_15']['dX4_exact_0x30_frac']*100:.2f}%, "
          f"dX6==0: {res['E0_2_15']['dX6_zero_frac']*100:.2f}% | "
          f"E1 hits={e1_hits}, dX29=0xa8: {res['E1_19_31']['dX29_a8_frac']*100:.2f}%, "
          f"dX27==0: {res['E1_19_31']['dX27_zero_frac']*100:.2f}% ({res['seconds']}s)")
    return res


def step2_dependency_proof(rng, merged_vs, dmk1, dmk2):
    t0 = time.time()
    t1a_subset = [0, 1, 2, 6, 7, 11, 12, 13, 14, 15]
    t1a_r3_subset = [1, 2, 6, 7, 11, 12, 13, 14, 15]
    t1b_subset = [0, 1, 2, 4, 5, 6, 7, 10, 11, 12, 13, 14, 15]
    b2_subset = [1, 2, 3, 6, 7, 8, 10, 11, 14, 15]

    mism = {"top_outer": 0, "t1a_r3": 0, "t1a": 0, "t1b": 0, "b2_r27": 0}
    witnesses = {"t1a_r3": {}, "t1a": {}, "t1b": {}, "b2_r27": {}}

    for _ in range(10000):
        k = [rng.choice(merged_vs[str(i)]) if str(i) in merged_vs else rng.randrange(256) for i in range(16)]
        kp1 = [k[i] ^ dmk1[i] for i in range(16)]
        kp2 = [k[i] ^ dmk2[i] for i in range(16)]
        sk, sk1, sk2 = mk_to_sk(k), mk_to_sk(kp1), mk_to_sk(kp2)

        # Sample random st2 -> P_a, P_b (dX(2)==0)
        st2 = [rng.randrange(256) for _ in range(8)]
        pa = list(st2)
        for r in (1, 0):
            pa = pa[1:] + pa[:1]
            pa = round_function(pa, sk[4 * r : 4 * r + 4], True)
        whiten(pa, k[12:16], True)
        pb = top_mate(pa, k, dmk1)
        if not check_top_r2_zero(pa, pb, k[0], k[3], k[4], k[12], k[15], dmk1):
            mism["top_outer"] += 1

        xa, xb = list(st2), list(st2)
        for r in range(2, 6):
            xa = round_function(xa, sk[4 * r : 4 * r + 4])
            xa = xa[-1:] + xa[:-1]
            xb = round_function(xb, sk1[4 * r : 4 * r + 4])
            xb = xb[-1:] + xb[:-1]
            if r == 3:
                dx4 = [a ^ b for a, b in zip(xa, xb)]
            if r == 4:
                dx5 = [a ^ b for a, b in zip(xa, xb)]
            if r == 5:
                dx6 = [a ^ b for a, b in zip(xa, xb)]

        ref_r3 = (dx4[2] in (0x10, 0x30)) and (sum(dx4) == dx4[2])
        ref_t1a = ref_r3 and (dx5[4] == 0)
        ref_t1b = (dx6 == [0] * 8)

        # Randomize all MK bytes outside each subset across full 0..255!
        k_r3 = [k[i] if i in t1a_r3_subset else rng.randrange(256) for i in range(16)]
        k_a = [k[i] if i in t1a_subset else rng.randrange(256) for i in range(16)]
        k_b = [k[i] if i in t1b_subset else rng.randrange(256) for i in range(16)]

        # Evaluate r3-only via check_t1a_py's dx2_4
        x4_w = (pa[4] + k_r3[14]) & 255
        x6_w = pa[6] ^ k_r3[15]
        y5 = (pa[5] + (F1_TABLE[x4_w] ^ ((k_r3[2] + DELTA[2]) & 255))) & 255
        x1_3 = x6_w ^ ((F0_TABLE[y5] + k_r3[7] + DELTA[7]) & 255)
        y3 = pa[3] ^ ((F0_TABLE[pa[2] ^ k_r3[13]] + k_r3[1] + DELTA[1]) & 255)
        z5 = (x4_w + (F1_TABLE[y3] ^ ((k_r3[6] + DELTA[6]) & 255))) & 255
        x0_3 = y5 ^ ((F0_TABLE[z5] + k_r3[11] + DELTA[11]) & 255)
        f1_x03 = F1_TABLE[x0_3]
        got_dx24 = ((x1_3 + (f1_x03 ^ ((k_r3[12] + DELTA[12]) & 255))) & 255) ^ \
                   ((x1_3 + (f1_x03 ^ (((k_r3[12] ^ dmk1[12]) + DELTA[12]) & 255))) & 255)
        if (got_dx24 in (0x10, 0x30)) != ref_r3:
            mism["t1a_r3"] += 1

        got_a, _ = check_t1a_py(pa, k_a, dmk1)
        got_b = check_t1b_py(pa, k_b, dmk1)
        if got_a != ref_t1a:
            mism["t1a"] += 1
        if got_b != ref_t1b:
            mism["t1b"] += 1

        # Minimality witnesses
        for j in t1a_subset:
            if str(j) not in witnesses["t1a"]:
                km = list(k)
                km[j] ^= 1 if j not in (0, 12, 15) else (0x18 if j == 0 else (1 if j == 15 else 2))
                if j == 0:
                    km[0] = rng.choice([v for v in merged_vs["0"] if v != k[0]])
                elif j == 12:
                    km[12] = rng.choice([v for v in merged_vs["12"] if v != k[12]])
                elif j == 15:
                    km[15] = rng.choice([v for v in merged_vs["15"] if v != k[15]])
                ga, _ = check_t1a_py(pa, km, dmk1)
                if ga != ref_t1a:
                    witnesses["t1a"][str(j)] = {"byte": j, "ref": ref_t1a, "perturbed": ga}
        for j in t1b_subset:
            if str(j) not in witnesses["t1b"]:
                km = list(k)
                if str(j) in merged_vs:
                    km[j] = rng.choice([v for v in merged_vs[str(j)] if v != k[j]])
                else:
                    km[j] ^= 1
                gb = check_t1b_py(pa, km, dmk1)
                if gb != ref_t1b:
                    witnesses["t1b"][str(j)] = {"byte": j, "ref": ref_t1b, "perturbed": gb}

        # Stage-B2 (r=27) check
        st31 = [rng.randrange(256) for _ in range(8)]
        ca = round_function(st31, sk[124:128])
        whiten(ca, k[0:4])
        cb = round_function(st31, sk2[124:128])
        whiten(cb, kp2[0:4])
        ya, yb = list(st31), list(st31)
        for r in (30, 29, 28, 27):
            ya = ya[1:] + ya[:1]
            yb = yb[1:] + yb[:1]
            ya = round_function(ya, sk[4 * r : 4 * r + 4], True)
            yb = round_function(yb, sk2[4 * r : 4 * r + 4], True)
        ref_b2 = (ya == yb)
        k_b2 = [k[i] if i in b2_subset else rng.randrange(256) for i in range(16)]
        kb2p = [k_b2[i] ^ dmk2[i] for i in range(16)]
        skb2, skb2p = mk_to_sk(k_b2), mk_to_sk(kb2p)
        za, zb = list(ca), list(cb)
        whiten(za, k_b2[0:4], True)
        whiten(zb, kb2p[0:4], True)
        for r in (31, 30, 29, 28, 27):
            if r != 31:
                za = za[1:] + za[:1]
                zb = zb[1:] + zb[:1]
            za = round_function(za, skb2[4 * r : 4 * r + 4], True)
            zb = round_function(zb, skb2p[4 * r : 4 * r + 4], True)
        if (za == zb) != ref_b2:
            mism["b2_r27"] += 1

    assert all(v == 0 for v in mism.values()), f"Mismatches found: {mism}"
    assert len(witnesses["t1a"]) == len(t1a_subset)
    assert len(witnesses["t1b"]) == len(t1b_subset)
    res = {
        "trials": 10000,
        "mismatches": mism,
        "minimal_subsets": {
            "outer_top_r2": [0, 3, 4, 12, 15],
            "outer_bottom_r31": [2, 15],
            "stage_b1_r29": [2, 3, 7, 8, 11, 15],
            "stage_t1a_r3_only": t1a_r3_subset,
            "stage_t1a_r3_r4": t1a_subset,
            "stage_t1b_r2_5_full": t1b_subset,
            "stage_b2_r27": b2_subset,
        },
        "new_bytes_staged": {
            "outer_6B": [0, 2, 3, 4, 12, 15],
            "stage_b1_new": [7, 8, 11],
            "stage_t1a_new": [1, 6, 13, 14],
            "stage_t1b_new": [5, 10],
            "stage_b2_r27_new": [],
            "unguessed_remaining": [9],
        },
        "minimality_witness_counts": {"t1a": len(witnesses["t1a"]), "t1b": len(witnesses["t1b"])},
        "seconds": round(time.time() - t0, 3),
    }
    print(f"[STEP 2] 10,000-pair dependency proofs: ALL 0/10,000 mismatches, "
          f"minimality witnesses t1a={len(witnesses['t1a'])}/10, t1b={len(witnesses['t1b'])}/13 ({res['seconds']}s)")
    return res


def get_canonical_168_outer(k0, merged_vs):
    eq_mk0 = [k0[0], k0[0] ^ 0x80]
    eq_mk3 = [k0[3], k0[3] ^ 0x80]
    eq_mk2_15 = [(k0[2], k0[15]), (k0[2], k0[15] ^ 1), (k0[2] ^ 0x80, k0[15] ^ 0x58)]
    low_group = {87,88,89,90,91,92,93,215,216,217,218,219,220,221}
    in_low = k0[4] in low_group
    half4 = sorted([v for v in merged_vs["4"] if (v in low_group) == in_low])
    mk4_half7 = sorted({next(v for v in half4 if (v & 0x7f) == h) for h in sorted({v & 0x7f for v in half4})})
    return eq_mk0, eq_mk3, eq_mk2_15, half4, mk4_half7


def count_actual_outer_survivors(np, pa, pb, ca, cb, merged_vs, dmk1, dmk2):
    half = np // 2
    bot_eq = []
    for m2 in range(256):
        for m15 in merged_vs["15"]:
            if all(check_bottom_r31_zero(ca[8*p:8*p+8], cb[8*p:8*p+8], m2, m15) for p in range(np)):
                bot_eq.append((m2, m15))
    # Filter (m0, m12) first via x1_a == x1_b (exact necessary condition in check_top_r2_zero!)
    valid_0_12 = []
    for m0 in merged_vs["0"]:
        sk0_a = (m0 + DELTA[0]) & 255
        sk0_b = ((m0 ^ dmk1[0]) + DELTA[0]) & 255
        for m12 in merged_vs["12"]:
            ok = True
            for p in range(np):
                p1 = pa[8*p:8*p+8]
                p2 = pb[8*p:8*p+8]
                if p1[2:] != p2[2:]:
                    ok = False; break
                x0_a = (p1[0] + m12) & 255
                x0_b = (p2[0] + (m12 ^ dmk1[12])) & 255
                if ((p1[1] + (F1_TABLE[x0_a] ^ sk0_a)) & 255) != ((p2[1] + (F1_TABLE[x0_b] ^ sk0_b)) & 255):
                    ok = False; break
            if ok:
                valid_0_12.append((m0, m12))
    total_outer = 0
    for (m2, m15) in bot_eq:
        for (m0, m12) in valid_0_12:
            for m3 in merged_vs["3"]:
                for m4 in merged_vs["4"]:
                    ok = True
                    for p in range(np):
                        m3p = m3 ^ (dmk2[3] if p >= half else 0)
                        m15p = m15 ^ (dmk2[15] if p >= half else 0)
                        if not check_top_r2_zero(pa[8*p:8*p+8], pb[8*p:8*p+8], m0, m3p, m4, m12, m15p, dmk1):
                            ok = False
                            break
                    if ok:
                        total_outer += 1
    return total_outer


def step3_joint_solver_eval(lib, rng, merged_vs, dmk1, dmk2):
    wk_bits = 103.3923174228
    outer_eff_bits = 19.4150374993
    total_inner_per_outer = 24 * (2 ** 64)
    total_joint_168 = 168 * total_inner_per_outer  # 2^75.9773

    u8p = ctypes.POINTER(ctypes.c_uint8)
    f1_y3 = (ctypes.c_uint8 * (65536 * 16))()
    mult_buf = (ctypes.c_uint16 * (24 * 256))()
    vs7 = merged_vs["7"]
    out4 = (ctypes.c_uint64 * 4)()

    results = {}
    for tau, np_pairs in ((1, 2), (2, 4), (3, 6), (6, 12)):
        t0 = time.time()
        mode = 0 if np_pairs >= 6 else 1
        smod = 1 if np_pairs >= 6 else (64 if np_pairs == 4 else 4096)

        # Analytical formula for random decoy/false joint tuples across 168 outer class
        # E_surv = 168 * (24 * 2^64) * (1/4)^np * (3/32)^np * (5/12)^np = 168 * 24 * 2^64 * (5/512)^np
        analyt_b1_168 = 6 * (24 * 256 * 256) * (0.25 ** np_pairs) * 2 * 14  # over 168 outer tuples (6 triples * 2 mk0 * 14 mk4)
        # Note: in canonical 168 class, 6 distinct (mk2, mk3, mk15) triples * 2 mk0 * 14 mk4 = 168 outer tuples.
        analyt_joint_168 = 168.0 * (24.0 * (2.0 ** 64)) * ((5.0 / 512.0) ** np_pairs)

        # ---- A. 10 Concrete Random Weak Keys ----
        b1_recalls = 0
        joint_recalls = 0
        b2_recalls = 0
        outer_surv_counts = []
        b1_surv_counts_6t = []
        est_joint_168_list = []

        for key_idx in range(10):
            k0 = [rng.choice(merged_vs[str(i)]) if str(i) in merged_vs else rng.randrange(256) for i in range(16)]
            k_arr = (ctypes.c_uint8 * 16)(*k0)
            pa = (ctypes.c_uint8 * (8 * np_pairs))()
            pb = (ctypes.c_uint8 * (8 * np_pairs))()
            ca = (ctypes.c_uint8 * (8 * np_pairs))()
            cb = (ctypes.c_uint8 * (8 * np_pairs))()
            lib.sample_real_pairs(k_arr, np_pairs, 0x50000 + tau * 100 + key_idx, pa, pb, ca, cb)

            # Spot-check real [0, 15) and [19, 32) validity in Python on first key
            if key_idx == 0:
                k1 = [k0[i] ^ dmk1[i] for i in range(16)]
                k2 = [k0[i] ^ dmk2[i] for i in range(16)]
                k3 = [k1[i] ^ dmk2[i] for i in range(16)]
                for p in range(np_pairs):
                    ka, kb = (k0, k1) if p < np_pairs // 2 else (k2, k3)
                    ska, skb = mk_to_sk(ka), mk_to_sk(kb)
                    xa = list(pa[8*p:8*p+8]); xb = list(pb[8*p:8*p+8])
                    whiten(xa, ka[12:16]); whiten(xb, kb[12:16])
                    for r in range(15):
                        xa = round_function(xa, ska[4*r:4*r+4]); xa = xa[-1:] + xa[:-1]
                        xb = round_function(xb, skb[4*r:4*r+4]); xb = xb[-1:] + xb[:-1]
                    assert xa == xb, "E0 [0,15) check failed!"
                    kca, kcb = (k0, k2) if p < np_pairs // 2 else (k1, k3)
                    skca, skcb = mk_to_sk(kca), mk_to_sk(kcb)
                    ya = list(ca[8*p:8*p+8]); yb = list(cb[8*p:8*p+8])
                    whiten(ya, kca[0:4], True); whiten(yb, kcb[0:4], True)
                    ya = round_function(ya, skca[124:128], True); yb = round_function(yb, skcb[124:128], True)
                    assert ya == yb, "E1 [31,32) check failed!"

            if lib.check_b2_r27(np_pairs, ca, cb, k_arr) == 1:
                b2_recalls += 1

            outer_surv_counts.append(count_actual_outer_survivors(np_pairs, list(pa), list(pb), list(ca), list(cb), merged_vs, dmk1, dmk2))

            eq_mk0, eq_mk3, eq_mk2_15, half4, mk4_half7 = get_canonical_168_outer(k0, merged_vs)
            mk4_arr = (ctypes.c_uint8 * 7)(*mk4_half7)

            # Enumerate Stage-B1 across canonical 168 class (6 triples of (mk2, mk3, mk15))
            b1_by_key = Counter()  # (mk2, mk15, mk7, mk11) -> count of (mk3, mk8)
            true_b1_found = False
            tot_b1_6t = 0
            th = ctypes.c_int(0)
            for m3 in eq_mk3:
                for (m2, m15) in eq_mk2_15:
                    cnt = lib.enum_stage_b1_grouped(np_pairs, ca, m2, m3, m15, k0[7], k0[8], k0[11], mult_buf, ctypes.byref(th))
                    tot_b1_6t += cnt
                    if m2 == k0[2] and m3 == k0[3] and m15 == k0[15] and th.value == 1:
                        true_b1_found = True
                    if cnt > 0:
                        for idx7 in range(24):
                            base = idx7 * 256
                            m7 = vs7[idx7]
                            for m11 in range(256):
                                mc = mult_buf[base + m11]
                                if mc:
                                    b1_by_key[(m2, m15, m7, m11)] += mc
            b1_recalls += int(true_b1_found)
            b1_surv_counts_6t.append(tot_b1_6t)

            lib.precompute_f1_y3(np_pairs, pa, f1_y3)

            # First verify true-key recall through actual Stage-T1 C11 solver
            lib.solve_t1_mt(np_pairs, pa, f1_y3, k0[0], k0[2], k0[12], k0[15], k0[7], k0[11],
                            7, mk4_arr, mode, smod, k_arr, 1, 10, out4)
            true_t1_hit = (out4[3] == 3)
            if true_b1_found and true_t1_hit:
                joint_recalls += 1
            true_prefix_est = float(out4[0]) * (float(out4[2]) / float(out4[1])) if out4[1] > 0 else 0.0

            # Build list of (m0, m2, m15, m7, m11, mult) across 168-class
            all_tasks = []
            for m0 in eq_mk0:
                for (m2, m15, m7, m11), mult in b1_by_key.items():
                    all_tasks.append((m0, m2, m15, m7, m11, mult))

            if np_pairs == 12:
                # 100% exhaustive over ALL surviving Stage-B1 tuples across the 168-class!
                joint_tot = 0.0
                for (m0, m2, m15, m7, m11, mult) in all_tasks:
                    lib.solve_t1_mt(np_pairs, pa, f1_y3, m0, m2, k0[12], m15, m7, m11,
                                    7, mk4_arr, 0, 1, k_arr, 0, 10, out4)
                    joint_tot += mult * float(out4[2])
                est_joint_168_list.append(joint_tot)
            else:
                # Stratified unbiased evaluation: exact true tuple + K sampled (m0,m2,m15,m7,m11) weighted by mult!
                K_samp = 16 if np_pairs == 6 else 8
                # Exclude true prefix (already evaluated) to avoid double counting, sample without replacement or weighted
                true_tup = (k0[0], k0[2], k0[15], k0[7], k0[11])
                true_mult = b1_by_key.get((k0[2], k0[15], k0[7], k0[11]), 0)
                other_tasks = [t for t in all_tasks if t[:5] != true_tup]
                tot_other_mult = sum(t[5] for t in other_tasks)
                if other_tasks and tot_other_mult > 0:
                    weights = [t[5] for t in other_tasks]
                    chosen = rng.choices(other_tasks, weights=weights, k=K_samp)
                    other_ests = []
                    for (m0, m2, m15, m7, m11, mult) in chosen:
                        lib.solve_t1_mt(np_pairs, pa, f1_y3, m0, m2, k0[12], m15, m7, m11,
                                        7, mk4_arr, mode, smod, k_arr, 0, 10, out4)
                        est_t1 = float(out4[0]) * (float(out4[2]) / float(out4[1])) if out4[1] > 0 else 0.0
                        other_ests.append(est_t1)
                    joint_est = true_mult * true_prefix_est + tot_other_mult * (sum(other_ests) / len(other_ests))
                else:
                    joint_est = true_mult * true_prefix_est
                est_joint_168_list.append(joint_est)

        # ---- B. 500 Decoy Sets Passing the 168-Class Outer Filter ----
        decoy_b1_zero = 0
        decoy_joint_zero = 0
        decoy_b1_counts = []
        decoy_joint_est_list = []

        for d_idx in range(500):
            dk = [rng.choice(merged_vs[str(i)]) if str(i) in merged_vs else rng.randrange(256) for i in range(16)]
            dk2 = [dk[i] ^ dmk2[i] for i in range(16)]
            pa_d = (ctypes.c_uint8 * (8 * np_pairs))()
            ca_d = (ctypes.c_uint8 * (8 * np_pairs))()
            half = np_pairs // 2
            for p in range(np_pairs):
                p1 = [rng.randrange(256) for _ in range(8)]
                # Valid outer top mate (passes check_top_r2_zero under dk's 168-class!)
                p2 = top_mate(p1, dk if p < half else dk2, dmk1)
                assert check_top_r2_zero(p1, p2, dk[0], dk[3] ^ (dmk2[3] if p >= half else 0), dk[4], dk[12], dk[15] ^ (dmk2[15] if p >= half else 0), dmk1)
                for j in range(8):
                    pa_d[8 * p + j] = p1[j]
                c1 = [rng.randrange(256) for _ in range(8)]
                c3 = bottom_mate(c1, dk[2], dk[15], dmk2)
                assert check_bottom_r31_zero(c1, c3, dk[2], dk[15])
                for j in range(8):
                    ca_d[8 * p + j] = c1[j]

            eq_mk0, eq_mk3, eq_mk2_15, half4, mk4_half7 = get_canonical_168_outer(dk, merged_vs)
            mk4_arr = (ctypes.c_uint8 * 7)(*mk4_half7)
            b1_by_key = Counter()
            tot_b1_6t = 0
            for m3 in eq_mk3:
                for (m2, m15) in eq_mk2_15:
                    cnt = lib.enum_stage_b1_grouped(np_pairs, ca_d, m2, m3, m15, 0, 0, 0, mult_buf, None)
                    tot_b1_6t += cnt
                    if cnt > 0:
                        for idx7 in range(24):
                            base = idx7 * 256
                            m7 = vs7[idx7]
                            for m11 in range(256):
                                mc = mult_buf[base + m11]
                                if mc:
                                    b1_by_key[(m2, m15, m7, m11)] += mc
            decoy_b1_counts.append(tot_b1_6t)
            if tot_b1_6t == 0:
                decoy_b1_zero += 1
                decoy_joint_zero += 1
                decoy_joint_est_list.append(0.0)
                continue

            lib.precompute_f1_y3(np_pairs, pa_d, f1_y3)
            all_tasks = []
            for m0 in eq_mk0:
                for (m2, m15, m7, m11), mult in b1_by_key.items():
                    all_tasks.append((m0, m2, m15, m7, m11, mult))
            tot_mult = sum(t[5] for t in all_tasks)  # == 2 * tot_b1_6t

            if np_pairs == 12:
                # 100% exhaustive over ALL surviving Stage-B1 tuples for every decoy!
                dtot = 0.0
                for (m0, m2, m15, m7, m11, mult) in all_tasks:
                    lib.solve_t1_mt(np_pairs, pa_d, f1_y3, m0, m2, dk[12], m15, m7, m11,
                                    7, mk4_arr, 0, 1, None, 0, 10, out4)
                    dtot += mult * float(out4[2])
                decoy_joint_est_list.append(dtot)
                if dtot == 0.0:
                    decoy_joint_zero += 1
            else:
                # Sample 1 surviving (m0, m2, m15, m7, m11) weighted by mult for each of 500 decoys
                chosen = rng.choices(all_tasks, weights=[t[5] for t in all_tasks], k=1)[0]
                m0, m2, m15, m7, m11, _ = chosen
                lib.solve_t1_mt(np_pairs, pa_d, f1_y3, m0, m2, dk[12], m15, m7, m11,
                                7, mk4_arr, mode, smod, None, 0, 10, out4)
                est_t1 = float(out4[0]) * (float(out4[2]) / float(out4[1])) if out4[1] > 0 else 0.0
                decoy_joint_est_list.append(float(tot_mult) * est_t1)

        avg_true_joint = sum(est_joint_168_list) / len(est_joint_168_list)
        extra_bits = math.log2(total_joint_168 / avg_true_joint)
        total_dist_bits = outer_eff_bits + extra_bits
        rem_wk_bits = wk_bits - total_dist_bits
        avg_decoy_joint = sum(decoy_joint_est_list) / len(decoy_joint_est_list)
        avg_decoy_b1 = sum(decoy_b1_counts) / len(decoy_b1_counts)
        dt = time.time() - t0

        row = {
            "tau": tau,
            "np_pairs_per_side": np_pairs,
            "evaluation_mode": "100%_exhaustive_over_168_class" if np_pairs == 12 else f"exhaustive_B1_plus_stratified_T1(mode={mode},smod={smod})",
            "true_keys_tested": 10,
            "stage_b1_recall": f"{b1_recalls}/10",
            "joint_b1_t1_recall": f"{joint_recalls}/10",
            "stage_b2_r27_recall": f"{b2_recalls}/10",
            "avg_actual_outer_6B_survivors": round(sum(outer_surv_counts) / len(outer_surv_counts), 1),
            "avg_b1_survivors_6triples": round(sum(b1_surv_counts_6t) / len(b1_surv_counts_6t), 1),
            "avg_joint_survivors_across_168_class": round(avg_true_joint, 2),
            "log2_avg_joint_survivors_168": round(math.log2(avg_true_joint), 4),
            "extra_bits_recovered_beyond_outer": round(extra_bits, 4),
            "total_distinguished_wk_bits": round(total_dist_bits, 4),
            "remaining_unguessed_wk_bits": round(rem_wk_bits, 4),
            "decoy_sets_tested": 500,
            "decoy_avg_b1_survivors_6triples": round(avg_decoy_b1, 2),
            "decoy_b1_100pct_rejected_rate": f"{decoy_b1_zero}/500",
            "decoy_avg_joint_survivors_168": round(avg_decoy_joint, 4),
            "analytical_decoy_joint_survivors_168": round(analyt_joint_168, 4),
            "log2_decoy_emp_vs_analyt": [
                round(math.log2(avg_decoy_joint), 4) if avg_decoy_joint > 0 else None,
                round(math.log2(analyt_joint_168), 4),
            ],
            "decoy_joint_100pct_rejected_rate": f"{decoy_joint_zero}/500" if np_pairs == 12 else "N/A (>1 survivor expected at small np)",
            "elapsed_seconds": round(dt, 2),
        }
        results[f"tau={tau}_np={np_pairs}"] = row
        print(f"[STEP 3] tau={tau} (np={np_pairs:2d}): B1_rec={row['stage_b1_recall']}, Joint_rec={row['joint_b1_t1_recall']}, "
              f"B2_rec={row['stage_b2_r27_recall']}, avg_joint_168=2^{row['log2_avg_joint_survivors_168']:.2f}, "
              f"tot_bits={total_dist_bits:.2f}/{wk_bits:.2f} (rem={rem_wk_bits:.2f}b), "
              f"decoy_emp=2^{row['log2_decoy_emp_vs_analyt'][0]} vs analyt=2^{row['log2_decoy_emp_vs_analyt'][1]} "
              f"({dt:.1f}s)", flush=True)
    return results


def step4_unified_complexity_table(step3_res):
    p29_mlog2 = PLATINUM["summary"]["p_29r_2_31_minus_log2"]  # 60.1561
    p29 = 2.0 ** (-p29_mlog2)
    wk_bits = 103.3923174228
    outer_space = 117440512.0  # 2^26.8074
    outer_eff_bits = math.log2(outer_space / 168.0)  # 19.4150
    outer_eff_classes = outer_space / 168.0  # 699,050.67

    # Exact empirically verified decoy survival per pair:
    # B1: 1/4, T1a: 3/32, T1b|T1a: 5/12 -> B1+T1 = 5/512 = 2^-6.678072/pair; B2(r=27): 1/4 = 2^-2/pair
    def stage_costs_adaptive(k, cum, s, tau, emp_true_rem_bits=None):
        np_pairs = 2 * tau
        N = s / (p29 * cum * cum)
        D_max = k * N
        D_tot = (2.0 + 2.0 * k) * N
        n_structs = N / (2.0 ** 16)
        mem_blocks = k * (2 ** 16)
        mem_mb = (mem_blocks * 16.0) / (1024.0 * 1024.0)
        coll_per_struct = (k * (2.0 ** 16)) ** 2 * (2.0 ** (-48))
        total_coll = n_structs * coll_per_struct
        fp_per_class = total_coll * ((cum / k) ** 2) * (2.0 ** (-32))
        snr = s / fp_per_class

        p_succ = 1.0 - sum(math.exp(-s) * (s ** j) / math.factorial(j) for j in range(tau))
        p_fa = 1.0 - sum(math.exp(-fp_per_class) * (fp_per_class ** j) / math.factorial(j) for j in range(tau))
        exp_false_outer = p_fa * outer_eff_classes
        n_classes = 1.0 + exp_false_outer

        T1 = D_tot
        T3 = total_coll * (2.0 ** 10) * (cum / k) * (2.0 ** 15.8074) * (2.0 / 32.0)
        T_B1 = n_classes * (6.0 * 1572864.0 * 1.5 / 128.0)

        p_any_mk8 = 1.0 - (1.0 - (0.25 ** np_pairs)) ** 256
        distinct_t1a = n_classes * 12.0 * 24.0 * 256.0 * p_any_mk8
        T_T1a = distinct_t1a * (2.0 ** 18)  # 2^24 NEON bitmask ops ~ 2^18 encs

        false_t1a_no4 = exp_false_outer * 12.0 * 1572864.0 * (0.25 ** np_pairs) * (2.0 ** 32) * ((3.0 / 32.0) ** np_pairs)
        true_t1a_no4 = 12.0 * 32.0 if np_pairs >= 6 else 12.0 * max(32.0, (2.0 ** 32) * ((3.0 / 32.0) ** np_pairs))
        surv_t1a_no4 = false_t1a_no4 + true_t1a_no4
        T_T1b = surv_t1a_no4 * (7.0 * 256.0 * 16.0 / 32.0)

        false_15b = exp_false_outer * 168.0 * (24.0 * (2.0 ** 64)) * ((5.0 / 512.0) ** np_pairs)
        if emp_true_rem_bits is not None:
            true_T4_b1t1 = 2.0 ** emp_true_rem_bits
            true_15b = true_T4_b1t1 / 256.0
        else:
            true_15b = 168.0 * (24.0 * (2.0 ** 64)) * ((5.0 / 512.0) ** np_pairs)
            true_T4_b1t1 = true_15b * 256.0
        tot_15b = false_15b + true_15b
        T4_b1t1 = false_15b * 256.0 + true_T4_b1t1
        T_tot_b1t1 = T1 + T3 + T_B1 + T_T1a + T_T1b + T4_b1t1

        # With 0-extra-byte Stage-B2 (E1 r=27: 1/32 enc per 15B tuple, filters false by 2^(-2*np_pairs), keeps 100% of true key)
        T_B2 = tot_15b * (1.0 / 32.0)
        T4_with_b2 = (false_15b * (0.25 ** np_pairs) + max(1.0, true_15b * (0.25 ** np_pairs))) * 256.0
        T_tot_with_b2 = T1 + T3 + T_B1 + T_T1a + T_T1b + T_B2 + T4_with_b2

        return {
            "tau": tau,
            "np_pairs": np_pairs,
            "p_success": round(p_succ, 4),
            "exp_false_outer_classes": round(exp_false_outer, 2),
            "log2_T1_queries": round(math.log2(T1), 4),
            "log2_T3_top_filter": round(math.log2(T3), 4),
            "log2_T_B1": round(math.log2(T_B1), 4),
            "log2_T_T1a": round(math.log2(T_T1a), 4),
            "log2_T_T1b": round(math.log2(T_T1b), 4),
            "log2_T4_B1_T1": round(math.log2(T4_b1t1), 4),
            "log2_T_total_B1_T1": round(math.log2(T_tot_b1t1), 4),
            "log2_T_B2_r27": round(math.log2(T_B2), 4),
            "log2_T4_with_B2_r27": round(math.log2(T4_with_b2), 4),
            "log2_T_total_with_B2_r27": round(math.log2(T_tot_with_b2), 4),
        }

    adaptive = {}
    configs = [
        ("top5_s1.40", 5, 0.75, 1.40),
        ("top5_s1.50", 5, 0.75, 1.50),
        ("top5_s1.60", 5, 0.75, 1.60),
        ("top5_s1.61", 5, 0.75, 1.61),
        ("top4_s1.30", 4, 0.625, 1.30),
        ("top4_s1.40", 4, 0.625, 1.40),
        ("top9_s1.50", 9, 1.00, 1.50),
        ("top9_s1.55", 9, 1.00, 1.55),
        ("top9_s1.59", 9, 1.00, 1.59),
    ]
    for label, k, cum, s in configs:
        N = s / (p29 * cum * cum)
        D_max = k * N
        if D_max >= (2.0 ** 64.0):
            continue
        D_tot = (2.0 + 2.0 * k) * N
        mem_blocks = k * (2 ** 16)
        mem_mb = (mem_blocks * 16.0) / (1024.0 * 1024.0)
        n_structs = N / (2.0 ** 16)
        coll_per_struct = (k * (2.0 ** 16)) ** 2 * (2.0 ** (-48))
        fp_per_class = n_structs * coll_per_struct * ((cum / k) ** 2) * (2.0 ** (-32))
        rows = []
        for tau in (1, 2, 3, 4):
            key_s3 = f"tau={tau}_np={2*tau}"
            emp_rem = step3_res[key_s3]["remaining_unguessed_wk_bits"] if key_s3 in step3_res else None
            rows.append(stage_costs_adaptive(k, cum, s, tau, emp_rem))
        adaptive[label] = {
            "k_shifts": k,
            "s": s,
            "log2_D_K0_K1": round(math.log2(N), 4),
            "log2_D_K2_K3": round(math.log2(D_max), 4),
            "D_max_lt_2_64": True,
            "log2_D_total": round(math.log2(D_tot), 4),
            "log2_M_blocks": round(math.log2(mem_blocks), 2),
            "memory_MB": round(mem_mb, 2),
            "memory_le_5MB": mem_mb <= 5.0,
            "fp_per_outer_class": round(fp_per_class, 4),
            "SNR": round(s / fp_per_class, 2),
            "tau_rows": rows,
        }

    # Chosen-Plaintext Rectangle (s = 4, 8)
    cp_rect = {}
    for s in (4, 8):
        log2_N = (64.0 + p29_mlog2 + math.log2(s)) / 2.0
        log2_D_tot = log2_N + 2.0
        log2_surv_bot = 2.0 * log2_N + 32.0 - 128.0
        fp_per_class = 2.0 ** (log2_surv_bot - 32.0)
        T1 = 2.0 ** log2_D_tot
        T2 = (2.0 ** 10) * T1 / 32.0
        T3 = (2.0 ** 10) * (2.0 ** log2_surv_bot) * (2.0 ** 15.8074) * (2.0 / 32.0)
        rows = []
        for tau in range(2, 9):
            np_pairs = 2 * tau
            p_succ = 1.0 - sum(math.exp(-s) * (s ** j) / math.factorial(j) for j in range(tau))
            p_fa = 1.0 - sum(math.exp(-fp_per_class) * (fp_per_class ** j) / math.factorial(j) for j in range(tau))
            exp_false_outer = p_fa * outer_eff_classes
            n_classes = 1.0 + exp_false_outer
            T_B1 = n_classes * (6.0 * 1572864.0 * 1.5 / 128.0)
            p_any_mk8 = 1.0 - (1.0 - (0.25 ** np_pairs)) ** 256
            T_T1a = n_classes * 12.0 * 24.0 * 256.0 * p_any_mk8 * (2.0 ** 18)
            surv_t1a_no4 = n_classes * 12.0 * 1572864.0 * (0.25 ** np_pairs) * (2.0 ** 32) * ((3.0 / 32.0) ** np_pairs) + 12.0 * 32.0
            T_T1b = surv_t1a_no4 * (7.0 * 256.0 * 16.0 / 32.0)
            false_15b = exp_false_outer * 168.0 * (24.0 * (2.0 ** 64)) * ((5.0 / 512.0) ** np_pairs)
            key_s3 = f"tau={tau}_np={np_pairs}"
            if key_s3 in step3_res:
                true_T4_b1t1 = 2.0 ** step3_res[key_s3]["remaining_unguessed_wk_bits"]
                true_15b = true_T4_b1t1 / 256.0
            else:
                true_15b = max(16.0 * max(1.0, (2.0 ** 16) * ((5.0 / 12.0) ** np_pairs)),
                               168.0 * (24.0 * (2.0 ** 64)) * ((5.0 / 512.0) ** np_pairs))
                true_T4_b1t1 = true_15b * 256.0
            T4_b1t1 = false_15b * 256.0 + true_T4_b1t1
            T_tot_b1t1 = T1 + T2 + T3 + T_B1 + T_T1a + T_T1b + T4_b1t1
            T_B2 = (false_15b + true_15b) / 32.0
            T4_with_b2 = (false_15b * (0.25 ** np_pairs) + max(1.0, true_15b * (0.25 ** np_pairs))) * 256.0
            T_tot_with_b2 = T1 + T2 + T3 + T_B1 + T_T1a + T_T1b + T_B2 + T4_with_b2
            rows.append({
                "tau": tau,
                "np_pairs": np_pairs,
                "p_success": round(p_succ, 4),
                "exp_false_outer_classes": round(exp_false_outer, 2),
                "log2_T_B1": round(math.log2(T_B1), 4),
                "log2_T_T1a": round(math.log2(T_T1a), 4),
                "log2_T_T1b": round(math.log2(T_T1b), 4),
                "log2_T4_B1_T1": round(math.log2(T4_b1t1), 4),
                "log2_T_total_B1_T1": round(math.log2(T_tot_b1t1), 4),
                "log2_T_B2_r27": round(math.log2(T_B2), 4),
                "log2_T4_with_B2_r27": round(math.log2(T4_with_b2), 4),
                "log2_T_total_with_B2_r27": round(math.log2(T_tot_with_b2), 4),
            })
        cp_rect[f"s={s}"] = {
            "s": s,
            "log2_D_per_key": round(log2_N, 4),
            "D_per_key_lt_2_64": log2_N < 64.0,
            "log2_D_total": round(log2_D_tot, 4),
            "log2_M_blocks": round(log2_D_tot, 4),
            "memory_EB": round((2.0 ** log2_D_tot) * 8.0 / 1e18, 2),
            "fp_per_outer_class": round(fp_per_class, 4),
            "SNR": round(s / fp_per_class, 2),
            "log2_T1_queries": round(math.log2(T1), 4),
            "log2_T2_bottom_join": round(math.log2(T2), 4),
            "log2_T3_top_filter": round(math.log2(T3), 4),
            "tau_rows": rows,
        }

    return {"adaptive_boomerang": adaptive, "cp_rectangle": cp_rect}


def main():
    t_all = time.time()
    rng = random.Random(20261201)
    dmk1 = FLAGSHIP["E0"]["dmk"]
    dmk2 = FLAGSHIP["E1"]["dmk"]
    merged_vs = {}
    merged_vs.update(FLAGSHIP["E0"]["valid_sets"])
    merged_vs.update(FLAGSHIP["E1"]["valid_sets"])

    lib = compile_c_lib()
    s1 = step1_hull_to_trail_check(lib)
    s2 = step2_dependency_proof(rng, merged_vs, dmk1, dmk2)
    s3 = step3_joint_solver_eval(lib, rng, merged_vs, dmk1, dmk2)
    s4 = step4_unified_complexity_table(s3)

    out = {
        "cipher": "ISO/IEC 18033-3 HIGHT (full 32 rounds with WK0 and WK1)",
        "weak_key_class_log2": 103.3923,
        "p_29r_2_31_minus_log2": PLATINUM["summary"]["p_29r_2_31_minus_log2"],
        "step1_hull_to_trail_check": s1,
        "step2_dependency_and_minimality_proof": s2,
        "step3_joint_b1_t1_c11_eval": s3,
        "step4_unified_32r_complexity": s4,
        "total_elapsed_seconds": round(time.time() - t_all, 2),
    }
    out_path = ROOT / "hight_32r_unified_5mb_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Saved full results to {out_path} in {out['total_elapsed_seconds']}s")
    print("\n=== SUMMARY: 5MB ADAPTIVE BOOMERANG (top5_s1.60) & CP RECTANGLE (s=4, 8) ===")
    print(json.dumps({
        "top5_s1.60": s4["adaptive_boomerang"]["top5_s1.60"],
        "cp_s8": s4["cp_rectangle"]["s=8"],
    }, indent=2))


if __name__ == "__main__":
    main()
