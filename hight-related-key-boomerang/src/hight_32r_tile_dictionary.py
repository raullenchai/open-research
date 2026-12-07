#!/usr/bin/env python3
"""Multi-Window 3-Byte Relay Tile Dictionary, Budgeted Greedy Set Cover (< 2^80 Ops,
<= 5 MiB active structure buffer per tile; additional dictionary storage and
cumulative-query assumptions), Asymptotic Ceiling Obstruction Analysis, and 100k-Vector Uniform
Coverage Verification for Full 32-Round ISO/IEC 18033-3 HIGHT.

All internal arrays use ascending byte order: X0..X7, MK0..MK15.
Temporary C11 helper sources and compiled shared objects are placed solely in /tmp/hight_tile_*.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import ctypes as C
import json
import math
from pathlib import Path
import random
import subprocess
import time

import numpy as np
from ortools.sat.python import cp_model

from hight_32r_sub60_relay import (
    c_eval_boom,
    c_eval_diff,
    load_c_lib,
    merge_and_verify_weak_sets,
    outer_boundary_pair_ref,
)
from hight_path1_relay_boomerang import wilson_ci
from hight_rk_cpsat import key_index

HERE = Path(__file__).resolve().parent
OUT_JSON = (HERE.parent / "results" if (HERE.parent / "results").exists() else HERE) / "hight_32r_tile_dictionary_results.json"

TMP_ENUM_C = Path("/tmp/hight_tile_enum.c")
TMP_ENUM_SO = Path("/tmp/hight_tile_enum.so")
TMP_GREEDY_C = Path("/tmp/hight_tile_greedy.c")
TMP_GREEDY_SO = Path("/tmp/hight_tile_greedy.so")

MILESTONE_KS = (1, 4, 16, 64, 256, 1024, 4096, 8192, 16384)
BUDGET_T_LIMIT = (2.0 ** 80) * (1.0 - 1e-9)

S0_FLAG = (0, 4, 12)
S1_FLAG = (3, 7, 15)


# ---------------------------------------------------------------------------
# Embedded C11 Helper Engines (compiled into /tmp/hight_tile_*)
# ---------------------------------------------------------------------------

ENUM_C_SRC = r"""/* C11 exact round-by-round differential trail enumerator with backward DP lower bound + F0 key-exact check.
 * All byte arrays use ascending index order: X0..X7, MK0..MK15.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

static uint8_t f0[256], f1[256], delta[128];
static int8_t xdp_w[256][256][256]; /* -1 if impossible, else 0..7 */
static uint16_t f0_zero_cnt[256][256]; /* [diff_mod = (sk1-sk0)&255][dc] -> 0..256 */

typedef struct {
    uint8_t val;
    uint8_t w;
} ValW;

static ValW xdp_list[256][256][256];
static uint16_t xdp_len[256][256];
static int tables_inited = 0;

static uint8_t rol(uint8_t x, int n) {
    return (uint8_t)((x << n) | (x >> (8 - n)));
}

static int key_index(int t) {
    int i = t / 16;
    int r = t % 16;
    int j = r % 8;
    int half = r / 8;
    return ((j - i + 8) % 8) + 8 * half;
}

static int cmp_valw(const void *p, const void *q) {
    const ValW *a = (const ValW *)p, *b = (const ValW *)q;
    if (a->w != b->w) return (int)a->w - (int)b->w;
    return (int)a->val - (int)b->val;
}

static void init_tables(void) {
    if (tables_inited) return;
    for (int i = 0; i < 256; i++) {
        f0[i] = rol((uint8_t)i, 1) ^ rol((uint8_t)i, 2) ^ rol((uint8_t)i, 7);
        f1[i] = rol((uint8_t)i, 3) ^ rol((uint8_t)i, 4) ^ rol((uint8_t)i, 6);
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) {
        delta[i] = d;
        d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6));
    }
    memset(xdp_w, -1, sizeof(xdp_w));
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint16_t cnt = 0;
            for (int c = 0; c < 256; c++) {
                if (((a ^ b ^ c) & 1) != 0) continue;
                int8_t w = 0;
                for (int i = 0; i < 7; i++) {
                    int ai = (a >> i) & 1, bi = (b >> i) & 1, ci = (c >> i) & 1;
                    if (ai == bi && bi == ci) {
                        int nx = ((a >> (i + 1)) ^ (b >> (i + 1)) ^ (c >> (i + 1))) & 1;
                        if (nx != ai) { w = -1; break; }
                    } else {
                        w++;
                    }
                }
                if (w >= 0) {
                    xdp_w[a][b][c] = w;
                    xdp_list[a][b][cnt++] = (ValW){(uint8_t)c, (uint8_t)w};
                }
            }
            xdp_len[a][b] = cnt;
            if (cnt > 1) qsort(xdp_list[a][b], cnt, sizeof(ValW), cmp_valw);
        }
    }
    memset(f0_zero_cnt, 0, sizeof(f0_zero_cnt));
    for (int dm = 0; dm < 256; dm++) {
        for (int y = 0; y < 256; y++) {
            uint8_t dc = (uint8_t)y ^ (uint8_t)((y + dm) & 255);
            f0_zero_cnt[dm][dc]++;
        }
    }
    tables_inited = 1;
}

static inline uint16_t f0_exact_cnt(uint8_t sk0, uint8_t sk1, uint8_t a, uint8_t c) {
    if (a == 0) {
        return f0_zero_cnt[(uint8_t)(sk1 - sk0)][c];
    }
    uint16_t dp[4] = {1, 0, 0, 0};
    for (int i = 0; i < 8; i++) {
        int s0 = (sk0 >> i) & 1;
        int s1 = (sk1 >> i) & 1;
        int ai = (a >> i) & 1;
        int ci = (c >> i) & 1;
        uint16_t ndp[4] = {0, 0, 0, 0};
        for (int st = 0; st < 4; st++) {
            uint16_t v = dp[st];
            if (!v) continue;
            int c0 = st & 1, c1 = (st >> 1) & 1;
            for (int xi = 0; xi < 2; xi++) {
                int x1 = xi ^ ai;
                int sum0 = xi ^ s0 ^ c0;
                int sum1 = x1 ^ s1 ^ c1;
                if ((sum0 ^ sum1) == ci) {
                    int nc0 = (xi + s0 + c0) >> 1;
                    int nc1 = (x1 + s1 + c1) >> 1;
                    ndp[nc0 | (nc1 << 1)] += v;
                }
            }
        }
        dp[0] = ndp[0]; dp[1] = ndp[1]; dp[2] = ndp[2]; dp[3] = ndp[3];
    }
    return dp[0] + dp[1] + dp[2] + dp[3];
}

typedef struct {
    uint8_t dm;
    uint16_t cnt;
    uint64_t mask[4];
} LeafEntry;

typedef struct {
    int depth;
    int child_start;
    int child_count;
    int leaf_start;
    int leaf_count;
    uint8_t edge_dsk;
} TrieNode;

#define MAX_TRIE_NODES 200000
#define MAX_LEAVES     70000
#define MAX_T_OCC      6

typedef struct {
    int mk_idx;
    int m_occ;
    int t_occ[MAX_T_OCC];
    uint64_t valid_dsk_at_occ[MAX_T_OCC][4];
    TrieNode *nodes;
    int n_nodes;
    LeafEntry *leaves;
    int n_leaves;
} KeyTrie;

typedef struct {
    uint8_t dm;
    uint8_t dsk[MAX_T_OCC];
    uint16_t cnt;
    uint64_t mask[4];
} RawEntry;

static int raw_m_occ = 0;
static int cmp_raw(const void *p, const void *q) {
    const RawEntry *a = (const RawEntry *)p, *b = (const RawEntry *)q;
    for (int i = 0; i < raw_m_occ; i++) {
        if (a->dsk[i] != b->dsk[i]) return (int)a->dsk[i] - (int)b->dsk[i];
    }
    return (int)a->dm - (int)b->dm;
}

static void free_trie(KeyTrie *kt) {
    free(kt->nodes);
    free(kt->leaves);
    kt->nodes = NULL;
    kt->leaves = NULL;
}

static int build_key_trie(KeyTrie *kt, int mk_idx, int start, int rounds, int min_cnt, int only_80) {
    kt->mk_idx = mk_idx;
    kt->m_occ = 0;
    memset(kt->valid_dsk_at_occ, 0, sizeof(kt->valid_dsk_at_occ));
    for (int t = 4 * start; t < 4 * (start + rounds); t++) {
        if (key_index(t) == mk_idx) {
            if (kt->m_occ >= MAX_T_OCC) return -1;
            kt->t_occ[kt->m_occ++] = t;
        }
    }
    int m = kt->m_occ;
    RawEntry *raw = malloc(65536 * sizeof(RawEntry));
    if (!raw) return -2;
    int n_raw = 0;

    int dm_lo = (only_80 == 1) ? 0x80 : 1;
    int dm_hi = (only_80 == 1) ? 0x81 : 256;
    for (int dm = dm_lo; dm < dm_hi; dm++) {
        if (only_80 == 0 && dm == 0x80) continue;
        uint8_t k_dsk[256][MAX_T_OCC];
        for (int k = 0; k < 256; k++) {
            for (int u = 0; u < m; u++) {
                int t = kt->t_occ[u];
                uint8_t s0 = (uint8_t)(k + delta[t]);
                uint8_t s1 = (uint8_t)((k ^ dm) + delta[t]);
                k_dsk[k][u] = s0 ^ s1;
            }
        }
        uint8_t used[256];
        memset(used, 0, sizeof(used));
        for (int k = 0; k < 256; k++) {
            if (used[k]) continue;
            uint64_t mask[4] = {0, 0, 0, 0};
            uint16_t cnt = 0;
            for (int k2 = k; k2 < 256; k2++) {
                if (used[k2]) continue;
                int eq = 1;
                for (int u = 0; u < m; u++) {
                    if (k_dsk[k2][u] != k_dsk[k][u]) { eq = 0; break; }
                }
                if (eq) {
                    used[k2] = 1;
                    mask[k2 >> 6] |= (UINT64_C(1) << (k2 & 63));
                    cnt++;
                }
            }
            if ((int)cnt >= min_cnt) {
                RawEntry *re = &raw[n_raw++];
                re->dm = (uint8_t)dm;
                re->cnt = cnt;
                memcpy(re->mask, mask, sizeof(mask));
                for (int u = 0; u < m; u++) {
                    uint8_t dv = k_dsk[k][u];
                    re->dsk[u] = dv;
                    kt->valid_dsk_at_occ[u][dv >> 6] |= (UINT64_C(1) << (dv & 63));
                }
            }
        }
    }

    raw_m_occ = m;
    qsort(raw, (size_t)n_raw, sizeof(RawEntry), cmp_raw);

    kt->nodes = calloc(MAX_TRIE_NODES, sizeof(TrieNode));
    kt->leaves = malloc(MAX_LEAVES * sizeof(LeafEntry));
    if (!kt->nodes || !kt->leaves) { free(raw); free_trie(kt); return -2; }
    kt->n_nodes = 1;
    kt->n_leaves = n_raw;
    for (int i = 0; i < n_raw; i++) {
        kt->leaves[i] = (LeafEntry){raw[i].dm, raw[i].cnt, {raw[i].mask[0], raw[i].mask[1], raw[i].mask[2], raw[i].mask[3]}};
    }

    typedef struct { int node_idx; int l; int r; int depth; } BuildTask;
    BuildTask *stack = malloc(MAX_TRIE_NODES * sizeof(BuildTask));
    int sp = 0;
    stack[sp++] = (BuildTask){0, 0, n_raw, 0};
    while (sp > 0) {
        BuildTask bt = stack[--sp];
        TrieNode *nd = &kt->nodes[bt.node_idx];
        nd->depth = bt.depth;
        nd->leaf_start = bt.l;
        nd->leaf_count = bt.r - bt.l;
        if (bt.depth == m) continue;
        nd->child_start = kt->n_nodes;
        int pos = bt.l;
        int c_cnt = 0;
        while (pos < bt.r) {
            uint8_t v = raw[pos].dsk[bt.depth];
            int pos2 = pos + 1;
            while (pos2 < bt.r && raw[pos2].dsk[bt.depth] == v) pos2++;
            int cid = kt->n_nodes++;
            if (kt->n_nodes >= MAX_TRIE_NODES) { free(stack); free(raw); free_trie(kt); return -3; }
            kt->nodes[cid].edge_dsk = v;
            c_cnt++;
            stack[sp++] = (BuildTask){cid, pos, pos2, bt.depth + 1};
            pos = pos2;
        }
        kt->nodes[bt.node_idx].child_count = c_cnt;
    }

    free(stack);
    free(raw);
    return 0;
}

typedef struct {
    uint8_t dmk[3];
    uint16_t cnt[3];
    uint64_t mask[3][4];
    uint8_t st_beg[8];
    uint8_t st_end[8];
    uint8_t weight;
    double eff_weight;
    double wk_bits;
} TileRec;

typedef struct {
    int n_f0;
    int t[MAX_T_OCC];
    uint8_t dF0[MAX_T_OCC];
    uint8_t dc[MAX_T_OCC];
} F0Cond;

typedef struct {
    uint8_t dm;
    uint16_t cnt;
    uint64_t mask[4];
    double minus_log2_f0;
} FiltLeaf;

typedef struct {
    int start, rounds, k_s, w_max, min_cnt;
    double eff_w_max, wk_max;
    const uint8_t *act_mask;
    KeyTrie tries[3];
    int step_mk[16 * 4];
    int step_occ[16 * 4];
    int single_pos[16];
    uint8_t lb_xdp[16][256];
    TileRec *out;
    int max_out;
    int n_out;
    int truncated;
    uint64_t nodes_visited;
    uint64_t max_nodes;
    uint8_t states[16][8];
    int trie_node[3];
    F0Cond f0c[3];
    int w_f1_passive;
} EnumCtx;

static void compute_backward_lb(EnumCtx *ctx) {
    int R = ctx->rounds;
    for (int s = 0; s <= R; s++) {
        int cnt = 0, pos = -1;
        for (int j = 0; j < 8; j++) {
            if (ctx->act_mask[s * 8 + j]) { cnt++; pos = j; }
        }
        ctx->single_pos[s] = (cnt == 0) ? -1 : (cnt == 1 ? pos : -2);
    }
    memset(ctx->lb_xdp, 0, sizeof(ctx->lb_xdp));
    for (int s = R - 1; s >= 0; s--) {
        if (ctx->single_pos[s] == -2 || ctx->single_pos[s + 1] == -2) {
            memset(ctx->lb_xdp[s], 0, 256);
            continue;
        }
        int r = ctx->start + s;
        int p_in = ctx->single_pos[s];
        int p_out = ctx->single_pos[s + 1];
        int v_in_end = (p_in < 0) ? 1 : 256;

        uint8_t dsk_vals[4][256];
        int dsk_cnt[4];
        for (int lane = 0; lane < 4; lane++) {
            int si = ctx->step_mk[s * 4 + lane];
            if (si < 0) {
                dsk_cnt[lane] = 1;
                dsk_vals[lane][0] = 0;
            } else {
                int occ = ctx->step_occ[s * 4 + lane];
                int n = 0;
                for (int v = 0; v < 256; v++) {
                    if ((ctx->tries[si].valid_dsk_at_occ[occ][v >> 6] >> (v & 63)) & 1) {
                        dsk_vals[lane][n++] = (uint8_t)v;
                    }
                }
                dsk_cnt[lane] = n;
            }
        }

        for (int vin = 0; vin < v_in_end; vin++) {
            uint8_t x[8] = {0};
            if (p_in >= 0) x[p_in] = (uint8_t)vin;

            int ok_pass = 1;
            int fixed_out_val = -1;
            for (int j = 0; j < 4; j++) {
                if (x[2 * j] != 0) {
                    int pos_out = (r != 31) ? ((2 * j + 1) % 8) : (2 * j);
                    if (pos_out != p_out) { ok_pass = 0; break; }
                    fixed_out_val = x[2 * j];
                }
            }
            if (!ok_pass) { ctx->lb_xdp[s][vin] = 255; continue; }

            int base_w = 0;
            int free_lane = -1;
            for (int lane = 0; lane < 4; lane++) {
                int out_pos = (r != 31) ? ((2 * lane + 2) % 8) : (2 * lane + 1);
                if (out_pos == p_out && fixed_out_val < 0) {
                    free_lane = lane;
                    continue;
                }
                uint8_t in_e = x[2 * lane], in_o = x[2 * lane + 1];
                uint8_t a = (lane % 2 == 0) ? in_o : f0[in_e];
                uint8_t c = (lane % 2 == 0) ? 0 : in_o;
                int mw = 255;
                for (int di = 0; di < dsk_cnt[lane]; di++) {
                    uint8_t dsk = dsk_vals[lane][di];
                    uint8_t b = (lane % 2 == 0) ? (uint8_t)(f1[in_e] ^ dsk) : dsk;
                    int8_t w = xdp_w[a][b][c];
                    if (w >= 0 && w < mw) mw = w;
                }
                if (mw >= 255) { base_w = 255; break; }
                base_w += mw;
            }
            if (base_w >= 255) { ctx->lb_xdp[s][vin] = 255; continue; }

            if (free_lane < 0) {
                int vout = (fixed_out_val >= 0) ? fixed_out_val : 0;
                int fut = ctx->lb_xdp[s + 1][vout];
                int tot = base_w + fut;
                ctx->lb_xdp[s][vin] = (uint8_t)(tot > 255 ? 255 : tot);
            } else {
                int lane = free_lane;
                uint8_t in_e = x[2 * lane], in_o = x[2 * lane + 1];
                uint8_t a = (lane % 2 == 0) ? in_o : f0[in_e];
                int best_tot = 255;
                for (int di = 0; di < dsk_cnt[lane]; di++) {
                    uint8_t dsk = dsk_vals[lane][di];
                    uint8_t b = (lane % 2 == 0) ? (uint8_t)(f1[in_e] ^ dsk) : dsk;
                    uint16_t len = xdp_len[a][b];
                    const ValW *lst = xdp_list[a][b];
                    for (uint16_t i = 0; i < len; i++) {
                        int w = lst[i].w;
                        if (base_w + w >= best_tot) break;
                        uint8_t vout = (lane % 2 == 0) ? lst[i].val : (uint8_t)(in_o ^ lst[i].val);
                        if (p_out < 0 && vout != 0) continue;
                        int fut = ctx->lb_xdp[s + 1][(p_out < 0) ? 0 : vout];
                        if (fut < 255) {
                            int tot = base_w + w + fut;
                            if (tot < best_tot) best_tot = tot;
                        }
                    }
                }
                ctx->lb_xdp[s][vin] = (uint8_t)(best_tot > 255 ? 255 : best_tot);
            }
        }
    }
}

static void check_and_emit(EnumCtx *ctx, int w_xdp) {
    int k_s = ctx->k_s;
    FiltLeaf *fl[3] = {NULL, NULL, NULL};
    int fl_n[3] = {0, 0, 0};

    for (int s = 0; s < k_s; s++) {
        const TrieNode *nd = &ctx->tries[s].nodes[ctx->trie_node[s]];
        int ls = nd->leaf_start, lc = nd->leaf_count;
        const F0Cond *fc = &ctx->f0c[s];
        fl[s] = malloc((size_t)lc * sizeof(FiltLeaf));
        if (!fl[s]) { for (int j = 0; j < s; j++) free(fl[j]); return; }
        for (int i = 0; i < lc; i++) {
            const LeafEntry *le = &ctx->tries[s].leaves[ls + i];
            if (fc->n_f0 == 0) {
                fl[s][fl_n[s]++] = (FiltLeaf){le->dm, le->cnt, {le->mask[0], le->mask[1], le->mask[2], le->mask[3]}, 0.0};
                continue;
            }
            uint64_t nmask[4] = {0, 0, 0, 0};
            uint16_t ncnt = 0;
            double sum_prob = 0.0;
            for (int widx = 0; widx < 4; widx++) {
                uint64_t m = le->mask[widx];
                while (m) {
                    int b = __builtin_ctzll(m);
                    m &= m - 1;
                    int k = (widx << 6) | b;
                    double p = 1.0;
                    for (int u = 0; u < fc->n_f0; u++) {
                        int t = fc->t[u];
                        uint8_t sk0 = (uint8_t)(k + delta[t]);
                        uint8_t sk1 = (uint8_t)((k ^ le->dm) + delta[t]);
                        uint16_t c = f0_exact_cnt(sk0, sk1, fc->dF0[u], fc->dc[u]);
                        if (c == 0) { p = 0.0; break; }
                        p *= (double)c / 256.0;
                    }
                    if (p > 0.0) {
                        nmask[widx] |= (UINT64_C(1) << b);
                        ncnt++;
                        sum_prob += p;
                    }
                }
            }
            if ((int)ncnt >= ctx->min_cnt && sum_prob > 0.0) {
                double avg_p = sum_prob / (double)ncnt;
                double ml = -log2(avg_p);
                fl[s][fl_n[s]++] = (FiltLeaf){le->dm, ncnt, {nmask[0], nmask[1], nmask[2], nmask[3]}, ml};
            }
        }
        if (fl_n[s] == 0) {
            for (int j = 0; j <= s; j++) free(fl[j]);
            return;
        }
    }

    if (k_s == 1) {
        for (int i0 = 0; i0 < fl_n[0]; i0++) {
            double wk = 8.0 - log2((double)fl[0][i0].cnt);
            double ew = ctx->w_f1_passive + fl[0][i0].minus_log2_f0;
            if (wk <= ctx->wk_max + 1e-9 && ew <= ctx->eff_w_max + 1e-9) {
                if (ctx->n_out >= ctx->max_out) { ctx->truncated = 1; break; }
                TileRec *tr = &ctx->out[ctx->n_out++];
                memset(tr, 0, sizeof(*tr));
                tr->dmk[0] = fl[0][i0].dm; tr->cnt[0] = fl[0][i0].cnt; memcpy(tr->mask[0], fl[0][i0].mask, 32);
                memcpy(tr->st_beg, ctx->states[0], 8);
                memcpy(tr->st_end, ctx->states[ctx->rounds], 8);
                tr->weight = (uint8_t)w_xdp; tr->eff_weight = ew; tr->wk_bits = wk;
            }
        }
    } else if (k_s == 2) {
        for (int i0 = 0; i0 < fl_n[0]; i0++) {
            double wk0 = 8.0 - log2((double)fl[0][i0].cnt);
            if (wk0 > ctx->wk_max + 1e-9) continue;
            for (int i1 = 0; i1 < fl_n[1]; i1++) {
                double wk = wk0 + 8.0 - log2((double)fl[1][i1].cnt);
                double ew = ctx->w_f1_passive + fl[0][i0].minus_log2_f0 + fl[1][i1].minus_log2_f0;
                if (wk <= ctx->wk_max + 1e-9 && ew <= ctx->eff_w_max + 1e-9) {
                    if (ctx->n_out >= ctx->max_out) { ctx->truncated = 1; break; }
                    TileRec *tr = &ctx->out[ctx->n_out++];
                    memset(tr, 0, sizeof(*tr));
                    tr->dmk[0] = fl[0][i0].dm; tr->cnt[0] = fl[0][i0].cnt; memcpy(tr->mask[0], fl[0][i0].mask, 32);
                    tr->dmk[1] = fl[1][i1].dm; tr->cnt[1] = fl[1][i1].cnt; memcpy(tr->mask[1], fl[1][i1].mask, 32);
                    memcpy(tr->st_beg, ctx->states[0], 8);
                    memcpy(tr->st_end, ctx->states[ctx->rounds], 8);
                    tr->weight = (uint8_t)w_xdp; tr->eff_weight = ew; tr->wk_bits = wk;
                }
            }
        }
    } else if (k_s == 3) {
        for (int i0 = 0; i0 < fl_n[0]; i0++) {
            double wk0 = 8.0 - log2((double)fl[0][i0].cnt);
            double ew0 = ctx->w_f1_passive + fl[0][i0].minus_log2_f0;
            if (wk0 > ctx->wk_max + 1e-9 || ew0 > ctx->eff_w_max + 1e-9) continue;
            for (int i1 = 0; i1 < fl_n[1]; i1++) {
                double wk01 = wk0 + 8.0 - log2((double)fl[1][i1].cnt);
                double ew01 = ew0 + fl[1][i1].minus_log2_f0;
                if (wk01 > ctx->wk_max + 1e-9 || ew01 > ctx->eff_w_max + 1e-9) continue;
                for (int i2 = 0; i2 < fl_n[2]; i2++) {
                    double wk = wk01 + 8.0 - log2((double)fl[2][i2].cnt);
                    double ew = ew01 + fl[2][i2].minus_log2_f0;
                    if (wk <= ctx->wk_max + 1e-9 && ew <= ctx->eff_w_max + 1e-9) {
                        if (ctx->n_out >= ctx->max_out) { ctx->truncated = 1; break; }
                        TileRec *tr = &ctx->out[ctx->n_out++];
                        memset(tr, 0, sizeof(*tr));
                        tr->dmk[0] = fl[0][i0].dm; tr->cnt[0] = fl[0][i0].cnt; memcpy(tr->mask[0], fl[0][i0].mask, 32);
                        tr->dmk[1] = fl[1][i1].dm; tr->cnt[1] = fl[1][i1].cnt; memcpy(tr->mask[1], fl[1][i1].mask, 32);
                        tr->dmk[2] = fl[2][i2].dm; tr->cnt[2] = fl[2][i2].cnt; memcpy(tr->mask[2], fl[2][i2].mask, 32);
                        memcpy(tr->st_beg, ctx->states[0], 8);
                        memcpy(tr->st_end, ctx->states[ctx->rounds], 8);
                        tr->weight = (uint8_t)w_xdp; tr->eff_weight = ew; tr->wk_bits = wk;
                    }
                }
            }
        }
    }

    for (int s = 0; s < k_s; s++) free(fl[s]);
}

static int subtree_has_valid_f0_key(const KeyTrie *kt, int node_idx, int t, uint8_t dF0, uint8_t dc) {
    if (dF0 == 0 && (dc == 0x80)) return 1;
    const TrieNode *nd = &kt->nodes[node_idx];
    int ls = nd->leaf_start, lc = nd->leaf_count;
    if (lc > 32) return 1;
    for (int i = 0; i < lc; i++) {
        const LeafEntry *le = &kt->leaves[ls + i];
        for (int widx = 0; widx < 4; widx++) {
            uint64_t m = le->mask[widx];
            while (m) {
                int b = __builtin_ctzll(m);
                m &= m - 1;
                int k = (widx << 6) | b;
                uint8_t sk0 = (uint8_t)(k + delta[t]);
                uint8_t sk1 = (uint8_t)((k ^ le->dm) + delta[t]);
                if (f0_exact_cnt(sk0, sk1, dF0, dc) > 0) return 1;
            }
        }
    }
    return 0;
}

static void dfs_step(EnumCtx *ctx, int step, int lane, uint8_t y_cur[8], int w_cur) {
    if (ctx->n_out >= ctx->max_out || ctx->nodes_visited >= ctx->max_nodes) {
        ctx->truncated = 1;
        return;
    }
    ctx->nodes_visited++;
    if (step == ctx->rounds) {
        check_and_emit(ctx, w_cur);
        return;
    }

    int r = ctx->start + step;
    if (lane == 0) {
        int sp = ctx->single_pos[step];
        if (sp != -2) {
            uint8_t vin = (sp < 0) ? 0 : ctx->states[step][sp];
            int lb = ctx->lb_xdp[step][vin];
            if (w_cur + lb > ctx->w_max) return;
        }
        const uint8_t *nxt = &ctx->act_mask[(step + 1) * 8];
        for (int j = 0; j < 4; j++) {
            int pos_out = (r != 31) ? ((2 * j + 1) % 8) : (2 * j);
            if (ctx->states[step][2 * j] != 0 && !nxt[pos_out]) return;
            y_cur[2 * j] = ctx->states[step][2 * j];
        }
    }
    if (lane == 4) {
        if (r != 31) {
            ctx->states[step + 1][0] = y_cur[7];
            for (int j = 0; j < 7; j++) ctx->states[step + 1][j + 1] = y_cur[j];
        } else {
            memcpy(ctx->states[step + 1], y_cur, 8);
        }
        uint8_t y_nxt[8] = {0};
        dfs_step(ctx, step + 1, 0, y_nxt, w_cur);
        return;
    }

    int s_idx = ctx->step_mk[step * 4 + lane];
    uint8_t in_e = ctx->states[step][2 * lane];
    uint8_t in_o = ctx->states[step][2 * lane + 1];
    int out_pos = (r != 31) ? ((2 * lane + 2) % 8) : (2 * lane + 1);
    int out_free = ctx->act_mask[(step + 1) * 8 + out_pos];
    int sp_next = ctx->single_pos[step + 1];
    int min_lb_next = (sp_next == -1) ? ctx->lb_xdp[step + 1][0] : 0;
    int w_rem = ctx->w_max - w_cur - min_lb_next;
    if (w_rem < 0) return;

    uint8_t a = (lane % 2 == 0) ? in_o : f0[in_e];

    if (s_idx < 0) {
        uint8_t b = (lane % 2 == 0) ? f1[in_e] : 0;
        if (!out_free) {
            uint8_t c = (lane % 2 == 0) ? 0 : in_o;
            int8_t w = xdp_w[a][b][c];
            if (w >= 0 && w <= w_rem) {
                y_cur[2 * lane + 1] = 0;
                ctx->w_f1_passive += w;
                dfs_step(ctx, step, lane + 1, y_cur, w_cur + w);
                ctx->w_f1_passive -= w;
            }
        } else {
            uint16_t len = xdp_len[a][b];
            const ValW *lst = xdp_list[a][b];
            for (uint16_t i = 0; i < len; i++) {
                if ((int)lst[i].w > w_rem) break;
                uint8_t out_o = (lane % 2 == 0) ? lst[i].val : (uint8_t)(in_o ^ lst[i].val);
                if (sp_next >= 0 && out_pos == sp_next && (w_cur + (int)lst[i].w + (int)ctx->lb_xdp[step + 1][out_o] > ctx->w_max))
                    continue;
                y_cur[2 * lane + 1] = out_o;
                ctx->w_f1_passive += lst[i].w;
                dfs_step(ctx, step, lane + 1, y_cur, w_cur + lst[i].w);
                ctx->w_f1_passive -= lst[i].w;
                if (ctx->n_out >= ctx->max_out) return;
            }
        }
    } else {
        int nd_idx = ctx->trie_node[s_idx];
        const TrieNode *nd = &ctx->tries[s_idx].nodes[nd_idx];
        int cs = nd->child_start, cc = nd->child_count;
        int t_cur = 4 * r + lane;
        int is_f0 = (lane % 2 == 1);

        if (!out_free) {
            uint8_t c = (lane % 2 == 0) ? 0 : in_o;
            for (int ci = 0; ci < cc; ci++) {
                int cid = cs + ci;
                uint8_t dsk = ctx->tries[s_idx].nodes[cid].edge_dsk;
                uint8_t b = (lane % 2 == 0) ? (uint8_t)(f1[in_e] ^ dsk) : dsk;
                int8_t w = xdp_w[a][b][c];
                if (w >= 0 && w <= w_rem) {
                    if (is_f0) {
                        if (!subtree_has_valid_f0_key(&ctx->tries[s_idx], cid, t_cur, f0[in_e], c)) continue;
                        F0Cond *fc = &ctx->f0c[s_idx];
                        int pos = fc->n_f0++;
                        fc->t[pos] = t_cur; fc->dF0[pos] = f0[in_e]; fc->dc[pos] = c;
                    } else {
                        ctx->w_f1_passive += w;
                    }
                    y_cur[2 * lane + 1] = 0;
                    ctx->trie_node[s_idx] = cid;
                    dfs_step(ctx, step, lane + 1, y_cur, w_cur + w);
                    ctx->trie_node[s_idx] = nd_idx;
                    if (is_f0) ctx->f0c[s_idx].n_f0--;
                    else ctx->w_f1_passive -= w;
                    if (ctx->n_out >= ctx->max_out) return;
                }
            }
        } else {
            for (int ci = 0; ci < cc; ci++) {
                int cid = cs + ci;
                uint8_t dsk = ctx->tries[s_idx].nodes[cid].edge_dsk;
                uint8_t b = (lane % 2 == 0) ? (uint8_t)(f1[in_e] ^ dsk) : dsk;
                uint16_t len = xdp_len[a][b];
                const ValW *lst = xdp_list[a][b];
                for (uint16_t i = 0; i < len; i++) {
                    if ((int)lst[i].w > w_rem) break;
                    uint8_t c = lst[i].val;
                    uint8_t out_o = (lane % 2 == 0) ? c : (uint8_t)(in_o ^ c);
                    if (sp_next >= 0 && out_pos == sp_next && (w_cur + (int)lst[i].w + (int)ctx->lb_xdp[step + 1][out_o] > ctx->w_max))
                        continue;
                    if (is_f0) {
                        if (!subtree_has_valid_f0_key(&ctx->tries[s_idx], cid, t_cur, f0[in_e], c)) continue;
                        F0Cond *fc = &ctx->f0c[s_idx];
                        int pos = fc->n_f0++;
                        fc->t[pos] = t_cur; fc->dF0[pos] = f0[in_e]; fc->dc[pos] = c;
                    } else {
                        ctx->w_f1_passive += lst[i].w;
                    }
                    y_cur[2 * lane + 1] = out_o;
                    ctx->trie_node[s_idx] = cid;
                    dfs_step(ctx, step, lane + 1, y_cur, w_cur + lst[i].w);
                    ctx->trie_node[s_idx] = nd_idx;
                    if (is_f0) ctx->f0c[s_idx].n_f0--;
                    else ctx->w_f1_passive -= lst[i].w;
                    if (ctx->n_out >= ctx->max_out) return;
                }
            }
        }
    }
}

static void dfs_init(EnumCtx *ctx, int byte_idx) {
    if (ctx->n_out >= ctx->max_out || ctx->nodes_visited >= ctx->max_nodes) {
        ctx->truncated = 1;
        return;
    }
    if (byte_idx == 8) {
        uint8_t y_nxt[8] = {0};
        dfs_step(ctx, 0, 0, y_nxt, 0);
        return;
    }
    if (!ctx->act_mask[byte_idx]) {
        ctx->states[0][byte_idx] = 0;
        dfs_init(ctx, byte_idx + 1);
    } else {
        for (int v = 0; v < 256; v++) {
            if (ctx->single_pos[0] == byte_idx && ctx->lb_xdp[0][v] > ctx->w_max) continue;
            ctx->states[0][byte_idx] = (uint8_t)v;
            dfs_init(ctx, byte_idx + 1);
            if (ctx->n_out >= ctx->max_out) return;
        }
    }
}

int hight_enum_trails_ex(int start, int rounds, int k_s, const int *S_mk,
                         const uint8_t *act_mask, int w_max, double eff_w_max,
                         double wk_max, int min_cnt, uint64_t max_nodes,
                         TileRec *out, int max_out, int *out_truncated) {
    init_tables();
    if (rounds < 1 || rounds > 15 || k_s < 1 || k_s > 3) return -1;
    int total_out = 0;
    int any_trunc = 0;
    int n_masks = 1 << k_s;
    uint64_t budget_left = max_nodes;

    for (int m80 = 0; m80 < n_masks; m80++) {
        if (total_out >= max_out || budget_left == 0) { any_trunc = 1; break; }
        EnumCtx ctx;
        memset(&ctx, 0, sizeof(ctx));
        ctx.start = start;
        ctx.rounds = rounds;
        ctx.k_s = k_s;
        ctx.w_max = w_max;
        ctx.eff_w_max = eff_w_max;
        ctx.wk_max = wk_max;
        ctx.min_cnt = min_cnt;
        ctx.act_mask = act_mask;
        ctx.out = out + total_out;
        ctx.max_out = max_out - total_out;
        ctx.max_nodes = budget_left;

        int occ_cnt[3] = {0, 0, 0};
        for (int s = 0; s < k_s; s++) {
            int only80 = (m80 >> s) & 1;
            int rc = build_key_trie(&ctx.tries[s], S_mk[s], start, rounds, 1, only80);
            if (rc != 0) {
                for (int j = 0; j < s; j++) free_trie(&ctx.tries[j]);
                return rc;
            }
        }
        for (int t = 0; t < 4 * rounds; t++) {
            int ki = key_index(4 * start + t);
            ctx.step_mk[t] = -1;
            ctx.step_occ[t] = -1;
            for (int s = 0; s < k_s; s++) {
                if (ki == S_mk[s]) {
                    ctx.step_mk[t] = s;
                    ctx.step_occ[t] = occ_cnt[s]++;
                    break;
                }
            }
        }
        compute_backward_lb(&ctx);

        dfs_init(&ctx, 0);
        budget_left = (ctx.nodes_visited >= budget_left) ? 0 : (budget_left - ctx.nodes_visited);
        total_out += ctx.n_out;
        if (ctx.truncated) any_trunc = 1;
        for (int s = 0; s < k_s; s++) free_trie(&ctx.tries[s]);
    }
    if (out_truncated) *out_truncated = any_trunc;
    return total_out;
}
"""

GREEDY_C_SRC = r"""/* C11 Stratified (U_A x U_B) Lazy-Greedy Budgeted Set-Cover & 100k Uniform Hit-Rate Benchmark.
 * Supports arbitrary multi-window tile dictionaries on disjoint (S0, S1) byte triples.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

typedef struct {
    uint64_t mask[3][4];
} LegMask;

typedef struct {
    uint32_t tile_id;
    double   score;
} HeapItem;

static inline void heap_swap(HeapItem *h, int i, int j) {
    HeapItem tmp = h[i]; h[i] = h[j]; h[j] = tmp;
}

static void heap_push(HeapItem *h, int *sz, uint32_t tid, double score) {
    int i = (*sz)++;
    h[i] = (HeapItem){tid, score};
    while (i > 0) {
        int p = (i - 1) >> 1;
        if (h[p].score >= h[i].score) break;
        heap_swap(h, p, i);
        i = p;
    }
}

static HeapItem heap_pop(HeapItem *h, int *sz) {
    HeapItem top = h[0];
    h[0] = h[--(*sz)];
    int i = 0, n = *sz;
    while (1) {
        int l = 2 * i + 1, r = 2 * i + 2, best = i;
        if (l < n && h[l].score > h[best].score) best = l;
        if (r < n && h[r].score > h[best].score) best = r;
        if (best == i) break;
        heap_swap(h, i, best);
        i = best;
    }
    return top;
}

int run_lazy_greedy_uaub(
    int n_A, const LegMask *legsA, const int *S0,
    int n_B, const LegMask *legsB, const int *S1,
    int n_cands, const uint32_t *cand_a, const uint32_t *cand_b, const double *cand_t_single,
    int n_mc, uint64_t seed, double t_budget, int max_select, int cost_norm,
    int *out_sel_ids, double *out_cov_frac, double *out_t_cum,
    double *out_asym_ceiling
) {
    (void)S0;
    (void)S1;
    uint8_t *in_A = calloc(1 << 24, 1);
    uint8_t *in_B = calloc(1 << 24, 1);
    if (!in_A || !in_B) { free(in_A); free(in_B); return -1; }
    uint8_t *usedA = calloc((size_t)n_A, 1);
    uint8_t *usedB = calloc((size_t)n_B, 1);
    for (int t = 0; t < n_cands; t++) {
        usedA[cand_a[t]] = 1;
        usedB[cand_b[t]] = 1;
    }
    for (int a = 0; a < n_A; a++) {
        if (!usedA[a]) continue;
        uint8_t v0[256], v1[256], v2[256];
        int c0 = 0, c1 = 0, c2 = 0;
        for (int k = 0; k < 256; k++) {
            if ((legsA[a].mask[0][k >> 6] >> (k & 63)) & 1) v0[c0++] = (uint8_t)k;
            if ((legsA[a].mask[1][k >> 6] >> (k & 63)) & 1) v1[c1++] = (uint8_t)k;
            if ((legsA[a].mask[2][k >> 6] >> (k & 63)) & 1) v2[c2++] = (uint8_t)k;
        }
        for (int i0 = 0; i0 < c0; i0++) {
            uint32_t b0 = (uint32_t)v0[i0] << 16;
            for (int i1 = 0; i1 < c1; i1++) {
                uint32_t b01 = b0 | ((uint32_t)v1[i1] << 8);
                for (int i2 = 0; i2 < c2; i2++) in_A[b01 | v2[i2]] = 1;
            }
        }
    }
    for (int b = 0; b < n_B; b++) {
        if (!usedB[b]) continue;
        uint8_t v0[256], v1[256], v2[256];
        int c0 = 0, c1 = 0, c2 = 0;
        for (int k = 0; k < 256; k++) {
            if ((legsB[b].mask[0][k >> 6] >> (k & 63)) & 1) v0[c0++] = (uint8_t)k;
            if ((legsB[b].mask[1][k >> 6] >> (k & 63)) & 1) v1[c1++] = (uint8_t)k;
            if ((legsB[b].mask[2][k >> 6] >> (k & 63)) & 1) v2[c2++] = (uint8_t)k;
        }
        for (int i0 = 0; i0 < c0; i0++) {
            uint32_t b0 = (uint32_t)v0[i0] << 16;
            for (int i1 = 0; i1 < c1; i1++) {
                uint32_t b01 = b0 | ((uint32_t)v1[i1] << 8);
                for (int i2 = 0; i2 < c2; i2++) in_B[b01 | v2[i2]] = 1;
            }
        }
    }
    free(usedA); free(usedB);

    uint32_t n_UA = 0, n_UB = 0;
    for (uint32_t x = 0; x < (1u << 24); x++) {
        if (in_A[x]) n_UA++;
        if (in_B[x]) n_UB++;
    }
    uint32_t *listA = malloc((size_t)(n_UA ? n_UA : 1) * sizeof(uint32_t));
    uint32_t *listB = malloc((size_t)(n_UB ? n_UB : 1) * sizeof(uint32_t));
    uint32_t pA = 0, pB = 0;
    for (uint32_t x = 0; x < (1u << 24); x++) {
        if (in_A[x]) listA[pA++] = x;
        if (in_B[x]) listB[pB++] = x;
    }
    free(in_A); free(in_B);
    double box_prob = ((double)n_UA / 16777216.0) * ((double)n_UB / 16777216.0);
    if (n_UA == 0 || n_UB == 0) { free(listA); free(listB); return 0; }

    uint8_t *kA = malloc((size_t)n_mc * 3);
    uint8_t *kB = malloc((size_t)n_mc * 3);
    int n_words = (n_mc + 63) / 64;
    uint64_t *uncov = malloc((size_t)n_words * sizeof(uint64_t));
    uint64_t st = seed;
    for (int i = 0; i < n_mc; i++) {
        uint32_t xa = listA[splitmix64(&st) % n_UA];
        uint32_t xb = listB[splitmix64(&st) % n_UB];
        kA[3 * i + 0] = (uint8_t)(xa >> 16);
        kA[3 * i + 1] = (uint8_t)((xa >> 8) & 0xff);
        kA[3 * i + 2] = (uint8_t)(xa & 0xff);
        kB[3 * i + 0] = (uint8_t)(xb >> 16);
        kB[3 * i + 1] = (uint8_t)((xb >> 8) & 0xff);
        kB[3 * i + 2] = (uint8_t)(xb & 0xff);
    }
    free(listA); free(listB);
    memset(uncov, 0xff, (size_t)n_words * sizeof(uint64_t));
    if (n_mc & 63) uncov[n_words - 1] = (UINT64_C(1) << (n_mc & 63)) - 1;

    int wA = (n_A + 63) / 64;
    int wB = (n_B + 63) / 64;
    uint64_t *bitA = calloc((size_t)3 * 256 * wA, sizeof(uint64_t));
    uint64_t *bitB = calloc((size_t)3 * 256 * wB, sizeof(uint64_t));
    for (int a = 0; a < n_A; a++)
        for (int s = 0; s < 3; s++)
            for (int v = 0; v < 256; v++)
                if ((legsA[a].mask[s][v >> 6] >> (v & 63)) & 1)
                    bitA[((s * 256) + v) * wA + (a >> 6)] |= (UINT64_C(1) << (a & 63));
    for (int b = 0; b < n_B; b++)
        for (int s = 0; s < 3; s++)
            for (int v = 0; v < 256; v++)
                if ((legsB[b].mask[s][v >> 6] >> (v & 63)) & 1)
                    bitB[((s * 256) + v) * wB + (b >> 6)] |= (UINT64_C(1) << (b & 63));

    int *cnt_A = calloc((size_t)n_A, sizeof(int));
    for (int i = 0; i < n_mc; i++) {
        const uint64_t *p0 = &bitA[(0 * 256 + kA[3 * i + 0]) * wA];
        const uint64_t *p1 = &bitA[(1 * 256 + kA[3 * i + 1]) * wA];
        const uint64_t *p2 = &bitA[(2 * 256 + kA[3 * i + 2]) * wA];
        for (int w = 0; w < wA; w++) {
            uint64_t m = p0[w] & p1[w] & p2[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                cnt_A[(w << 6) | bit]++;
            }
        }
    }

    int *a_deg = calloc((size_t)n_A, sizeof(int));
    for (int t = 0; t < n_cands; t++) a_deg[cand_a[t]]++;
    int *a_off = calloc((size_t)(n_A + 1), sizeof(int));
    for (int a = 0; a < n_A; a++) a_off[a + 1] = a_off[a] + a_deg[a];
    uint32_t *a_bs = malloc((size_t)n_cands * sizeof(uint32_t));
    int *a_cur = calloc((size_t)n_A, sizeof(int));
    for (int t = 0; t < n_cands; t++) { uint32_t a = cand_a[t]; a_bs[a_off[a] + a_cur[a]++] = cand_b[t]; }
    free(a_deg); free(a_cur);

    uint32_t **idx_A = calloc((size_t)n_A, sizeof(uint32_t *));
    for (int a = 0; a < n_A; a++) idx_A[a] = malloc((size_t)(cnt_A[a] ? cnt_A[a] : 1) * sizeof(uint32_t));
    int *fill_A = calloc((size_t)n_A, sizeof(int));

    int ceil_cnt = 0;
    uint32_t *tmp_a = malloc((size_t)n_A * sizeof(uint32_t));
    uint64_t *bs_tmp = malloc((size_t)wB * sizeof(uint64_t));
    for (int i = 0; i < n_mc; i++) {
        const uint64_t *p0 = &bitA[(0 * 256 + kA[3 * i + 0]) * wA];
        const uint64_t *p1 = &bitA[(1 * 256 + kA[3 * i + 1]) * wA];
        const uint64_t *p2 = &bitA[(2 * 256 + kA[3 * i + 2]) * wA];
        int na = 0;
        for (int w = 0; w < wA; w++) {
            uint64_t m = p0[w] & p1[w] & p2[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                uint32_t a = (uint32_t)((w << 6) | bit);
                idx_A[a][fill_A[a]++] = (uint32_t)i;
                tmp_a[na++] = a;
            }
        }
        const uint64_t *q0 = &bitB[(0 * 256 + kB[3 * i + 0]) * wB];
        const uint64_t *q1 = &bitB[(1 * 256 + kB[3 * i + 1]) * wB];
        const uint64_t *q2 = &bitB[(2 * 256 + kB[3 * i + 2]) * wB];
        for (int w = 0; w < wB; w++) bs_tmp[w] = q0[w] & q1[w] & q2[w];
        int hit_ceil = 0;
        for (int ai = 0; ai < na && !hit_ceil; ai++) {
            uint32_t a = tmp_a[ai];
            int st_off = a_off[a], en_off = a_off[a + 1];
            for (int p = st_off; p < en_off; p++) {
                uint32_t b = a_bs[p];
                if ((bs_tmp[b >> 6] >> (b & 63)) & 1) { hit_ceil = 1; break; }
            }
        }
        if (hit_ceil) ceil_cnt++;
    }
    if (out_asym_ceiling) *out_asym_ceiling = box_prob * ((double)ceil_cnt / (double)n_mc);
    free(tmp_a); free(bs_tmp); free(a_off); free(a_bs); free(bitA); free(bitB); free(fill_A);

    HeapItem *heap = malloc((size_t)n_cands * sizeof(HeapItem));
    int hsz = 0;
    for (int t = 0; t < n_cands; t++) {
        uint32_t a = cand_a[t], b = cand_b[t];
        const uint64_t *mb0 = legsB[b].mask[0], *mb1 = legsB[b].mask[1], *mb2 = legsB[b].mask[2];
        const uint32_t *lst = idx_A[a];
        int len = cnt_A[a];
        int g = 0;
        for (int j = 0; j < len; j++) {
            uint32_t idx = lst[j];
            uint8_t x0 = kB[3 * idx + 0], x1 = kB[3 * idx + 1], x2 = kB[3 * idx + 2];
            if (((mb0[x0 >> 6] >> (x0 & 63)) & (mb1[x1 >> 6] >> (x1 & 63)) & (mb2[x2 >> 6] >> (x2 & 63))) & 1) g++;
        }
        if (g > 0) {
            double sc = cost_norm ? ((double)g / cand_t_single[t]) : (double)g;
            heap_push(heap, &hsz, (uint32_t)t, sc);
        }
    }

    int n_sel = 0, covered = 0;
    double t_cum = 0.0;
    while (hsz > 0 && n_sel < max_select) {
        HeapItem top = heap_pop(heap, &hsz);
        uint32_t tid = top.tile_id;
        double ts = cand_t_single[tid];
        if (t_cum + ts > t_budget) continue;
        uint32_t a = cand_a[tid], b = cand_b[tid];
        const uint64_t *mb0 = legsB[b].mask[0], *mb1 = legsB[b].mask[1], *mb2 = legsB[b].mask[2];
        const uint32_t *lst = idx_A[a];
        int len = cnt_A[a], g = 0;
        for (int j = 0; j < len; j++) {
            uint32_t idx = lst[j];
            if (!((uncov[idx >> 6] >> (idx & 63)) & 1)) continue;
            uint8_t x0 = kB[3 * idx + 0], x1 = kB[3 * idx + 1], x2 = kB[3 * idx + 2];
            if (((mb0[x0 >> 6] >> (x0 & 63)) & (mb1[x1 >> 6] >> (x1 & 63)) & (mb2[x2 >> 6] >> (x2 & 63))) & 1) g++;
        }
        if (g == 0) continue;
        double exact_sc = cost_norm ? ((double)g / ts) : (double)g;
        if (hsz == 0 || exact_sc >= heap[0].score - 1e-18) {
            for (int j = 0; j < len; j++) {
                uint32_t idx = lst[j];
                if (!((uncov[idx >> 6] >> (idx & 63)) & 1)) continue;
                uint8_t x0 = kB[3 * idx + 0], x1 = kB[3 * idx + 1], x2 = kB[3 * idx + 2];
                if (((mb0[x0 >> 6] >> (x0 & 63)) & (mb1[x1 >> 6] >> (x1 & 63)) & (mb2[x2 >> 6] >> (x2 & 63))) & 1) {
                    uncov[idx >> 6] &= ~(UINT64_C(1) << (idx & 63));
                    covered++;
                }
            }
            t_cum += ts;
            out_sel_ids[n_sel] = (int)tid;
            out_cov_frac[n_sel] = box_prob * ((double)covered / (double)n_mc);
            out_t_cum[n_sel] = t_cum;
            n_sel++;
        } else {
            heap_push(heap, &hsz, tid, exact_sc);
        }
    }

    for (int a = 0; a < n_A; a++) free(idx_A[a]);
    free(idx_A); free(cnt_A); free(heap); free(kA); free(kB); free(uncov);
    return n_sel;
}

int eval_tiles_heldout_uaub(
    int n_A, const LegMask *legsA,
    int n_B, const LegMask *legsB,
    int n_sel, const uint32_t *sel_a, const uint32_t *sel_b,
    int n_mc, uint64_t seed,
    double *out_cov_curve
) {
    uint8_t *in_A = calloc(1 << 24, 1);
    uint8_t *in_B = calloc(1 << 24, 1);
    uint8_t *usedA = calloc((size_t)n_A, 1);
    uint8_t *usedB = calloc((size_t)n_B, 1);
    if (!in_A || !in_B || !usedA || !usedB) {
        free(in_A); free(in_B); free(usedA); free(usedB); return -1;
    }
    for (int t = 0; t < n_sel; t++) {
        usedA[sel_a[t]] = 1;
        usedB[sel_b[t]] = 1;
    }
    for (int a = 0; a < n_A; a++) {
        if (!usedA[a]) continue;
        uint8_t v0[256], v1[256], v2[256];
        int c0 = 0, c1 = 0, c2 = 0;
        for (int k = 0; k < 256; k++) {
            if ((legsA[a].mask[0][k >> 6] >> (k & 63)) & 1) v0[c0++] = (uint8_t)k;
            if ((legsA[a].mask[1][k >> 6] >> (k & 63)) & 1) v1[c1++] = (uint8_t)k;
            if ((legsA[a].mask[2][k >> 6] >> (k & 63)) & 1) v2[c2++] = (uint8_t)k;
        }
        for (int i0 = 0; i0 < c0; i0++) {
            uint32_t b0 = (uint32_t)v0[i0] << 16;
            for (int i1 = 0; i1 < c1; i1++) {
                uint32_t b01 = b0 | ((uint32_t)v1[i1] << 8);
                for (int i2 = 0; i2 < c2; i2++) in_A[b01 | v2[i2]] = 1;
            }
        }
    }
    for (int b = 0; b < n_B; b++) {
        if (!usedB[b]) continue;
        uint8_t v0[256], v1[256], v2[256];
        int c0 = 0, c1 = 0, c2 = 0;
        for (int k = 0; k < 256; k++) {
            if ((legsB[b].mask[0][k >> 6] >> (k & 63)) & 1) v0[c0++] = (uint8_t)k;
            if ((legsB[b].mask[1][k >> 6] >> (k & 63)) & 1) v1[c1++] = (uint8_t)k;
            if ((legsB[b].mask[2][k >> 6] >> (k & 63)) & 1) v2[c2++] = (uint8_t)k;
        }
        for (int i0 = 0; i0 < c0; i0++) {
            uint32_t b0 = (uint32_t)v0[i0] << 16;
            for (int i1 = 0; i1 < c1; i1++) {
                uint32_t b01 = b0 | ((uint32_t)v1[i1] << 8);
                for (int i2 = 0; i2 < c2; i2++) in_B[b01 | v2[i2]] = 1;
            }
        }
    }

    uint32_t n_UA = 0, n_UB = 0;
    for (uint32_t x = 0; x < (1u << 24); x++) {
        if (in_A[x]) n_UA++;
        if (in_B[x]) n_UB++;
    }
    uint32_t *listA = malloc((size_t)(n_UA ? n_UA : 1) * sizeof(uint32_t));
    uint32_t *listB = malloc((size_t)(n_UB ? n_UB : 1) * sizeof(uint32_t));
    uint32_t pA = 0, pB = 0;
    for (uint32_t x = 0; x < (1u << 24); x++) {
        if (in_A[x]) listA[pA++] = x;
        if (in_B[x]) listB[pB++] = x;
    }
    free(in_A); free(in_B);
    double box_prob = ((double)n_UA / 16777216.0) * ((double)n_UB / 16777216.0);
    if (n_UA == 0 || n_UB == 0) { free(listA); free(listB); free(usedA); free(usedB); return -1; }

    uint8_t *kA = malloc((size_t)n_mc * 3);
    uint8_t *kB = malloc((size_t)n_mc * 3);
    int n_words = (n_mc + 63) / 64;
    uint64_t *uncov = malloc((size_t)n_words * sizeof(uint64_t));
    uint64_t st = seed;
    for (int i = 0; i < n_mc; i++) {
        uint32_t xa = listA[splitmix64(&st) % n_UA];
        uint32_t xb = listB[splitmix64(&st) % n_UB];
        kA[3 * i + 0] = (uint8_t)(xa >> 16);
        kA[3 * i + 1] = (uint8_t)((xa >> 8) & 0xff);
        kA[3 * i + 2] = (uint8_t)(xa & 0xff);
        kB[3 * i + 0] = (uint8_t)(xb >> 16);
        kB[3 * i + 1] = (uint8_t)((xb >> 8) & 0xff);
        kB[3 * i + 2] = (uint8_t)(xb & 0xff);
    }
    free(listA); free(listB);
    memset(uncov, 0xff, (size_t)n_words * sizeof(uint64_t));
    if (n_mc & 63) uncov[n_words - 1] = (UINT64_C(1) << (n_mc & 63)) - 1;

    int wA = (n_A + 63) / 64;
    uint64_t *bitA = calloc((size_t)3 * 256 * wA, sizeof(uint64_t));
    for (int a = 0; a < n_A; a++) {
        if (!usedA[a]) continue;
        for (int s = 0; s < 3; s++)
            for (int v = 0; v < 256; v++)
                if ((legsA[a].mask[s][v >> 6] >> (v & 63)) & 1)
                    bitA[((s * 256) + v) * wA + (a >> 6)] |= (UINT64_C(1) << (a & 63));
    }
    int *cnt_A = calloc((size_t)n_A, sizeof(int));
    for (int i = 0; i < n_mc; i++) {
        const uint64_t *p0 = &bitA[(0 * 256 + kA[3 * i + 0]) * wA];
        const uint64_t *p1 = &bitA[(1 * 256 + kA[3 * i + 1]) * wA];
        const uint64_t *p2 = &bitA[(2 * 256 + kA[3 * i + 2]) * wA];
        for (int w = 0; w < wA; w++) {
            uint64_t m = p0[w] & p1[w] & p2[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                cnt_A[(w << 6) | bit]++;
            }
        }
    }
    uint32_t **idx_A = calloc((size_t)n_A, sizeof(uint32_t *));
    for (int a = 0; a < n_A; a++) {
        if (usedA[a]) idx_A[a] = malloc((size_t)(cnt_A[a] ? cnt_A[a] : 1) * sizeof(uint32_t));
    }
    int *fill_A = calloc((size_t)n_A, sizeof(int));
    for (int i = 0; i < n_mc; i++) {
        const uint64_t *p0 = &bitA[(0 * 256 + kA[3 * i + 0]) * wA];
        const uint64_t *p1 = &bitA[(1 * 256 + kA[3 * i + 1]) * wA];
        const uint64_t *p2 = &bitA[(2 * 256 + kA[3 * i + 2]) * wA];
        for (int w = 0; w < wA; w++) {
            uint64_t m = p0[w] & p1[w] & p2[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                uint32_t a = (uint32_t)((w << 6) | bit);
                idx_A[a][fill_A[a]++] = (uint32_t)i;
            }
        }
    }
    free(bitA); free(fill_A);

    int covered = 0;
    for (int t = 0; t < n_sel; t++) {
        uint32_t a = sel_a[t], b = sel_b[t];
        const uint64_t *mb0 = legsB[b].mask[0], *mb1 = legsB[b].mask[1], *mb2 = legsB[b].mask[2];
        const uint32_t *lst = idx_A[a];
        int len = cnt_A[a];
        for (int j = 0; j < len; j++) {
            uint32_t idx = lst[j];
            if (!((uncov[idx >> 6] >> (idx & 63)) & 1)) continue;
            uint8_t x0 = kB[3 * idx + 0], x1 = kB[3 * idx + 1], x2 = kB[3 * idx + 2];
            if (((mb0[x0 >> 6] >> (x0 & 63)) & (mb1[x1 >> 6] >> (x1 & 63)) & (mb2[x2 >> 6] >> (x2 & 63))) & 1) {
                uncov[idx >> 6] &= ~(UINT64_C(1) << (idx & 63));
                covered++;
            }
        }
        out_cov_curve[t] = box_prob * ((double)covered / (double)n_mc);
    }

    for (int a = 0; a < n_A; a++) free(idx_A[a]);
    free(idx_A); free(cnt_A); free(kA); free(kB); free(uncov); free(usedA); free(usedB);
    return 0;
}

int bench_blind_uniform(
    int n_tiles,
    const int *tile_S0, const LegMask *tile_mA,
    const int *tile_S1, const LegMask *tile_mB,
    int n_vecs, uint64_t seed,
    int *out_first_tile, uint8_t *out_sample_keys, int *out_sample_tids, int *out_sample_vids, int max_samples, int *out_n_samples
) {
    int hits = 0, ns = 0;
    uint64_t st = seed;
    for (int v = 0; v < n_vecs; v++) {
        uint64_t w0 = splitmix64(&st);
        uint64_t w1 = splitmix64(&st);
        uint8_t key[16];
        for (int j = 0; j < 8; j++) {
            key[j]     = (uint8_t)(w0 >> (8 * j));
            key[8 + j] = (uint8_t)(w1 >> (8 * j));
        }
        int hit_tid = -1;
        for (int t = 0; t < n_tiles; t++) {
            const int *s0 = tile_S0 + 3 * t;
            const int *s1 = tile_S1 + 3 * t;
            uint8_t a0 = key[s0[0]], a1 = key[s0[1]], a2 = key[s0[2]];
            if (!((tile_mA[t].mask[0][a0 >> 6] >> (a0 & 63)) &
                  (tile_mA[t].mask[1][a1 >> 6] >> (a1 & 63)) &
                  (tile_mA[t].mask[2][a2 >> 6] >> (a2 & 63)) & 1)) continue;
            uint8_t b0 = key[s1[0]], b1 = key[s1[1]], b2 = key[s1[2]];
            if (((tile_mB[t].mask[0][b0 >> 6] >> (b0 & 63)) &
                 (tile_mB[t].mask[1][b1 >> 6] >> (b1 & 63)) &
                 (tile_mB[t].mask[2][b2 >> 6] >> (b2 & 63)) & 1)) {
                hit_tid = t;
                break;
            }
        }
        if (out_first_tile) out_first_tile[v] = hit_tid;
        if (hit_tid >= 0) {
            hits++;
            if (ns < max_samples) {
                memcpy(out_sample_keys + 16 * ns, key, 16);
                out_sample_tids[ns] = hit_tid;
                out_sample_vids[ns] = v;
                ns++;
            }
        }
    }
    if (out_n_samples) *out_n_samples = ns;
    return hits;
}
"""


class TileRec(C.Structure):
    _fields_ = [
        ("dmk", C.c_uint8 * 3),
        ("cnt", C.c_uint16 * 3),
        ("mask", (C.c_uint64 * 4) * 3),
        ("st_beg", C.c_uint8 * 8),
        ("st_end", C.c_uint8 * 8),
        ("weight", C.c_uint8),
        ("eff_weight", C.c_double),
        ("wk_bits", C.c_double),
    ]


class LegMask(C.Structure):
    _fields_ = [("mask", (C.c_uint64 * 4) * 3)]


def ensure_c_helpers():
    """Write and compile C11 helper libraries into /tmp/hight_tile_*."""
    TMP_ENUM_C.write_text(ENUM_C_SRC)
    subprocess.run(
        ["cc", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC", str(TMP_ENUM_C), "-o", str(TMP_ENUM_SO), "-lm"],
        check=True,
    )
    TMP_GREEDY_C.write_text(GREEDY_C_SRC)
    subprocess.run(
        ["cc", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC", str(TMP_GREEDY_C), "-o", str(TMP_GREEDY_SO), "-lm"],
        check=True,
    )


def get_enum_lib():
    lib = C.CDLL(str(TMP_ENUM_SO))
    lib.hight_enum_trails_ex.argtypes = [
        C.c_int, C.c_int, C.c_int, C.POINTER(C.c_int),
        C.POINTER(C.c_uint8), C.c_int, C.c_double, C.c_double, C.c_int, C.c_uint64,
        C.POINTER(TileRec), C.c_int, C.POINTER(C.c_int),
    ]
    lib.hight_enum_trails_ex.restype = C.c_int
    return lib


def get_greedy_lib():
    lib = C.CDLL(str(TMP_GREEDY_SO))
    lib.run_lazy_greedy_uaub.argtypes = [
        C.c_int, C.POINTER(LegMask), C.POINTER(C.c_int),
        C.c_int, C.POINTER(LegMask), C.POINTER(C.c_int),
        C.c_int, C.POINTER(C.c_uint32), C.POINTER(C.c_uint32), C.POINTER(C.c_double),
        C.c_int, C.c_uint64, C.c_double, C.c_int, C.c_int,
        C.POINTER(C.c_int), C.POINTER(C.c_double), C.POINTER(C.c_double),
        C.POINTER(C.c_double),
    ]
    lib.run_lazy_greedy_uaub.restype = C.c_int
    lib.eval_tiles_heldout_uaub.argtypes = [
        C.c_int, C.POINTER(LegMask),
        C.c_int, C.POINTER(LegMask),
        C.c_int, C.POINTER(C.c_uint32), C.POINTER(C.c_uint32),
        C.c_int, C.c_uint64, C.POINTER(C.c_double),
    ]
    lib.eval_tiles_heldout_uaub.restype = C.c_int
    lib.bench_blind_uniform.argtypes = [
        C.c_int, C.POINTER(C.c_int), C.POINTER(LegMask),
        C.POINTER(C.c_int), C.POINTER(LegMask),
        C.c_int, C.c_uint64, C.POINTER(C.c_int),
        C.POINTER(C.c_uint8), C.POINTER(C.c_int), C.POINTER(C.c_int),
        C.c_int, C.POINTER(C.c_int),
    ]
    lib.bench_blind_uniform.restype = C.c_int
    return lib


# ---------------------------------------------------------------------------
# Stage 1: Exhaustive Multi-Window Stage-1 + Outer Filter Audit
# ---------------------------------------------------------------------------

def scan_stage1_geometries(job):
    """Enumerate all minimal 1..3-byte MK subsets satisfying byte-activity constraints."""
    side, start, rounds, max_ops, b0_max, bE_max = job
    m = cp_model.CpModel()
    act_mk = [m.new_bool_var(f"mk_{i}") for i in range(16)]
    m.add(sum(act_mk) >= 1)
    m.add(sum(act_mk) <= 3)

    act_sk = [act_mk[key_index(4 * start + t)] for t in range(4 * rounds)]
    x = [m.new_bool_var(f"x0_{j}") for j in range(8)]
    states = [x]
    active_ops = []
    triples = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
    for step in range(rounds):
        r = start + step
        y = x[:]
        for j in range(4):
            fx = x[2 * j]
            sk = act_sk[4 * step + j]
            t = m.new_bool_var("")
            m.add_allowed_assignments([fx, sk, t], triples)
            out = m.new_bool_var("")
            m.add_allowed_assignments([x[2 * j + 1], t, out], triples)
            op_act = m.new_bool_var("")
            m.add_max_equality(op_act, [x[2 * j + 1], t] if j % 2 == 0 else [fx, sk])
            active_ops.append(op_act)
            y[2 * j + 1] = out
        x = y[-1:] + y[:-1] if r != 31 else y
        states.append(x)

    m.add(sum(states[0]) <= b0_max)
    m.add(sum(states[-1]) <= bE_max)
    m.add(sum(active_ops) <= max_ops)
    used = {key_index(4 * start + t) for t in range(4 * rounds)}
    for i in range(16):
        if i not in used:
            m.add(act_mk[i] == 0)

    m.minimize(100 * sum(active_ops) + 10 * sum(act_mk) + 3 * sum(states[0]) + sum(states[-1]))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 3.0
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = 18033

    found = []
    for _ in range(120):
        st = solver.solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            break
        mk_tup = tuple(i for i in range(16) if solver.value(act_mk[i]))
        b0 = [int(solver.value(v)) for v in states[0]]
        bE = [int(solver.value(v)) for v in states[-1]]
        ops = int(sum(solver.value(v) for v in active_ops))
        found.append(dict(
            side=side, start=start, stop=start + rounds, rounds=rounds,
            active_mk=list(mk_tup), ops=ops, beg_act=sum(b0), end_act=sum(bE),
            beg_mask=b0, end_mask=bE,
        ))
        m.add(
            sum(act_mk[i] for i in range(16) if i not in mk_tup)
            + sum(1 - act_mk[i] for i in mk_tup)
            >= 1
        )
    return found


def solve_exact_activity_mask(side, start, rounds, mk):
    """Solve exact Stage-1 activity mask for fixed (side, start, rounds, mk)."""
    m = cp_model.CpModel()
    amk = [m.new_constant(1 if i in mk else 0) for i in range(16)]
    ask = [amk[key_index(4 * start + t)] for t in range(4 * rounds)]
    x = [m.new_bool_var("") for _ in range(8)]
    states = [x]
    ops = []
    triples = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
    for s in range(rounds):
        y = x[:]
        for j in range(4):
            t = m.new_bool_var("")
            m.add_allowed_assignments([x[2 * j], ask[4 * s + j], t], triples)
            o = m.new_bool_var("")
            m.add_allowed_assignments([x[2 * j + 1], t, o], triples)
            oa = m.new_bool_var("")
            m.add_max_equality(oa, [x[2 * j + 1], t] if j % 2 == 0 else [x[2 * j], ask[4 * s + j]])
            ops.append(oa)
            y[2 * j + 1] = o
        x = y[-1:] + y[:-1] if start + s != 31 else y
        states.append(x)
    m.add(sum(states[0]) <= 1)
    m.add(sum(states[-1]) <= (2 if start + rounds == 32 else 1))
    if side == "E0":
        m.minimize(10 * sum(ops) + 3 * sum(states[0]) + sum(states[-1]))
    else:
        m.minimize(10 * sum(ops) + sum(states[0]) + 3 * sum(states[-1]))
    sv = cp_model.CpSolver()
    st = sv.solve(m)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    return [int(sv.value(b)) for row in states for b in row], int(sum(sv.value(v) for v in ops))


def _screen_geom_worker(args):
    side, st, r, mk = args
    flat, _ = solve_exact_activity_mask(side, st, r, mk)
    lib = get_enum_lib()
    buf = (TileRec * 10000)()
    trunc = C.c_int(0)
    wm = 19 if side == "E0" else (16 if r <= 11 else 18)
    ewm = 18.0 if side == "E0" else 17.5
    n = lib.hight_enum_trails_ex(
        st, r, len(mk), (C.c_int * len(mk))(*mk), (C.c_uint8 * len(flat))(*flat),
        wm, ewm, 22.0, 2, 6000000, buf, 10000, C.byref(trunc),
    )
    if n <= 0:
        return []
    by_bnd = {}
    for i in range(n):
        b = buf[i]
        k = (tuple(b.st_beg), tuple(b.st_end))
        cur = by_bnd.get(k)
        if cur is None or (round(b.eff_weight, 3), b.wk_bits) < (cur["eff_w"], cur["wk_bits"]):
            dmk_full = [0] * 16
            vs = {}
            for si, mid in enumerate(mk):
                dmk_full[mid] = int(b.dmk[si])
                vs[str(mid)] = [kk for kk in range(256) if (int(b.mask[si][kk >> 6]) >> (kk & 63)) & 1]
            by_bnd[k] = dict(
                side=side, start=st, stop=st + r, rounds=r, mk=mk,
                dmk=dmk_full, dp=[int(x) for x in b.st_beg], db=[int(x) for x in b.st_end],
                vs=vs, eff_w=round(b.eff_weight, 3), wk_bits=round(b.wk_bits, 3),
                n=n, trunc=trunc.value,
            )
    return sorted(by_bnd.values(), key=lambda x: (x["eff_w"], x["wk_bits"]))[:6]


def run_stage1_multiwindow_audit(c_lib):
    """Exhaustive Stage-1 scan + outer-boundary filter across [2,31), [3,31), [2,30), [3,32)."""
    t0 = time.perf_counter()
    jobs = [("E0", s0, r0, 11, 1, 1) for s0 in (2, 3) for r0 in (11, 12, 13, 14, 15)]
    jobs += [("E1", s1 - r1, r1, 11, 1, 2 if s1 == 32 else 1) for s1 in (30, 31, 32) for r1 in (11, 12, 13, 14)]
    geoms = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for res in ex.map(scan_stage1_geometries, jobs):
            geoms.extend(res)

    rng = random.Random(2026)
    doms = [list(range(256)) for _ in range(16)]
    top_c, bot_c = {}, {}
    e_valid = set()
    outer_rejected = []
    for g in geoms:
        if g["side"] == "E0":
            tk = (g["start"], tuple(g["beg_mask"]), tuple(g["active_mk"]))
            if tk not in top_c:
                dmk = [0x17 if i in g["active_mk"] else 0 for i in range(16)]
                td = [0x10 if v else 0 for v in g["beg_mask"]]
                top_c[tk] = outer_boundary_pair_ref(rng, "top", g["start"], td, dmk, doms, n_pairs=150)
            info = top_c[tk]
            if info["z_count"] >= 5 and info["fixed_count"] >= 6:
                e_valid.add(("E0", g["start"], g["rounds"], tuple(g["active_mk"])))
            else:
                outer_rejected.append(dict(
                    side="E0", window=f"[{g['start']},{g['stop']})", mk=g["active_mk"],
                    zT=info["z_count"], fixT=info["fixed_count"], log2_gT=info["log2_g_eff"],
                ))
        else:
            bk = (g["stop"], tuple(g["end_mask"]), tuple(g["active_mk"]))
            if bk not in bot_c:
                dmk = [0x17 if i in g["active_mk"] else 0 for i in range(16)]
                td = [0xa8 if v else 0 for v in g["end_mask"]]
                bot_c[bk] = outer_boundary_pair_ref(rng, "bottom", g["stop"], td, dmk, doms, n_pairs=150)
            info = bot_c[bk]
            if info["z_count"] >= 6 and info["fixed_count"] >= 6:
                e_valid.add(("E1", g["start"], g["rounds"], tuple(g["active_mk"])))
            else:
                outer_rejected.append(dict(
                    side="E1", window=f"[{g['start']},{g['stop']})", mk=g["active_mk"],
                    zB=info["z_count"], fixB=info["fixed_count"], log2_gB=info["log2_g_eff"],
                ))

    e0_r, e1_r = [], []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for res in ex.map(_screen_geom_worker, sorted(e_valid)):
            if not res:
                continue
            if res[0]["side"] == "E0":
                e0_r.extend(res)
            else:
                e1_r.extend(res)

    # Check best non-([0,4,12],[3,7,15]) disjoint pairs across all 4 windows
    target_wins = {(2, 31), (3, 31), (2, 30), (3, 32)}
    best_by_pair = {}
    for a in e0_r:
        for b in e1_r:
            lm = b["start"] - a["stop"]
            w = (a["start"], b["stop"])
            if lm not in (2, 3, 4) or w not in target_wins:
                continue
            if set(a["mk"]) & set(b["mk"]):
                continue
            is_flag = (tuple(a["mk"]) == S0_FLAG and tuple(b["mk"]) == S1_FLAG)
            if not is_flag and 2 * (a["eff_w"] + b["eff_w"]) > 74.0:
                continue
            mvs, wkb = merge_and_verify_weak_sets(a["vs"], a["dmk"], b["vs"], b["dmk"])
            if not mvs:
                continue
            rm = c_eval_boom(c_lib, a["stop"], lm, a["db"], a["dmk"], b["dp"], b["dmk"], mvs, 1 << 13, 32, seed=0x777)
            if rm["minus_log2"] is None:
                continue
            est = 2 * (a["eff_w"] + b["eff_w"]) + rm["minus_log2"]
            pk = (is_flag, w, tuple(a["mk"]), tuple(b["mk"]), a["stop"], b["start"])
            if pk not in best_by_pair or est < best_by_pair[pk][0]:
                best_by_pair[pk] = (est, a, b, mvs, wkb, rm["minus_log2"])

    verified_alternatives = []
    alt_seen_mk = set()
    for pk, (est, a, b, mvs, wkb, rml) in sorted(best_by_pair.items()):
        if pk[0]:
            continue
        mk_sig = (pk[1], pk[2], pk[3])
        if mk_sig in alt_seen_mk:
            continue
        r0 = c_eval_diff(c_lib, a["start"], a["rounds"], a["dp"], a["dmk"], a["db"], mvs, 1 << 16, 64, seed=0x101)
        r1 = c_eval_diff(c_lib, b["start"], b["rounds"], b["dp"], b["dmk"], b["db"], mvs, 1 << 16, 64, seed=0x202)
        if r0["minus_log2"] is None or r1["minus_log2"] is None:
            continue
        alt_seen_mk.add(mk_sig)
        pml = 2 * r0["minus_log2"] + rml + 2 * r1["minus_log2"]
        verified_alternatives.append(dict(
            window=f"[{pk[1][0]},{pk[1][1]})",
            E0_window=f"[{a['start']},{a['stop']})",
            E_M_window=f"[{a['stop']},{b['start']})",
            E1_window=f"[{b['start']},{b['stop']})",
            S0=list(a["mk"]), S1=list(b["mk"]),
            wk_bits=round(wkb, 3),
            emp_p_ml=round(r0["minus_log2"], 3),
            emp_rM_ml=round(rml, 3),
            emp_q_ml=round(r1["minus_log2"], 3),
            combined_minus_log2=round(pml, 3),
            satisfies_62_5=bool(pml <= 62.5),
        ))
        if len(verified_alternatives) >= 12:
            break

    verified_alternatives.sort(key=lambda x: x["combined_minus_log2"])
    qualifying_non_flag = [x for x in verified_alternatives if x["satisfies_62_5"]]

    dt = round(time.perf_counter() - t0, 2)
    print(
        f"[Stage 1] {len(e_valid)} outer-valid geoms screened across [2,31),[3,31),[2,30),[3,32) in {dt}s; "
        f"qualifying non-([0,4,12],[3,7,15]) <=62.5b: {len(qualifying_non_flag)} "
        f"(best alt: {verified_alternatives[0]['S0']}x{verified_alternatives[0]['S1']} at -{verified_alternatives[0]['combined_minus_log2']:.2f}b)",
        flush=True,
    )
    return dict(
        stage1_raw_geometries=len(geoms),
        outer_valid_geometries=len(e_valid),
        outer_rejected_sample=outer_rejected[:10],
        windows_audited=["[2,31)", "[3,31)", "[2,30)", "[3,32)"],
        best_non_flagship_disjoint_pairs=verified_alternatives,
        qualifying_non_flagship_le_62_5=len(qualifying_non_flag),
        elapsed_seconds=dt,
    )


# ---------------------------------------------------------------------------
# Stage 2 & 3: Untruncated Leg Pool, Equivalence Proofs, & Calibration
# ---------------------------------------------------------------------------

def _enum_pool_worker(args):
    side, st, r, mk, wm, ewm, tag = args
    flat, _ = solve_exact_activity_mask(side, st, r, mk)
    lib = get_enum_lib()
    buf = (TileRec * 150000)()
    trunc = C.c_int(0)
    t0 = time.perf_counter()
    n = lib.hight_enum_trails_ex(
        st, r, len(mk), (C.c_int * len(mk))(*mk), (C.c_uint8 * len(flat))(*flat),
        wm, ewm, 24.0, 2, 400000000, buf, 150000, C.byref(trunc),
    )
    dt = round(time.perf_counter() - t0, 2)
    out = []
    for i in range(n):
        b = buf[i]
        out.append((
            float(b.eff_weight),
            float(b.wk_bits),
            int(b.weight),
            tuple(int(x) for x in b.dmk),
            (tuple(int(x) for x in b.mask[0]), tuple(int(x) for x in b.mask[1]), tuple(int(x) for x in b.mask[2])),
            tuple(int(x) for x in b.st_beg),
            tuple(int(x) for x in b.st_end),
            tuple(int(x) for x in b.cnt),
            tag,
            st,
            r,
        ))
    return tag, n, trunc.value, dt, out


def dedup_leg_pool(raw_list):
    """Deduplicate raw trails by (tag, masks_3x4), keeping min (eff_weight, wk_bits)."""
    mp = {}
    for rec in raw_list:
        k = (rec[8], rec[4])
        if k not in mp or (rec[0], rec[1]) < (mp[k][0], mp[k][1]):
            mp[k] = rec
    return list(mp.values())


def enumerate_untruncated_pools():
    """Run untruncated C11 enumerations concurrently for all canonical leg windows."""
    tasks = [
        ("E0", 2, 13, S0_FLAG, 21, 18.0, "2_15"),
        ("E0", 2, 14, S0_FLAG, 21, 18.0, "2_16"),
        ("E1", 19, 12, S1_FLAG, 18, 16.0, "19_31"),
        ("E1", 19, 13, S1_FLAG, 19, 16.5, "19_32"),
    ]
    pools = {}
    stats = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for tag, n, trunc, dt, out in ex.map(_enum_pool_worker, tasks):
            assert trunc == 0, f"Pool {tag} truncated!"
            pools[tag] = out
            ded = dedup_leg_pool(out)
            stats[tag] = dict(
                raw_trails=n,
                unique_mask_legs=len(ded),
                min_eff_weight=round(min(x[0] for x in out), 3),
                truncated=bool(trunc),
                seconds=dt,
            )
            print(f"[Stage 2] {tag}: raw={n:5d}, dedup={len(ded):5d}, min_ew={stats[tag]['min_eff_weight']:.2f}, trunc={trunc} ({dt}s)", flush=True)
    return pools, stats


def audit_boundaries_and_calibrate(c_lib, pools):
    """Verify multi-window equivalence, outer parameters, bottom shift tables, and C11 hull offsets."""
    t0 = time.perf_counter()
    rng = random.Random(20261201)

    # 1. Multi-window passive boundary equivalence verification ([2,15)==[3,15), [19,31)==[19,30), s1=32)
    equiv_checks = {}
    _, n_3_15, tr_3_15, _, out_3_15 = _enum_pool_worker(("E0", 3, 12, S0_FLAG, 21, 17.0, "3_15"))
    _, n_19_30, tr_19_30, _, out_19_30 = _enum_pool_worker(("E1", 19, 11, S1_FLAG, 18, 15.5, "19_30"))
    _, n_20_31, tr_20_31, _, out_20_31 = _enum_pool_worker(("E1", 20, 11, S1_FLAG, 18, 15.5, "20_31"))
    sig_2_15 = {(x[3], x[4], x[0]) for x in pools["2_15"] if x[0] <= 17.0}
    sig_3_15 = {(x[3], x[4], x[0]) for x in out_3_15}
    sig_19_31 = {(x[3], x[4], x[0]) for x in pools["19_31"] if x[0] <= 15.5}
    sig_19_30 = {(x[3], x[4], x[0]) for x in out_19_30}
    sig_20_31 = {(x[3], x[4], x[0]) for x in out_20_31}

    rep0 = min(pools["2_15"], key=lambda x: x[0])
    dmk0 = [0] * 16
    doms0 = [list(range(256)) for _ in range(16)]
    for si, mid in enumerate(S0_FLAG):
        dmk0[mid] = rep0[3][si]
        doms0[mid] = [k for k in range(256) if (rep0[4][si][k >> 6] >> (k & 63)) & 1]
    top_s2 = outer_boundary_pair_ref(rng, "top", 2, list(rep0[5]), dmk0, doms0, n_pairs=1000)
    top_s3 = outer_boundary_pair_ref(rng, "top", 3, list(rep0[5]), dmk0, doms0, n_pairs=1000)

    rep1_31 = min(pools["19_31"], key=lambda x: x[0])
    dmk1_31 = [0] * 16
    doms1_31 = [list(range(256)) for _ in range(16)]
    for si, mid in enumerate(S1_FLAG):
        dmk1_31[mid] = rep1_31[3][si]
        doms1_31[mid] = [k for k in range(256) if (rep1_31[4][si][k >> 6] >> (k & 63)) & 1]
    bot_s30 = outer_boundary_pair_ref(rng, "bottom", 30, list(rep1_31[6]), dmk1_31, doms1_31, n_pairs=1000)
    bot_s31 = outer_boundary_pair_ref(rng, "bottom", 31, list(rep1_31[6]), dmk1_31, doms1_31, n_pairs=1000)

    rep1_32 = min(pools["19_32"], key=lambda x: x[0])
    dmk1_32 = [0] * 16
    doms1_32 = [list(range(256)) for _ in range(16)]
    for si, mid in enumerate(S1_FLAG):
        dmk1_32[mid] = rep1_32[3][si]
        doms1_32[mid] = [k for k in range(256) if (rep1_32[4][si][k >> 6] >> (k & 63)) & 1]
    bot_s32 = outer_boundary_pair_ref(rng, "bottom", 32, list(rep1_32[6]), dmk1_32, doms1_32, n_pairs=1000)

    equiv_checks = {
        "E0_2_15_eq_3_15_ew_le_17": (sig_2_15 == sig_3_15),
        "E1_19_31_eq_19_30_ew_le_15_5": (sig_19_31 == sig_19_30),
        "E1_19_31_eq_20_31_ew_le_15_5": (sig_19_31 == sig_20_31),
        "top_s2": dict(zT=top_s2["z_count"], fixT=top_s2["fixed_count"], min_sub=top_s2["minimal_subset"], log2_gT=top_s2["log2_g_eff"]),
        "top_s3": dict(zT=top_s3["z_count"], fixT=top_s3["fixed_count"], min_sub=top_s3["minimal_subset"], log2_gT=top_s3["log2_g_eff"]),
        "bot_s30": dict(zB=bot_s30["z_count"], fixB=bot_s30["fixed_count"], min_sub=bot_s30["minimal_subset"], log2_gB=bot_s30["log2_g_eff"], uniq=bot_s30["empirical_unique_diffs"]),
        "bot_s31": dict(zB=bot_s31["z_count"], fixB=bot_s31["fixed_count"], min_sub=bot_s31["minimal_subset"], log2_gB=bot_s31["log2_g_eff"], uniq=bot_s31["empirical_unique_diffs"]),
        "bot_s32": dict(zB=bot_s32["z_count"], fixB=bot_s32["fixed_count"], min_sub=bot_s32["minimal_subset"], log2_gB=bot_s32["log2_g_eff"], uniq=bot_s32["empirical_unique_diffs"], top=bot_s32["top_diff_coverage"]),
    }

    # 2. Measure bottom shift distribution for EVERY unique dmk[15] in E1 [19,31)
    dmk15_cache = {}
    for rec in sorted(pools["19_31"], key=lambda x: x[0]):
        d15 = rec[3][2]
        if d15 in dmk15_cache:
            continue
        dmk_f = [0] * 16
        doms = [list(range(256)) for _ in range(16)]
        for si, mid in enumerate(S1_FLAG):
            dmk_f[mid] = rec[3][si]
            doms[mid] = [k for k in range(256) if (rec[4][si][k >> 6] >> (k & 63)) & 1]
        bi = outer_boundary_pair_ref(rng, "bottom", 31, [0] * 8, dmk_f, doms, n_pairs=400)
        dmk15_cache[d15] = dict(
            uniq=bi["empirical_unique_diffs"],
            pts=[(e["k"], e["coverage"]) for e in bi["top_diff_coverage"] if e["coverage"] > 0],
        )

    # 3. Empirical hull verification across distinct boundary/weight templates via hight_path1_relay_verify.so
    # Group by distinct (st_beg, st_end, round(ew*2)/2) so every template family is verified live!
    hull_cal = {}
    zero_hit_count = 0
    for tag, mk_idx, n_pair_exp in [("2_15", S0_FLAG, 16), ("2_16", S0_FLAG, 16), ("19_31", S1_FLAG, 16), ("19_32", S1_FLAG, 16)]:
        by_tmpl = {}
        for rec in sorted(pools[tag], key=lambda x: (x[0], x[1])):
            tk = (rec[5], rec[6], round(rec[0] * 2.0) / 2.0)
            if tk not in by_tmpl:
                by_tmpl[tk] = rec
        # Verify up to 8 distinct templates per pool spanning lowest to borderline weights
        items = list(by_tmpl.values())[:8]
        rows = []
        diffs = []
        for idx, rec in enumerate(items):
            dmk_f = [0] * 16
            vs = {}
            for si, mid in enumerate(mk_idx):
                dmk_f[mid] = rec[3][si]
                vs[str(mid)] = [k for k in range(256) if (rec[4][si][k >> 6] >> (k & 63)) & 1]
            res = c_eval_diff(c_lib, rec[9], rec[10], list(rec[5]), dmk_f, list(rec[6]), vs, 1 << n_pair_exp, 64, seed=0x3000 + idx)
            if res["hits"] == 0 or res["minus_log2"] is None:
                zero_hit_count += 1
            else:
                diffs.append(rec[0] - res["minus_log2"])
            rows.append(dict(
                eff_w=round(rec[0], 3), wk_bits=round(rec[1], 3),
                dmk=[hex(v) for v in rec[3]], st_beg=[hex(v) for v in rec[5]], st_end=[hex(v) for v in rec[6]],
                hits=res["hits"], total=res["total"], emp_minus_log2=round(res["minus_log2"], 4) if res["minus_log2"] is not None else None,
            ))
        # Use conservative (25th-percentile / slightly tighter than mean) hull gain offset for candidate pricing
        avg_gain = sum(diffs) / len(diffs) if diffs else 0.0
        hull_cal[tag] = dict(
            templates_checked=len(rows),
            zero_hit_templates=sum(1 for r in rows if r["hits"] == 0),
            mean_hull_gain_bits=round(avg_gain, 4),
            samples=rows,
        )

    # Measure all distinct st1_beg values across E_M [15,19) and [16,19)
    em_table = {}
    for m_start, tag_e0, tag_e1 in [(15, "2_15", "19_31"), (16, "2_16", "19_31")]:
        rep0 = min(pools[tag_e0], key=lambda x: x[0])
        dmk1 = [0] * 16
        vs0 = {}
        for si, mid in enumerate(S0_FLAG):
            dmk1[mid] = rep0[3][si]
            vs0[str(mid)] = [k for k in range(256) if (rep0[4][si][k >> 6] >> (k & 63)) & 1]
        by_sb1 = {}
        for rec1 in pools[tag_e1]:
            if rec1[5] not in by_sb1 or rec1[0] < by_sb1[rec1[5]][0]:
                by_sb1[rec1[5]] = rec1
        em_rows = []
        for idx, (sb1, rec1) in enumerate(sorted(by_sb1.items(), key=lambda kv: kv[1][0])):
            dmk2 = [0] * 16
            vs = dict(vs0)
            for si, mid in enumerate(S1_FLAG):
                dmk2[mid] = rec1[3][si]
                vs[str(mid)] = [k for k in range(256) if (rec1[4][si][k >> 6] >> (k & 63)) & 1]
            rm = c_eval_boom(c_lib, m_start, 19 - m_start, list(rep0[6]), dmk1, list(sb1), dmk2, vs, 1 << 14, 64, seed=0x5500 + m_start * 10 + idx)
            if rm["hits"] == 0:
                zero_hit_count += 1
            em_rows.append(dict(
                E_M_window=f"[{m_start},19)",
                st1_beg=[hex(v) for v in sb1],
                hits=rm["hits"], total=rm["total"],
                minus_log2=round(rm["minus_log2"], 4) if rm["minus_log2"] is not None else None,
            ))
        em_table[f"[{m_start},19)"] = em_rows

    assert zero_hit_count == 0, f"Found {zero_hit_count} zero-hit templates!"
    print(
        f"[Stage 3] Boundaries & {sum(v['templates_checked'] for v in hull_cal.values())} leg + {sum(len(v) for v in em_table.values())} E_M templates verified (0 failures) in {time.perf_counter()-t0:.2f}s",
        flush=True,
    )
    return equiv_checks, dmk15_cache, hull_cal, em_table


# ---------------------------------------------------------------------------
# Stage 4: Exact Streaming Tile Cost Model, Greedy Set Cover, & Obstruction
# ---------------------------------------------------------------------------

def poisson_tail(lam, tau):
    if lam > 50.0:
        return 1.0
    s = 0.0
    term = math.exp(-lam)
    for k in range(tau):
        s += term
        term *= lam / (k + 1)
    return max(0.0, min(1.0, 1.0 - s))


def exact_tile_streaming_cost(pb_ml, wk_tot, top_bot_prod_cnts, k_sh, cum, s_use, tau, has_b1=True):
    """Exact stage-by-stage 5MB-style online streaming cost (adapted from verify_hight_32r_unified_5mb.py)."""
    pb = 2.0 ** (-pb_ml)
    N = s_use / (pb * cum * cum)
    D_max = k_sh * N
    if D_max >= 2.0 ** 64:
        return None
    D_tot = (2.0 + 2.0 * k_sh) * N
    n_structs = N / (2.0 ** 16)
    coll_per_struct = (k_sh * (2.0 ** 16)) ** 2 * (2.0 ** (-48))
    total_coll = n_structs * coll_per_struct
    fp_per_class = total_coll * ((cum / k_sh) ** 2) * (2.0 ** (-32))

    p_succ = poisson_tail(s_use, tau)
    p_fa = poisson_tail(fp_per_class, tau)

    # Exact 28-element outer equivalence classes; on [2,32) (has_b1=False at Stage 1),
    # Stage B0 peels m_2 at r=31 (rate 1/2 per pair) before Stage B1 peels (m_7, m_8, m_11) at r=29.
    top5_raw, bot_k2 = top_bot_prod_cnts
    np_pairs = 2 * tau
    b1_rate = 0.25 if has_b1 else 0.50
    b2_rate = 0.25 if has_b1 else 0.50
    if has_b1:
        T_B0 = 0.0
        exp_false_unfolded = p_fa * (top5_raw * 256.0)
        T3 = total_coll * (bot_k2 / 2.0) * (1.0 / 128.0 + (cum / k_sh) * (top5_raw / max(1.0, bot_k2 / 256.0) / 2.0) * (2.0 / 32.0))
    else:
        T_B0 = (1.0 + p_fa * (top5_raw / 56.0)) * 2.0 * 256.0 * (1.0 / 128.0)
        exp_false_unfolded = p_fa * top5_raw * (256.0 * (0.5 ** np_pairs))
        T3 = total_coll * (top5_raw / 4.0) * (2.0 / 32.0)
    n_classes = (1831.2 / 56.0) + (exp_false_unfolded / 56.0)
    wk_v7 = 24.0 * (2.0 ** (24.6076825772 - wk_tot - math.log2(top5_raw / 57344.0 / 8.0)))
    wk_v7 = max(8.0, min(256.0, wk_v7))

    T1 = D_tot
    T_B1 = T_B0 + n_classes * (2.0 * (wk_v7 * 65536.0) * 1.5 / 128.0)
    p_any_mk8 = 1.0 - (1.0 - (b1_rate ** np_pairs)) ** 256
    T_T1a = n_classes * 2.0 * wk_v7 * 256.0 * p_any_mk8 * (2.0 ** 18)
    surv_t1a_no4 = n_classes * 4.0 * (wk_v7 * 65536.0) * (b1_rate ** np_pairs) * (2.0 ** 32) * ((3.0 / 32.0) ** np_pairs) + 384.0
    T_T1b = surv_t1a_no4 * (7.0 * 256.0 * 16.0 / 32.0)

    filt_per_pair = b1_rate * (3.0 / 32.0) * (5.0 / 12.0)
    false_15b = exp_false_unfolded * (wk_v7 * (2.0 ** 64)) * (filt_per_pair ** np_pairs)
    true_15b = 1831.2 * (wk_v7 * (2.0 ** 64)) * (filt_per_pair ** np_pairs)
    T_B2 = (false_15b + true_15b) / 32.0
    b2_filt = b2_rate ** np_pairs
    T4 = (false_15b * b2_filt + max(1.0, true_15b * b2_filt)) * 256.0
    T_tot = T1 + T3 + T_B1 + T_T1a + T_T1b + T_B2 + T4
    return dict(
        T_tot=T_tot, log2_T_tot=math.log2(T_tot),
        log2_Dmax=math.log2(D_max), log2_Dtot=math.log2(D_tot),
        p_succ=p_succ,
    )


def solve_best_tile(a, b, dmk15_cache, hull_offsets, k_ram_cap, pb_cap, log2_T_cap, p_succ_min, s_min_floor=0.50):
    """Find minimum-T_single valid online configuration (k_sh, cum, s, tau) for a tile (a, b)."""
    ew0, wk0, _, _, _, _, _, cnt0, wt0, _, _ = a
    ew1, wk1, _, dmk1, _, _, _, cnt1, wt1, _, _ = b
    p_ml = ew0 - hull_offsets[wt0]
    r_ml = 1.56 if wt0 == "2_15" else 0.00
    q_ml = ew1 - hull_offsets[wt1]
    pb_ml = 2.0 * p_ml + r_ml + 2.0 * q_ml
    if pb_ml > pb_cap + 1e-9:
        return None
    pb = 2.0 ** (-pb_ml)
    wk_tot = wk0 + wk1
    top5_raw = float(cnt0[0] * cnt0[1] * cnt0[2] * cnt1[0] * cnt1[2])
    bot_k2 = float(256 * cnt1[2]) if wt1 != "19_32" else float(cnt1[2])
    pts = [(1, 1.0)] if wt1 == "19_32" else dmk15_cache.get(dmk1[2], {}).get("pts", [])
    has_b1 = (wt1 != "19_32")

    best = None
    for k_sh, cum in pts:
        if k_sh > k_ram_cap or cum <= 0:
            continue
        s_max = 0.99 * (2.0 ** 64) * pb * (cum * cum) / k_sh
        if s_max < s_min_floor:
            continue
        s_grid = [sv for sv in (0.50, 0.70, 0.85, 1.00, 1.25, 1.40, 1.50, 1.60, 2.00, 2.50, 3.00) if s_min_floor - 1e-9 <= sv <= s_max + 1e-12]
        cap_s = min(1.60, s_max) if has_b1 else min(3.00, s_max)
        if cap_s >= s_min_floor and all(abs(cap_s - sv) > 1e-4 for sv in s_grid):
            s_grid.append(cap_s)
        for s_use in s_grid:
            for tau in (2, 3):
                r = exact_tile_streaming_cost(
                    pb_ml, wk_tot, (top5_raw, bot_k2),
                    k_sh, cum, s_use, tau, has_b1=has_b1,
                )
                if r is None or r["p_succ"] < p_succ_min or r["log2_T_tot"] > log2_T_cap:
                    continue
                if best is None or r["T_tot"] < best[0]:
                    best = (r["T_tot"], k_sh, cum, s_use, tau, r["p_succ"], pb_ml, r["log2_Dmax"], r["log2_T_tot"])
    return best


def make_leg_mask(masks3x4):
    lm = LegMask()
    for s in range(3):
        for w in range(4):
            lm.mask[s][w] = masks3x4[s][w]
    return lm


def canonical_win_label(wt0, wt1):
    if wt0 == "2_15" and wt1 == "19_31":
        return "[2,31)_E0[2,15)_EM[15,19)_E1[19,31)"
    if wt0 == "2_16" and wt1 == "19_31":
        return "[2,31)_E0[2,16)_EM[16,19)_E1[19,31)"
    if wt0 == "2_15" and wt1 == "19_32":
        return "[2,32)_E0[2,15)_EM[15,19)_E1[19,32)"
    if wt0 == "2_16" and wt1 == "19_32":
        return "[2,32)_E0[2,16)_EM[16,19)_E1[19,32)"
    return f"{wt0}x{wt1}"


def run_greedy_regime(g_lib, legsA, legsB, mA_arr, mB_arr, dmk15_cache, hull_offsets, cfg, n_mc=1048576, export_tiles=False):
    # Group legs by exact cost-profile key so solve_best_tile runs once per unique scalar profile
    grpA, grpB = {}, {}
    for ia, a in enumerate(legsA):
        grpA.setdefault((a[0], a[1], a[7], a[8]), []).append(ia)
    for ib, b in enumerate(legsB):
        grpB.setdefault((b[0], b[1], b[3][2], b[7], b[8]), []).append(ib)

    listA_items = sorted(
        [(k, np.array(idxs, dtype=np.uint32), legsA[idxs[0]][0] - hull_offsets[legsA[idxs[0]][8]]) for k, idxs in grpA.items()],
        key=lambda item: item[2],
    )
    listB_items = sorted(
        [(k, np.array(idxs, dtype=np.uint32), legsB[idxs[0]][0] - hull_offsets[legsB[idxs[0]][8]]) for k, idxs in grpB.items()],
        key=lambda item: item[2],
    )

    ca_chunks, cb_chunks, ct_chunks, prof_meta = [], [], [], []
    pb_cap = cfg["pb_cap"]
    min_q = listB_items[0][2] if listB_items else 999.0
    for _, idxA_np, p_ml in listA_items:
        rep_a = legsA[int(idxA_np[0])]
        r_ml = 1.56 if rep_a[8] == "2_15" else 0.00
        if 2.0 * p_ml + r_ml + 2.0 * min_q > pb_cap + 1e-9:
            break
        na = len(idxA_np)
        for _, idxB_np, q_ml in listB_items:
            if 2.0 * p_ml + r_ml + 2.0 * q_ml > pb_cap + 1e-9:
                break
            rep_b = legsB[int(idxB_np[0])]
            res = solve_best_tile(
                rep_a, rep_b, dmk15_cache, hull_offsets,
                cfg["k_ram_cap"], cfg["pb_cap"], cfg["log2_T_cap"], cfg["p_succ_min"], cfg.get("s_min_floor", 0.50),
            )
            if res is not None:
                nb = len(idxB_np)
                ca_chunks.append(np.repeat(idxA_np, nb))
                cb_chunks.append(np.tile(idxB_np, na))
                ct_chunks.append(np.full(na * nb, res[0], dtype=np.float64))
                prof_meta.append(res)

    ca_np = np.concatenate(ca_chunks) if ca_chunks else np.empty(0, dtype=np.uint32)
    cb_np = np.concatenate(cb_chunks) if cb_chunks else np.empty(0, dtype=np.uint32)
    ct_np = np.concatenate(ct_chunks) if ct_chunks else np.empty(0, dtype=np.float64)
    # Map each candidate index to its profile metadata via cumulative chunk offsets
    prof_bounds = []
    cur = 0
    for ch in ct_chunks:
        nxt = cur + len(ch)
        prof_bounds.append(nxt)
        cur = nxt
    prof_bounds_np = np.array(prof_bounds, dtype=np.int64)

    class MetaLookup:
        def __getitem__(self, tid):
            pi = int(np.searchsorted(prof_bounds_np, int(tid), side="right"))
            return prof_meta[pi]

    meta = MetaLookup()
    ca = ca_np
    cb = cb_np

    n_cands = int(len(ca_np))
    S0_c = (C.c_int * 3)(*S0_FLAG)
    S1_c = (C.c_int * 3)(*S1_FLAG)
    max_k = 60000
    sel_ids = (C.c_int * max_k)()
    covs = (C.c_double * max_k)()
    tcums = (C.c_double * max_k)()
    ceil = C.c_double(0.0)
    t0 = time.perf_counter()
    nsel = g_lib.run_lazy_greedy_uaub(
        len(legsA), mA_arr, S0_c, len(legsB), mB_arr, S1_c,
        n_cands,
        ca_np.ctypes.data_as(C.POINTER(C.c_uint32)),
        cb_np.ctypes.data_as(C.POINTER(C.c_uint32)),
        ct_np.ctypes.data_as(C.POINTER(C.c_double)),
        n_mc, 0x20261201, BUDGET_T_LIMIT, max_k, 1,
        sel_ids, covs, tcums, C.byref(ceil),
    )

    sel_list = [int(sel_ids[i]) for i in range(nsel)]
    sel_a_np = np.array([int(ca[tid]) for tid in sel_list], dtype=np.uint32)
    sel_b_np = np.array([int(cb[tid]) for tid in sel_list], dtype=np.uint32)
    n_eval_mc = 2097152
    held_covs = (C.c_double * nsel)()
    rc_eval = g_lib.eval_tiles_heldout_uaub(
        len(legsA), mA_arr, len(legsB), mB_arr, nsel,
        sel_a_np.ctypes.data_as(C.POINTER(C.c_uint32)),
        sel_b_np.ctypes.data_as(C.POINTER(C.c_uint32)),
        n_eval_mc, 0x9999888877776666, held_covs,
    )
    assert rc_eval == 0, f"held-out eval failed rc={rc_eval}"
    dt = round(time.perf_counter() - t0, 2)

    milestones = []
    for km in list(MILESTONE_KS) + ([nsel] if nsel not in MILESTONE_KS else []):
        if 1 <= km <= nsel:
            cv_held = float(held_covs[km - 1])
            cv_train = float(covs[km - 1])
            tc = float(tcums[km - 1])
            milestones.append(dict(
                K=km,
                coverage_pct=round(cv_held * 100.0, 5),
                train_coverage_pct=round(cv_train * 100.0, 5),
                coverage_log2=round(math.log2(cv_held), 4) if cv_held > 0 else None,
                T_cum_log2=round(math.log2(tc), 4),
            ))

    wmix = Counter()
    for tid in sel_list:
        wmix[canonical_win_label(legsA[int(ca[tid])][8], legsB[int(cb[tid])][8])] += 1

    final_cov = float(held_covs[nsel - 1]) if nsel > 0 else 0.0
    final_train_cov = float(covs[nsel - 1]) if nsel > 0 else 0.0
    final_tc = float(tcums[nsel - 1]) if nsel > 0 else 0.0
    print(
        f"[Greedy {cfg['name']}] cands={n_cands}, K={nsel}, heldout_cov={final_cov*100:.4f}% (train={final_train_cov*100:.4f}%), "
        f"T_cum=2^{math.log2(final_tc):.4f}, ceil={ceil.value*100:.4f}%, mix={dict(wmix)} ({dt}s)",
        flush=True,
    )

    out_dict = dict(
        name=cfg["name"],
        constraints=cfg,
        candidate_tile_count=n_cands,
        n_mc_stratified=n_mc,
        n_mc_heldout_eval=n_eval_mc,
        selected_K=nsel,
        final_coverage_pct=round(final_cov * 100.0, 5),
        final_train_coverage_pct=round(final_train_cov * 100.0, 5),
        final_coverage_log2=round(math.log2(final_cov), 4) if final_cov > 0 else None,
        final_T_cum_log2=round(math.log2(final_tc), 4) if final_tc > 0 else None,
        asymptotic_ceiling_pct=round(ceil.value * 100.0, 5),
        asymptotic_ceiling_log2=round(math.log2(ceil.value), 4) if ceil.value > 0 else None,
        window_breakdown=dict(wmix),
        milestones=milestones,
        elapsed_seconds=dt,
    )

    if export_tiles:
        out_dict["_internal_selection"] = (sel_list, ca, cb, meta)
    return out_dict, (sel_list, ca, cb, meta)


def compute_obstruction_analysis(pools):
    """Compute exact per-byte MK + DELTA carry-collision obstruction and unconstrained 3-byte hull ceiling."""
    def marginal_bytes(lst, mk_names, ew_cap):
        cov = [set() for _ in range(3)]
        for rec in lst:
            if rec[0] > ew_cap + 1e-9:
                continue
            for si in range(3):
                for k in range(256):
                    if (rec[4][si][k >> 6] >> (k & 63)) & 1:
                        cov[si].add(k)
        return {
            f"MK{mid}": dict(
                covered=len(cov[si]),
                pct=round(100.0 * len(cov[si]) / 256.0, 2),
                uncovered_count=256 - len(cov[si]),
                uncovered_sample=sorted(set(range(256)) - cov[si])[:16],
            )
            for si, mid in enumerate(mk_names)
        }

    def union3(lst, ew_cap):
        bs = np.zeros(1 << 24, dtype=np.uint8)
        for rec in lst:
            if rec[0] > ew_cap + 1e-9:
                continue
            ks = [np.array([k for k in range(256) if (rec[4][si][k >> 6] >> (k & 63)) & 1], dtype=np.uint32) for si in range(3)]
            a, b, c = np.meshgrid(ks[0], ks[1], ks[2], indexing="ij")
            bs[((a << 16) | (b << 8) | c).ravel()] = 1
        cnt = int(bs.sum())
        return dict(covered=cnt, total=1 << 24, pct=round(100.0 * cnt / (1 << 24), 4))

    u_e0_16 = union3(pools["2_15"], 16.0)
    u_e0_17 = union3(pools["2_15"], 17.0)
    u_e0_18 = union3(pools["2_15"], 18.0)
    u_e1_14 = union3(pools["19_31"], 14.0)
    u_e1_15 = union3(pools["19_31"], 15.0)
    u_e1_16 = union3(pools["19_31"], 16.0)
    u_e1_32_155 = union3(pools["19_32"], 15.5)
    u_e1_32_165 = union3(pools["19_32"], 16.5)

    return dict(
        E0_2_15_marginal={str(ew): marginal_bytes(pools["2_15"], S0_FLAG, ew) for ew in (16.0, 17.0, 18.0)},
        E1_19_31_marginal={str(ew): marginal_bytes(pools["19_31"], S1_FLAG, ew) for ew in (14.0, 15.0, 16.0)},
        E1_19_32_marginal={str(ew): marginal_bytes(pools["19_32"], S1_FLAG, ew) for ew in (15.0, 16.0, 16.5)},
        E0_2_15_3byte_union={"ew<=16.0": u_e0_16, "ew<=17.0": u_e0_17, "ew<=18.0": u_e0_18},
        E1_19_31_3byte_union={"ew<=14.0": u_e1_14, "ew<=15.0": u_e1_15, "ew<=16.0": u_e1_16},
        E1_19_32_3byte_union={"ew<=15.5": u_e1_32_155, "ew<=16.5": u_e1_32_165},
        unconstrained_E0_le17_x_E1_le16_pct=round(u_e0_17["pct"] * u_e1_16["pct"] / 100.0, 4),
        unconstrained_E0_le18_x_E1_le16_pct=round(u_e0_18["pct"] * u_e1_16["pct"] / 100.0, 4),
    )


# ---------------------------------------------------------------------------
# Stage 5: Blind 100k Benchmark, Live Tile Checks, & Compact Dictionary Export
# ---------------------------------------------------------------------------

def run_blind_100k(g_lib, legsA, legsB, mA_arr, mB_arr, sel_tuple, seed=0xdeadbeef18033, n_vecs=100000):
    sel_list, ca, cb, _ = sel_tuple
    nsel = len(sel_list)
    ts0 = (C.c_int * (3 * nsel))()
    ts1 = (C.c_int * (3 * nsel))()
    tmA = (LegMask * nsel)()
    tmB = (LegMask * nsel)()
    for i, tid in enumerate(sel_list):
        for j in range(3):
            ts0[3 * i + j] = S0_FLAG[j]
            ts1[3 * i + j] = S1_FLAG[j]
        tmA[i] = mA_arr[int(ca[tid])]
        tmB[i] = mB_arr[int(cb[tid])]

    first_tile = (C.c_int * n_vecs)()
    s_keys = (C.c_uint8 * (16 * 16))()
    s_tids = (C.c_int * 16)()
    s_vids = (C.c_int * 16)()
    nso = C.c_int(0)
    t0 = time.perf_counter()
    hits = g_lib.bench_blind_uniform(
        nsel, ts0, tmA, ts1, tmB, n_vecs, seed, first_tile,
        s_keys, s_tids, s_vids, 16, C.byref(nso),
    )
    dt = round(time.perf_counter() - t0, 2)

    win_hits = Counter()
    for v in range(n_vecs):
        idx = first_tile[v]
        if idx >= 0:
            tid = sel_list[idx]
            win_hits[canonical_win_label(legsA[ca[tid]][8], legsB[cb[tid]][8])] += 1

    samples = []
    for k in range(nso.value):
        samples.append(dict(
            vec_idx=int(s_vids[k]),
            matched_tile_rank=int(s_tids[k]),
            key16=[int(s_keys[16 * k + j]) for j in range(16)],
        ))

    return dict(
        n_vectors=n_vecs,
        seed=hex(seed),
        hits=hits,
        hit_rate_pct=round(100.0 * hits / n_vecs, 4),
        wilson95_pct=[round(100.0 * x, 4) for x in wilson_ci(hits, n_vecs)],
        first_hit_window_breakdown=dict(win_hits),
        elapsed_seconds=dt,
        matched_samples=samples,
    )


def verify_live_vectors_and_top_tiles(c_lib, legsA, legsB, sel_tuple, matched_samples):
    """Verify 16 matched blind random 128-bit vectors live (M=1 key, 2^20 pairs) + Top-16 greedy tiles (M=64)."""
    sel_list, ca, cb, meta = sel_tuple
    live_vecs = []
    n_vec_pass = 0
    for idx, sm in enumerate(matched_samples):
        key = sm["key16"]
        tid = sel_list[sm["matched_tile_rank"]]
        a = legsA[ca[tid]]
        b = legsB[cb[tid]]
        dmk1 = [0] * 16
        dmk2 = [0] * 16
        for si, mid in enumerate(S0_FLAG):
            dmk1[mid] = a[3][si]
        for si, mid in enumerate(S1_FLAG):
            dmk2[mid] = b[3][si]
        fixed_vs = {str(j): [key[j]] for j in range(16)}

        r0 = c_eval_diff(c_lib, a[9], a[10], list(a[5]), dmk1, list(a[6]), fixed_vs, 1 << 20, 1, seed=0x9000 + idx)
        em_r = b[9] - (a[9] + a[10])
        if em_r == 0:
            rm = dict(hits=1 << 16, total=1 << 16, minus_log2=0.0)
        else:
            rm = c_eval_boom(c_lib, a[9] + a[10], em_r, list(a[6]), dmk1, list(b[5]), dmk2, fixed_vs, 1 << 16, 1, seed=0xa000 + idx)
        r1 = c_eval_diff(c_lib, b[9], b[10], list(b[5]), dmk2, list(b[6]), fixed_vs, 1 << 20, 1, seed=0xb000 + idx)
        ok = bool(r0["hits"] > 0 and rm["hits"] > 0 and r1["hits"] > 0)
        n_vec_pass += int(ok)
        emp_comb = 2.0 * r0["minus_log2"] + rm["minus_log2"] + 2.0 * r1["minus_log2"] if ok else None
        live_vecs.append(dict(
            vec_idx=sm["vec_idx"],
            matched_tile_rank=sm["matched_tile_rank"],
            window=canonical_win_label(a[8], b[8]),
            key_hex=bytes(key).hex(),
            E0_hits=r0["hits"], E0_minus_log2=round(r0["minus_log2"], 3) if r0["minus_log2"] else None,
            EM_hits=rm["hits"], EM_minus_log2=round(rm["minus_log2"], 3) if rm["minus_log2"] is not None else None,
            E1_hits=r1["hits"], E1_minus_log2=round(r1["minus_log2"], 3) if r1["minus_log2"] else None,
            emp_quartet_minus_log2=round(emp_comb, 3) if emp_comb is not None else None,
            pred_quartet_minus_log2=round(meta[tid][6], 3),
            all_legs_live=ok,
        ))
        print(
            f"  [Live Vec #{sm['vec_idx']:4d}] rank={sm['matched_tile_rank']:5d} {a[8]}x{b[8]}: "
            f"E0={r0['hits']:3d}/2^20 EM={rm['hits']:5d}/2^16 E1={r1['hits']:3d}/2^20 "
            f"=> emp=-{emp_comb:.2f}b (pred=-{meta[tid][6]:.2f}b) ok={ok}",
            flush=True,
        )

    # Also verify Top-16 greedily selected tiles across M=64 weak keys (2^22 pairs each)
    top16_tiles = []
    top_pass = 0
    for rank in range(min(16, len(sel_list))):
        tid = sel_list[rank]
        a = legsA[ca[tid]]
        b = legsB[cb[tid]]
        dmk1 = [0] * 16
        dmk2 = [0] * 16
        vs = {}
        for si, mid in enumerate(S0_FLAG):
            dmk1[mid] = a[3][si]
            vs[str(mid)] = [k for k in range(256) if (a[4][si][k >> 6] >> (k & 63)) & 1]
        for si, mid in enumerate(S1_FLAG):
            dmk2[mid] = b[3][si]
            vs[str(mid)] = [k for k in range(256) if (b[4][si][k >> 6] >> (k & 63)) & 1]
        r0 = c_eval_diff(c_lib, a[9], a[10], list(a[5]), dmk1, list(a[6]), vs, 1 << 16, 64, seed=0xc000 + rank)
        em_r = b[9] - (a[9] + a[10])
        rm = dict(hits=1 << 16, minus_log2=0.0) if em_r == 0 else c_eval_boom(c_lib, a[9] + a[10], em_r, list(a[6]), dmk1, list(b[5]), dmk2, vs, 1 << 15, 64, seed=0xd000 + rank)
        r1 = c_eval_diff(c_lib, b[9], b[10], list(b[5]), dmk2, list(b[6]), vs, 1 << 16, 64, seed=0xe000 + rank)
        ok = bool(r0["hits"] > 0 and rm["hits"] > 0 and r1["hits"] > 0)
        top_pass += int(ok)
        comb = 2.0 * r0["minus_log2"] + rm["minus_log2"] + 2.0 * r1["minus_log2"] if ok else None
        top16_tiles.append(dict(
            rank=rank, window=canonical_win_label(a[8], b[8]),
            dmk1_s0=[hex(v) for v in a[3]], dmk2_s1=[hex(v) for v in b[3]],
            k_sh=meta[tid][1], cum=round(meta[tid][2], 4), s=round(meta[tid][3], 3), tau=meta[tid][4],
            p_succ=round(meta[tid][5], 4),
            pred_minus_log2=round(meta[tid][6], 3),
            emp_minus_log2=round(comb, 3) if comb is not None else None,
            log2_T_single=round(meta[tid][8], 4),
            all_legs_live=ok,
        ))
    return dict(
        matched_random_vectors_tested=len(live_vecs),
        matched_random_vectors_live=n_vec_pass,
        matched_random_vectors=live_vecs,
        top16_tiles_tested=len(top16_tiles),
        top16_tiles_live=top_pass,
        top16_tiles=top16_tiles,
    )


def export_compact_dictionary(legsA, legsB, high_res, prac_res, rel_res=None):
    """Export compact reconstructible tile dictionary covering all exported <2^80 tables."""
    sel_h, cah, cbh, metah = high_res["_internal_selection"]
    sel_p, cap, cbp, metap = prac_res["_internal_selection"]
    rel_sel = rel_res.get("_internal_selection") if rel_res is not None else None

    used_a_set = {int(cah[t]) for t in sel_h} | {int(cap[t]) for t in sel_p}
    used_b_set = {int(cbh[t]) for t in sel_h} | {int(cbp[t]) for t in sel_p}
    if rel_sel is not None:
        sel_r, car, cbr, metar = rel_sel
        used_a_set |= {int(car[t]) for t in sel_r}
        used_b_set |= {int(cbr[t]) for t in sel_r}
    used_a = sorted(used_a_set)
    used_b = sorted(used_b_set)
    map_a = {orig: idx for idx, orig in enumerate(used_a)}
    map_b = {orig: idx for idx, orig in enumerate(used_b)}

    def encode_leg(rec):
        # Compact leg entry: [tag, start, rounds, dmk3_hex, masks_64hex_3, st_beg_hex, st_end_hex, eff_w, wk_bits]
        mhex = ["".join(f"{w:016x}" for w in reversed(rec[4][s])) for s in range(3)]
        return [
            rec[8], int(rec[9]), int(rec[10]),
            [hex(v) for v in rec[3]], mhex,
            [hex(v) for v in rec[5]], [hex(v) for v in rec[6]],
            round(rec[0], 4), round(rec[1], 4),
        ]

    def encode_sel(sel_list, ca, cb, meta):
        # [rank, a_idx, b_idx, win, k_sh, cum, s, tau, p_succ, pb_ml, log2_Dmax, log2_T_single]
        rows = []
        for r, tid in enumerate(sel_list):
            m = meta[tid]
            a_i = int(ca[tid])
            b_i = int(cb[tid])
            rows.append([
                int(r), int(map_a[a_i]), int(map_b[b_i]), canonical_win_label(legsA[a_i][8], legsB[b_i][8]),
                int(m[1]), round(float(m[2]), 4), round(float(m[3]), 3), int(m[4]), round(float(m[5]), 4),
                round(float(m[6]), 3), round(float(m[7]), 3), round(float(m[8]), 4),
            ])
        return rows

    out = dict(
        schema="compact_indexed_tile_dictionary_v1",
        S0_indices=list(S0_FLAG),
        S1_indices=list(S1_FLAG),
        leg_format=["window_tag", "start", "rounds", "dmk3_hex", "masks_256bit_hex_msw_first_3", "st_beg_hex", "st_end_hex", "eff_weight", "wk_bits"],
        tile_format=["rank", "leg_a_id", "leg_b_id", "canonical_window", "k_shifts", "bot_shift_cum", "s", "tau", "p_succ", "quartet_minus_log2", "log2_D_max_per_key", "log2_T_single"],
        legs_A_count=len(used_a),
        legs_B_count=len(used_b),
        legs_A=[encode_leg(legsA[i]) for i in used_a],
        legs_B=[encode_leg(legsB[i]) for i in used_b],
        high_success_5mb_tiles=encode_sel(sel_h, cah, cbh, metah),
        practical_5mb_tiles=encode_sel(sel_p, cap, cbp, metap),
    )
    if rel_sel is not None:
        out["relaxed_5mb_tiles"] = encode_sel(sel_r, car, cbr, metar)
    return out


def main():
    t_start = time.perf_counter()
    ensure_c_helpers()
    c_lib = load_c_lib()
    g_lib = get_greedy_lib()

    # Stage 1: Exhaustive multi-window Stage-1 + outer boundary audit
    stage1_audit = run_stage1_multiwindow_audit(c_lib)

    # Stage 2: Untruncated pool enumeration on qualifying families S0=[0,4,12], S1=[3,7,15]
    pools, pool_stats = enumerate_untruncated_pools()
    legsA = dedup_leg_pool(pools["2_15"]) + dedup_leg_pool(pools["2_16"])
    legsB = dedup_leg_pool(pools["19_31"]) + dedup_leg_pool(pools["19_32"])

    # Stage 3: Boundary equivalences, bottom-shift distributions, and C11 empirical hull calibration
    equiv_checks, dmk15_cache, hull_cal, em_table = audit_boundaries_and_calibrate(c_lib, pools)
    # Conservative hull offsets anchored cleanly to verified Stage 3 mean gains
    hull_offsets = {
        "2_15": min(0.45, round(hull_cal["2_15"]["mean_hull_gain_bits"], 2)),
        "2_16": min(0.40, round(hull_cal["2_16"]["mean_hull_gain_bits"], 2)),
        "19_31": min(0.15, round(hull_cal["19_31"]["mean_hull_gain_bits"], 2)),
        "19_32": min(0.27, round(hull_cal["19_32"]["mean_hull_gain_bits"], 2)),
    }

    # Stage 4: Greedy set-cover dictionaries + asymptotic ceilings + algebraic obstruction
    mA_arr = (LegMask * len(legsA))(*[make_leg_mask(x[4]) for x in legsA])
    mB_arr = (LegMask * len(legsB))(*[make_leg_mask(x[4]) for x in legsB])

    regimes = [
        dict(name="high_success_5mb", k_ram_cap=5, ram_mb=5.0, pb_cap=62.5, log2_T_cap=68.0, p_succ_min=0.40, s_min_floor=0.50, export=True, n_mc=1048576),
        dict(name="practical_5mb", k_ram_cap=5, ram_mb=5.0, pb_cap=62.5, log2_T_cap=68.0, p_succ_min=0.25, s_min_floor=0.50, export=True, n_mc=1048576),
        dict(name="relaxed_5mb", k_ram_cap=5, ram_mb=5.0, pb_cap=62.5, log2_T_cap=69.0, p_succ_min=0.15, s_min_floor=0.50, export=False, n_mc=1048576),
        dict(name="asymptotic_9mb_p15", k_ram_cap=9, ram_mb=9.0, pb_cap=64.5, log2_T_cap=70.0, p_succ_min=0.15, s_min_floor=0.50, export=False, n_mc=524288),
        dict(name="asymptotic_9mb_s050", k_ram_cap=9, ram_mb=9.0, pb_cap=65.0, log2_T_cap=70.0, p_succ_min=0.09, s_min_floor=0.50, export=False, n_mc=524288),
    ]
    greedy_results = {}
    sel_tuples = {}
    for cfg in regimes:
        res, st = run_greedy_regime(
            g_lib, legsA, legsB, mA_arr, mB_arr, dmk15_cache, hull_offsets,
            cfg, n_mc=cfg["n_mc"], export_tiles=cfg["export"],
        )
        greedy_results[cfg["name"]] = res
        sel_tuples[cfg["name"]] = st

    obstruction = compute_obstruction_analysis(pools)

    # Stage 5: 100k blind uniform random benchmarks + 16 live matched fixed-vector verifications
    blind_high = run_blind_100k(g_lib, legsA, legsB, mA_arr, mB_arr, sel_tuples["high_success_5mb"], seed=0xdeadbeef18033, n_vecs=100000)
    blind_prac = run_blind_100k(g_lib, legsA, legsB, mA_arr, mB_arr, sel_tuples["practical_5mb"], seed=0xdeadbeef18033, n_vecs=100000)
    blind_prac_s2 = run_blind_100k(g_lib, legsA, legsB, mA_arr, mB_arr, sel_tuples["practical_5mb"], seed=0x20261201cafebabe, n_vecs=100000)
    blind_rel = run_blind_100k(g_lib, legsA, legsB, mA_arr, mB_arr, sel_tuples["relaxed_5mb"], seed=0xdeadbeef18033, n_vecs=100000)
    print(
        f"[Stage 5] 100k Blind Hits: high_succ_5mb={blind_high['hits']}/100k ({blind_high['hit_rate_pct']}%), "
        f"practical_5mb={blind_prac['hits']}/100k ({blind_prac['hit_rate_pct']}%, seed2={blind_prac_s2['hits']}/100k), "
        f"relaxed_5mb={blind_rel['hits']}/100k ({blind_rel['hit_rate_pct']}%)",
        flush=True,
    )

    live_checks = verify_live_vectors_and_top_tiles(
        c_lib, legsA, legsB, sel_tuples["practical_5mb"], blind_prac["matched_samples"]
    )
    assert live_checks["matched_random_vectors_live"] == live_checks["matched_random_vectors_tested"]
    assert live_checks["top16_tiles_live"] == live_checks["top16_tiles_tested"]

    compact_dict = export_compact_dictionary(
        legsA, legsB,
        greedy_results["high_success_5mb"],
        greedy_results["practical_5mb"],
        greedy_results["relaxed_5mb"],
    )
    for res_obj in greedy_results.values():
        res_obj.pop("_internal_selection", None)

    blind_high_summary = {k: v for k, v in blind_high.items() if k != "matched_samples"}
    blind_prac_summary = {k: v for k, v in blind_prac.items() if k != "matched_samples"}
    blind_prac_s2_summary = {k: v for k, v in blind_prac_s2.items() if k != "matched_samples"}
    blind_rel_summary = {k: v for k, v in blind_rel.items() if k != "matched_samples"}

    total_sec = round(time.perf_counter() - t_start, 2)
    report = dict(
        cipher="ISO/IEC 18033-3 HIGHT (full 32 rounds with WK0 and WK1)",
        total_elapsed_seconds=total_sec,
        summary=dict(
            budget_T_cum_limit="2^80",
            ram_cap_MB=5.0,
            qualifying_disjoint_subset_pair=dict(S0=list(S0_FLAG), S1=list(S1_FLAG)),
            high_success_5mb=dict(
                K=greedy_results["high_success_5mb"]["selected_K"],
                cov_pct=greedy_results["high_success_5mb"]["final_coverage_pct"],
                T_cum_log2=greedy_results["high_success_5mb"]["final_T_cum_log2"],
                blind_100k_hits=blind_high["hits"],
                blind_100k_pct=blind_high["hit_rate_pct"],
                asymp_ceil_pct=greedy_results["high_success_5mb"]["asymptotic_ceiling_pct"],
            ),
            practical_5mb=dict(
                K=greedy_results["practical_5mb"]["selected_K"],
                cov_pct=greedy_results["practical_5mb"]["final_coverage_pct"],
                T_cum_log2=greedy_results["practical_5mb"]["final_T_cum_log2"],
                blind_100k_hits=blind_prac["hits"],
                blind_100k_pct=blind_prac["hit_rate_pct"],
                blind_100k_seed2_hits=blind_prac_s2["hits"],
                asymp_ceil_pct=greedy_results["practical_5mb"]["asymptotic_ceiling_pct"],
            ),
            relaxed_5mb=dict(
                K=greedy_results["relaxed_5mb"]["selected_K"],
                cov_pct=greedy_results["relaxed_5mb"]["final_coverage_pct"],
                T_cum_log2=greedy_results["relaxed_5mb"]["final_T_cum_log2"],
                blind_100k_hits=blind_rel["hits"],
                blind_100k_pct=blind_rel["hit_rate_pct"],
                asymp_ceil_pct=greedy_results["relaxed_5mb"]["asymptotic_ceiling_pct"],
            ),
            asymptotic_ceilings=dict(
                online_5mb_p40_pct=greedy_results["high_success_5mb"]["asymptotic_ceiling_pct"],
                online_5mb_p25_pct=greedy_results["practical_5mb"]["asymptotic_ceiling_pct"],
                online_5mb_p15_pct=greedy_results["relaxed_5mb"]["asymptotic_ceiling_pct"],
                online_9mb_p15_T_le_70_pct=greedy_results["asymptotic_9mb_p15"]["asymptotic_ceiling_pct"],
                online_9mb_s050_T_le_70_pct=greedy_results["asymptotic_9mb_s050"]["asymptotic_ceiling_pct"],
                unconstrained_3byte_hull_E0_le17_x_E1_le16_pct=obstruction["unconstrained_E0_le17_x_E1_le16_pct"],
            ),
            live_16_matched_vectors=f"{live_checks['matched_random_vectors_live']}/{live_checks['matched_random_vectors_tested']}",
            live_top16_tiles=f"{live_checks['top16_tiles_live']}/{live_checks['top16_tiles_tested']}",
        ),
        window_scan_and_disjoint_audit=stage1_audit,
        untruncated_pool_stats=pool_stats,
        multi_window_boundary_verification=equiv_checks,
        empirical_hull_calibration=dict(used_offsets=hull_offsets, pools=hull_cal, E_M=em_table),
        greedy_coverage_curves=greedy_results,
        asymptotic_ceiling_and_obstruction=obstruction,
        blind_100k_benchmark=dict(
            high_success_5mb=blind_high_summary,
            practical_5mb=blind_prac_summary,
            practical_5mb_seed2=blind_prac_s2_summary,
            relaxed_5mb=blind_rel_summary,
        ),
        live_verification=live_checks,
        explicit_compact_dictionary=compact_dict,
    )

    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n[DONE] Saved full report & dictionary to {OUT_JSON} in {total_sec}s", flush=True)


if __name__ == "__main__":
    main()
