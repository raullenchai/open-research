#!/usr/bin/env python3
"""Weak-key density optimization (Relay Family II) and multi-offset set-covering
for 32-round ISO/IEC 18033-3 HIGHT.

Outputs complete tables and verified parameters to `hight_32r_wk_expansion_results.json`.
All temporary C/binary scratch files are placed in `/tmp/hight_cov2_*`.
"""
import ctypes
import itertools
import json
import math
import os
from pathlib import Path
import random
import subprocess
import time

from ortools.sat.python import cp_model

from hight_cipher import DELTA, F0_TABLE, F1_TABLE, round_function, round_range, whiten
from hight_path1_relay_boomerang import compute_exact_weak_key_sets
from hight_rk_cpsat import key_index

ROOT = Path(__file__).resolve().parent
OUT_JSON = (ROOT.parent / "results" if (ROOT.parent / "results").exists() else ROOT) / "hight_32r_wk_expansion_results.json"

XDP_TABLE = [
    (a0, b0, c0, a1, b1, c1, int(not a0 == b0 == c0))
    for a0, b0, c0, a1, b1, c1 in itertools.product(range(2), repeat=6)
    if not a0 == b0 == c0 or a1 ^ b1 ^ c1 == a0
]


def load_verify_lib():
    so_path = ROOT / "hight_path1_relay_verify.so"
    if not so_path.exists():
        so_path = Path("/tmp/hight_cov2_relay_verify.so")
        subprocess.check_call(
            ["cc", "-O3", "-shared", "-fPIC", str(ROOT / "hight_path1_relay_verify.c"), "-o", str(so_path)]
        )
    lib = ctypes.CDLL(str(so_path))
    u8p = ctypes.POINTER(ctypes.c_uint8)
    u16p = ctypes.POINTER(ctypes.c_uint16)
    u64p = ctypes.POINTER(ctypes.c_uint64)
    lib.hight_path1_diff_wk.argtypes = [
        ctypes.c_int, ctypes.c_int, u8p, u8p, u8p, u16p, u8p,
        ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64, u64p,
    ]
    lib.hight_path1_boomerang_wk.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, u8p, u8p, u8p, u8p, u16p, u8p,
        ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64, u64p,
        ctypes.c_void_p, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
    ]
    return lib


LIB = load_verify_lib()


def to_u8(arr):
    return (ctypes.c_uint8 * len(arr))(*arr)


def build_wk_arrays(vs_dict):
    c = (ctypes.c_uint16 * 16)()
    v = (ctypes.c_uint8 * (16 * 256))()
    for j in range(16):
        vals = vs_dict.get(str(j))
        if vals is not None:
            c[j] = len(vals)
            for idx, val in enumerate(vals):
                v[j * 256 + idx] = val
    return c, v


def measure_diff(tr, N=1 << 18, M=128, seed=0x20261201):
    c, v = build_wk_arrays(tr["valid_sets"])
    out = (ctypes.c_uint64 * M)()
    rc = LIB.hight_path1_diff_wk(
        tr["start"], tr["rounds"], to_u8(tr["st0"]), to_u8(tr["dmk"]), to_u8(tr["stE"]),
        c, v, N, M, 10, seed, out,
    )
    assert rc == 0
    hits = sum(int(out[i]) for i in range(M))
    nz = sum(1 for i in range(M) if out[i] > 0)
    tot = N * M
    mlog2 = -math.log2(hits / tot) if hits > 0 else 99.0
    return hits, tot, nz, mlog2


def measure_em(e0, e1, N=1 << 18, M=128, seed=0x18033):
    start = e0["stop"]
    n = e1["start"] - e0["stop"]
    merged = {}
    merged.update(e0["valid_sets"])
    merged.update(e1["valid_sets"])
    c, v = build_wk_arrays(merged)
    out = (ctypes.c_uint64 * M)()
    rc = LIB.hight_path1_boomerang_wk(
        start, n, 0,
        to_u8(e0["stE"]), to_u8(e0["dmk"]), to_u8(e1["st0"]), to_u8(e1["dmk"]),
        c, v, N, M, 10, seed ^ (start * 131 + n), out,
        None, 0, None,
    )
    assert rc == 0
    hits = sum(int(out[i]) for i in range(M))
    nz = sum(1 for i in range(M) if out[i] > 0)
    tot = N * M
    mlog2 = -math.log2(hits / tot) if hits > 0 else 99.0
    return hits, tot, nz, mlog2


def xor_bytes(a, b):
    return [x ^ y for x, y in zip(a, b)]


def mk_to_sk(mk):
    sk = [0] * 128
    for i in range(8):
        for j in range(8):
            sk[16 * i + j] = (mk[(j - i) % 8] + DELTA[16 * i + j]) & 255
            sk[16 * i + j + 8] = (mk[(j - i) % 8 + 8] + DELTA[16 * i + j + 8]) & 255
    return sk


def verify_trail_round_range(tr):
    """Cross-check one concrete valid key and state sample via pure-Python hight_cipher.round_range."""
    rng = random.Random(18033 + tr["start"] * 31 + tr["stop"])
    vs = tr["valid_sets"]
    k0 = [rng.choice(vs[str(i)]) if str(i) in vs else rng.randrange(256) for i in range(16)]
    k1 = xor_bytes(k0, tr["dmk"])
    # Check subkey differences match dsk exactly
    sk0 = mk_to_sk(k0)
    sk1 = mk_to_sk(k1)
    for idx, t in enumerate(range(4 * tr["start"], 4 * tr["stop"])):
        assert (sk0[t] ^ sk1[t]) == tr["dsk"][idx]
    # Note random plaintext hits full differential probabilistically; verify exact key-schedule & range execution
    p = bytes(rng.randrange(256) for _ in range(8))
    c = round_range(p, bytes(reversed(k0)), tr["start"], tr["stop"])
    assert round_range(c, bytes(reversed(k0)), tr["start"], tr["stop"], inverse=True) == p


# ============================================================================
# TASK A: C PERIODIC ENUMERATOR + TARGETED CP-SAT SOLVER + OUTER COMPLEXITY
# ============================================================================

C_ENUM_SRC = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

static uint8_t f0[256], f1[256], delta[128];
static uint8_t x0bc_w[256][256], xab0_w[256][256];
static uint64_t vmask_x0bc[256][256][4], vmask_xab0[256][256][4];
static uint8_t rol(uint8_t x, int n) { return (uint8_t)((x << n) | (x >> (8 - n))); }

static void init_tables(void) {
    for (int i = 0; i < 256; i++) {
        f0[i] = rol((uint8_t)i, 1) ^ rol((uint8_t)i, 2) ^ rol((uint8_t)i, 7);
        f1[i] = rol((uint8_t)i, 3) ^ rol((uint8_t)i, 4) ^ rol((uint8_t)i, 6);
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) { delta[i] = d; d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6)); }
    memset(x0bc_w, 99, sizeof(x0bc_w)); memset(vmask_x0bc, 0, sizeof(vmask_x0bc));
    for (int b = 0; b < 256; b++) {
        for (int v = 0; v < 256; v++) {
            int cnt[256] = {0};
            for (int u = 0; u < 256; u++) cnt[(uint8_t)((u + v) ^ (u + (v ^ b)))]++;
            for (int c = 0; c < 256; c++) if (cnt[c]) vmask_x0bc[b][c][v >> 6] |= (1ULL << (v & 63));
        }
        int cnt[256] = {0};
        for (int u = 0; u < 256; u++) for (int v = 0; v < 256; v++) cnt[(uint8_t)((u + v) ^ (u + (v ^ b)))]++;
        for (int c = 0; c < 256; c++) if (cnt[c]) { int w = 0, x = cnt[c]; while (x < 65536) { x <<= 1; w++; } x0bc_w[b][c] = (uint8_t)w; }
    }
    memset(xab0_w, 99, sizeof(xab0_w)); memset(vmask_xab0, 0, sizeof(vmask_xab0));
    for (int a = 0; a < 256; a++) for (int b = 0; b < 256; b++) {
        for (int v = 0; v < 256; v++) {
            int ok = 0; for (int u = 0; u < 256; u++) if ((uint8_t)(u + v) == (uint8_t)((u ^ a) + (v ^ b))) { ok = 1; break; }
            if (ok) vmask_xab0[a][b][v >> 6] |= (1ULL << (v & 63));
        }
        if ((a ^ b) & 1) continue;
        int dp[4] = {1, 0, 0, 0};
        for (int bit = 0; bit < 8; bit++) {
            int ai = (a >> bit) & 1, bi = (b >> bit) & 1, ndp[4] = {0};
            for (int ci = 0; ci < 4; ci++) if (dp[ci]) {
                int uc = ci >> 1, vc = ci & 1;
                for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) {
                    int s = x + y + uc, t = (x ^ ai) + (y ^ bi) + vc;
                    if (((s ^ t) & 1) == 0) ndp[((s >> 1) << 1) | (t >> 1)] += dp[ci];
                }
            }
            memcpy(dp, ndp, sizeof(dp));
        }
        int tot = dp[0] + dp[1] + dp[2] + dp[3];
        if (tot > 0) { int w = 0, x = tot; while (x < 65536) { x <<= 1; w++; } xab0_w[a][b] = (uint8_t)w; }
    }
}

typedef struct { uint8_t s[4]; uint64_t d_mask[4]; } PatEntry;
typedef struct { PatEntry *entries; int count; } PatList;
static PatList build_pats(const int *ts, int n_t) {
    PatList pl; pl.entries = calloc(16384, sizeof(PatEntry)); pl.count = 0;
    int ht_sz = 1 << 20, *ht = malloc((size_t)ht_sz * sizeof(int)); memset(ht, -1, (size_t)ht_sz * sizeof(int));
    for (int d = 1; d < 256; d++) for (int k = 0; k < 256; k++) {
        uint8_t pat[4] = {0}; for (int m = 0; m < n_t; m++) pat[m] = (uint8_t)(k + delta[ts[m]]) ^ (uint8_t)((k ^ d) + delta[ts[m]]);
        uint32_t key = pat[0] | ((uint32_t)pat[1] << 8) | ((uint32_t)pat[2] << 16) | ((uint32_t)pat[3] << 24);
        uint32_t h = (key * UINT32_C(2654435761)) & (ht_sz - 1);
        int pos; while ((pos = ht[h]) >= 0) { if (memcmp(pl.entries[pos].s, pat, 4) == 0) break; h = (h + 1) & (ht_sz - 1); }
        if (pos < 0) { pos = pl.count++; ht[h] = pos; memcpy(pl.entries[pos].s, pat, 4); }
        pl.entries[pos].d_mask[d >> 6] |= (1ULL << (d & 63));
    }
    free(ht); return pl;
}

static int cell_weight(int ct, uint8_t s0, uint8_t s1, uint8_t s2, int del) {
    if (ct == 0) return x0bc_w[s0][del] + xab0_w[f0[del]][s1] + x0bc_w[s2][del];
    if (ct == 1) return (f1[del] == s1) ? (x0bc_w[s0][del] + xab0_w[del][s2]) : 99;
    if (ct == 2) return (f1[del] == s1) ? xab0_w[del][s2] : 99;
    if (ct == 3) return x0bc_w[s0][del];
    if (ct == 4) return xab0_w[del][s2];
    if (ct == 5) return (f1[del] == s1) ? x0bc_w[s0][del] : 99;
    return 99;
}

typedef struct { double wk; int wD; uint8_t d0, d1, d2; uint8_t s0[4], s1[4], s2[4]; uint8_t del[3]; } Sol;
static int cmp_sol(const void *a, const void *b) {
    const Sol *x = a, *y = b;
    if (x->wk != y->wk) return (x->wk < y->wk) ? -1 : 1;
    return (x->wD > y->wD) - (x->wD < y->wD);
}

int main(int argc, char **argv) {
    init_tables();
    int argi = 1;
    int max_w = atoi(argv[argi++]);
    double max_wk = atof(argv[argi++]);
    int n[3], ts[3][4], ct[3], off[3];
    for (int g = 0; g < 3; g++) {
        n[g] = atoi(argv[argi++]);
        for (int m = 0; m < n[g]; m++) ts[g][m] = atoi(argv[argi++]);
    }
    for (int g = 0; g < 3; g++) ct[g] = atoi(argv[argi++]);
    for (int g = 0; g < 3; g++) off[g] = atoi(argv[argi++]);

    PatList pl[3] = {build_pats(ts[0], n[0]), build_pats(ts[1], n[1]), build_pats(ts[2], n[2])};
    uint64_t *km[3];
    for (int g = 0; g < 3; g++) {
        km[g] = calloc((size_t)pl[g].count * 256 * 4, 8);
        for (int d = 1; d < 256; d++) for (int k = 0; k < 256; k++) {
            uint8_t pat[4] = {0};
            for (int m = 0; m < n[g]; m++) pat[m] = (uint8_t)(k + delta[ts[g][m]]) ^ (uint8_t)((k ^ d) + delta[ts[g][m]]);
            for (int i = 0; i < pl[g].count; i++) if (memcmp(pl[g].entries[i].s, pat, 4) == 0) {
                km[g][(i * 256 + d) * 4 + (k >> 6)] |= (1ULL << (k & 63));
                break;
            }
        }
    }

    static uint8_t cw[3][256][256][256], cdel[3][256][256][256], cm[3][256][256];
    for (int m = 0; m < 3; m++) {
        memset(cw[m], 99, 256*256*256);
        memset(cm[m], 99, 256*256);
        for (int del = 1; del < 256; del++) {
            int c = ct[m];
            for (int s0 = 0; s0 < 256; s0++) {
                if ((c == 0 || c == 1 || c == 3 || c == 5) && s0 == 0) continue;
                if ((c == 2 || c == 4) && s0 != 0) break;
                for (int s1 = 0; s1 < 256; s1++) {
                    if ((c == 0 || c == 1 || c == 2 || c == 5) && s1 == 0) continue;
                    if ((c == 3 || c == 4) && s1 != 0) break;
                    if ((c == 1 || c == 2 || c == 5) && s1 != f1[del]) continue;
                    for (int s2 = 0; s2 < 256; s2++) {
                        if ((c == 0 || c == 1 || c == 2 || c == 4) && s2 == 0) continue;
                        if ((c == 3 || c == 5) && s2 != 0) break;
                        int w = cell_weight(c, s0, s1, s2, del);
                        if (w <= max_w && w < cw[m][s0][s1][s2]) {
                            cw[m][s0][s1][s2] = (uint8_t)w;
                            cdel[m][s0][s1][s2] = (uint8_t)del;
                        }
                    }
                }
            }
        }
        for (int s0 = 0; s0 < 256; s0++) for (int s1 = 0; s1 < 256; s1++) {
            uint8_t mn = 99; for (int s2 = 0; s2 < 256; s2++) if (cw[m][s0][s1][s2] < mn) mn = cw[m][s0][s1][s2];
            cm[m][s0][s1] = mn;
        }
    }

    Sol *sols = malloc(200000 * sizeof(Sol));
    int n_sols = 0;
    for (int i = 0; i < pl[0].count; i++) {
        uint8_t u[3] = {0,0,0}; for (int q=0; q<n[0]; q++) u[off[0]+q] = pl[0].entries[i].s[q];
        for (int j = 0; j < pl[1].count; j++) {
            uint8_t v[3] = {0,0,0}; for (int q=0; q<n[1]; q++) v[off[1]+q] = pl[1].entries[j].s[q];
            if (cm[0][u[0]][v[0]] + cm[1][u[1]][v[1]] + cm[2][u[2]][v[2]] > max_w) continue;
            for (int k = 0; k < pl[2].count; k++) {
                uint8_t w[3] = {0,0,0}; for (int q=0; q<n[2]; q++) w[off[2]+q] = pl[2].entries[k].s[q];
                int wt = cw[0][u[0]][v[0]][w[0]] + cw[1][u[1]][v[1]][w[1]] + cw[2][u[2]][v[2]][w[2]];
                if (wt > max_w) continue;
                uint8_t del[3] = {cdel[0][u[0]][v[0]][w[0]], cdel[1][u[1]][v[1]][w[1]], cdel[2][u[2]][v[2]][w[2]]};
                double bw[3] = {99, 99, 99}; int bd[3] = {-1, -1, -1};
                uint64_t *kms[3] = {km[0], km[1], km[2]};
                for (int g = 0; g < 3; g++) {
                    for (int d = 1; d < 256; d++) {
                        int pe = g==0?i:(g==1?j:k);
                        if (!(pl[g].entries[pe].d_mask[d>>6] & (1ULL<<(d&63)))) continue;
                        uint64_t msk[4]; memcpy(msk, &kms[g][(pe*256+d)*4], 32);
                        for (int m = 0; m < 3; m++) {
                            int q = m - off[g];
                            if (q < 0 || q >= n[g]) continue;
                            int t = ts[g][q], c = ct[m];
                            if (c == 0) {
                                if (g == 1) {
                                    for (int kk=0;kk<256;kk++) if (msk[kk>>6]&(1ULL<<(kk&63))) {
                                        uint8_t sk=(uint8_t)(kk+delta[t]);
                                        if (!(vmask_xab0[f0[del[m]]][v[m]][sk>>6]&(1ULL<<(sk&63)))) msk[kk>>6]&=~(1ULL<<(kk&63));
                                    }
                                } else if (g == 2) {
                                    for (int kk=0;kk<256;kk++) if (msk[kk>>6]&(1ULL<<(kk&63))) {
                                        uint8_t sk=(uint8_t)(kk+delta[t]);
                                        if (!(vmask_x0bc[w[m]][del[m]][sk>>6]&(1ULL<<(sk&63)))) msk[kk>>6]&=~(1ULL<<(kk&63));
                                    }
                                }
                            } else if (c == 1 || c == 5) {
                                if (g == 0) {
                                    for (int kk=0;kk<256;kk++) if (msk[kk>>6]&(1ULL<<(kk&63))) {
                                        uint8_t sk=(uint8_t)(kk+delta[t]);
                                        if (!(vmask_x0bc[u[m]][del[m]][sk>>6]&(1ULL<<(sk&63)))) msk[kk>>6]&=~(1ULL<<(kk&63));
                                    }
                                }
                            }
                        }
                        int cnt = __builtin_popcountll(msk[0])+__builtin_popcountll(msk[1])+__builtin_popcountll(msk[2])+__builtin_popcountll(msk[3]);
                        if (cnt > 0 && 8.0 - log2((double)cnt) < bw[g]) {
                            bw[g] = 8.0 - log2((double)cnt);
                            bd[g] = d;
                        }
                    }
                }
                if (bd[0] < 0 || bd[1] < 0 || bd[2] < 0) continue;
                double wkt = bw[0] + bw[1] + bw[2];
                if (wkt > max_wk) continue;
                if (n_sols < 200000) {
                    Sol *s = &sols[n_sols++];
                    s->wk = wkt; s->wD = wt; s->d0=bd[0]; s->d1=bd[1]; s->d2=bd[2];
                    memcpy(s->s0, pl[0].entries[i].s, 4);
                    memcpy(s->s1, pl[1].entries[j].s, 4);
                    memcpy(s->s2, pl[2].entries[k].s, 4);
                    memcpy(s->del, del, 3);
                }
            }
        }
    }
    qsort(sols, n_sols, sizeof(Sol), cmp_sol);
    int shown = 0;
    for (int i = 0; i < n_sols && shown < 220; i++) {
        int dup = 0;
        for (int j = 0; j < i; j++) if (sols[j].d0==sols[i].d0 && sols[j].d1==sols[i].d1 && sols[j].d2==sols[i].d2 && sols[j].wD==sols[i].wD && sols[j].del[0]==sols[i].del[0]) { dup=1; break; }
        if (dup) continue;
        printf("%.4f %d %d %d %d", sols[i].wk, sols[i].wD, sols[i].d0, sols[i].d1, sols[i].d2);
        for (int q=0;q<n[0];q++) printf(" %d", sols[i].s0[q]);
        for (int q=0;q<n[1];q++) printf(" %d", sols[i].s1[q]);
        for (int q=0;q<n[2];q++) printf(" %d", sols[i].s2[q]);
        printf(" %d %d %d\n", sols[i].del[0], sols[i].del[1], sols[i].del[2]);
        shown++;
    }
    return 0;
}
"""


def solve_c_family(bin_path, side, start, stop, s_grp, r_base, j0, max_w, max_wk, drop_m0_slot0=False):
    rounds = stop - start
    t_groups = [[], [], []]
    r_starts = [r_base, r_base + 4, r_base + 8]
    ct = []
    for m, rb in enumerate(r_starts):
        jm = (j0 + m) % 4
        jm1 = (jm + 1) % 4
        base_ct = 0 if (jm % 2 == 0) else 1
        slots = [(rb, jm), (rb + 1, jm1), (rb + 2, jm1)]
        in_slots = [start <= rr < stop for rr, _ in slots]
        if m == 0 and drop_m0_slot0:
            in_slots[0] = False
        if in_slots == [True, True, True]:
            ct.append(base_ct)
        elif in_slots == [False, True, True]:
            ct.append(2 if base_ct == 1 else 99)
        elif in_slots == [False, False, True]:
            ct.append(4)
        elif in_slots == [True, False, False]:
            ct.append(3)
        elif in_slots == [True, True, False]:
            ct.append(5 if base_ct == 1 else 99)
        else:
            ct.append(99)
        for g_idx, (rr, jj) in enumerate(slots):
            if start <= rr < stop and not (m == 0 and g_idx == 0 and drop_m0_slot0):
                t_groups[g_idx].append(4 * rr + jj)

    if any(c == 99 for c in ct) or any(not ts for ts in t_groups):
        return []
    off = [((ts[0] // 4) - (r_base if gi == 0 else r_base + 1)) // 4 for gi, ts in enumerate(t_groups)]
    args = [str(bin_path), str(max_w), str(max_wk)]
    for ts in t_groups:
        args.append(str(len(ts)))
        args.extend(str(t) for t in ts)
    args.extend(str(c) for c in ct)
    args.extend(str(o) for o in off)
    out = subprocess.check_output(args, text=True).strip().splitlines()
    trails = []
    for line in out:
        nums = [int(x) if i > 0 else float(x) for i, x in enumerate(line.split())]
        _, wD, d0, d1, d2 = nums[0], nums[1], nums[2], nums[3], nums[4]
        ptr = 5
        dmk = [0] * 16
        dmk[s_grp[0]] = d0; dmk[s_grp[1]] = d1; dmk[s_grp[2]] = d2
        dsk = [0] * (4 * rounds)
        for ts in t_groups:
            for t in ts:
                dsk[t - 4 * start] = nums[ptr]
                ptr += 1
        dels = nums[ptr:ptr + 3]
        jm0 = j0
        jm0_1 = (jm0 + 1) % 4
        jm2 = (j0 + 2) % 4
        jm2_1 = (jm2 + 1) % 4
        st0 = [0] * 8
        stE = [0] * 8
        if start == r_base + 1:
            st0[(2 * jm0 + 2) % 8] = dels[0]
        elif start == r_base and drop_m0_slot0:
            st0[(2 * jm0 + 1) % 8] = dels[0]
        elif start == r_base + 2:
            st0[(2 * jm0_1 + 1) % 8] = dels[0]
        if stop - 1 == r_base + 8:
            stE[(2 * jm2 + 1) % 8 if (stop - 1 == 31) else (2 * jm2 + 2) % 8] = dels[2]
        elif stop - 1 == r_base + 9:
            stE[(2 * jm2 + 2) % 8 if (stop - 1 == 31) else (2 * jm2_1 + 1) % 8] = dels[2]
        vs, wkb = compute_exact_weak_key_sets(start, rounds, dmk, dsk)
        if vs is None:
            continue
        trails.append({
            "side": side, "start": start, "stop": stop, "rounds": rounds,
            "S": sorted(s_grp), "weight": wD, "wk_bits": round(wkb, 4),
            "dmk": dmk, "dsk": dsk, "st0": st0, "stE": stE,
            "valid_sets": {str(k): v for k, v in vs.items()},
            "valid_set_sizes": {str(k): len(v) for k, v in vs.items()},
        })
    return trails


def solve_cpsat_trail(side, start, stop, S, beg, end, tz_w=10, wd_w=1, max_wd=16, sec=3.0, fix_dmk=None, zero_window_required=True, ban_dsk=None):
    """Exact bit-level CP-SAT solver for a concrete half-cipher trail."""
    rounds = stop - start
    m = cp_model.CpModel()
    byte = lambda: [m.new_bool_var("") for _ in range(8)]
    const = lambda x: [m.new_constant(x >> i & 1) for i in range(8)]

    def xor(*args):
        out = byte()
        for i in range(8):
            m.add_bool_xor([a[i] for a in args] + [out[i].Not()])
        return out

    f = lambda x, w: xor(*[[x[(i - r) % 8] for i in range(8)] for r in ((1, 2, 7) if w == 0 else (3, 4, 6))])
    ws = []

    def add_xdp(a, b):
        c = byte()
        m.add_bool_xor([a[0], b[0], c[0].Not()])
        for i in range(7):
            w = m.new_bool_var("")
            m.add_allowed_assignments([a[i], b[i], c[i], a[i + 1], b[i + 1], c[i + 1], w], XDP_TABLE)
            ws.append(w)
        return c

    def act_add(a, b):
        c = byte()
        cr = m.new_bool_var("")
        m.add(sum((1 << i) * (a[i] + b[i] - c[i]) for i in range(8)) == 256 * cr)
        return c

    Sset = set(S)
    used_idx = {key_index(t) for t in range(4 * start, 4 * stop)}
    dmk = [byte() if i in Sset else const(0) for i in range(16)]
    tz_pen = []
    for idx_pos, i in enumerate(S):
        m.add(sum(dmk[i]) >= 1)
        if fix_dmk is not None:
            for bit in range(8):
                m.add(dmk[i][bit] == ((fix_dmk[idx_pos] >> bit) & 1))
        prev = None
        for bit in range(7):
            u = m.new_bool_var("")
            if prev is None:
                m.add(u == dmk[i][bit])
            else:
                m.add_max_equality(u, [prev, dmk[i][bit]])
            prev = u
            tz_pen.append(u)

    k0 = [byte() if (i in Sset or i in used_idx) else const(0) for i in range(16)]
    k1 = [xor(a, b) if i in Sset else a for i, (a, b) in enumerate(zip(k0, dmk))]
    dsk, sk0, sk1 = {}, {}, {}
    x = [byte() for _ in range(8)]
    states = [x]
    xa = [byte() for _ in range(8)]
    xb = [xor(a, b) for a, b in zip(xa, x)]

    for r in range(start, stop):
        for j in range(4):
            t = 4 * r + j
            idx = key_index(t)
            sk0_t = act_add(k0[idx], const(DELTA[t]))
            sk1_t = act_add(k1[idx], const(DELTA[t])) if idx in Sset else sk0_t
            dsk[t] = xor(sk0_t, sk1_t)
            sk0[t] = sk0_t
            sk1[t] = sk1_t
        y = x[:]
        y[1] = add_xdp(x[1], xor(f(x[0], 1), dsk[4 * r]))
        y[3] = xor(x[3], add_xdp(f(x[2], 0), dsk[4 * r + 1]))
        y[5] = add_xdp(x[5], xor(f(x[4], 1), dsk[4 * r + 2]))
        y[7] = xor(x[7], add_xdp(f(x[6], 0), dsk[4 * r + 3]))
        x = y[-1:] + y[:-1] if r != 31 else y
        states.append(x)

        ya, yb = xa[:], xb[:]
        s00, s01, s02, s03 = sk0[4 * r], sk0[4 * r + 1], sk0[4 * r + 2], sk0[4 * r + 3]
        s10, s11, s12, s13 = sk1[4 * r], sk1[4 * r + 1], sk1[4 * r + 2], sk1[4 * r + 3]
        ya[1] = act_add(xa[1], xor(f(xa[0], 1), s00))
        ya[3] = xor(xa[3], act_add(f(xa[2], 0), s01))
        ya[5] = act_add(xa[5], xor(f(xa[4], 1), s02))
        ya[7] = xor(xa[7], act_add(f(xa[6], 0), s03))
        xa = ya[-1:] + ya[:-1] if r != 31 else ya
        yb[1] = act_add(xb[1], xor(f(xb[0], 1), s10))
        yb[3] = xor(xb[3], act_add(f(xb[2], 0), s11))
        yb[5] = act_add(xb[5], xor(f(xb[4], 1), s12))
        yb[7] = xor(xb[7], act_add(f(xb[6], 0), s13))
        xb = yb[-1:] + yb[:-1] if r != 31 else yb
        for aa, bb, dd in zip(xa, xb, x):
            df = xor(aa, bb)
            for u, v in zip(df, dd):
                m.add(u == v)

    for lim_m, st_vec in ((beg, states[0]), (end, states[-1])):
        if lim_m == 0:
            for b in st_vec:
                for v in b:
                    m.add(v == 0)
        elif lim_m == 1:
            ab = [m.new_bool_var("") for _ in range(8)]
            for j, b in enumerate(st_vec):
                for v in b:
                    m.add(v <= ab[j])
            m.add(sum(ab) <= 1)

    if zero_window_required:
        z_flags = []
        for st_r in states[1:-1]:
            zf = m.new_bool_var("")
            for b in st_r:
                for v in b:
                    m.add(v <= 1 - zf)
            z_flags.append(zf)
        m.add(sum(z_flags) >= 2)

    if ban_dsk:
        for prev_dsk in ban_dsk:
            lits = []
            for idx, t in enumerate(range(4 * start, 4 * stop)):
                v_req = prev_dsk[idx]
                for bit in range(8):
                    lits.append(dsk[t][bit].Not() if ((v_req >> bit) & 1) else dsk[t][bit])
            m.add_bool_or(lits)

    m.add(sum(ws) <= max_wd)
    m.minimize(tz_w * sum(tz_pen) + wd_w * sum(ws))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = sec
    solver.parameters.num_search_workers = 8
    solver.parameters.random_seed = 18033
    st = solver.solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    val = lambda b: sum(solver.value(v) << i for i, v in enumerate(b))
    dmk_arr = [val(dmk[i]) for i in range(16)]
    dsk_arr = [val(dsk[t]) for t in range(4 * start, 4 * stop)]
    st_arr = [[val(b) for b in row] for row in states]
    vs, wkb = compute_exact_weak_key_sets(start, rounds, dmk_arr, dsk_arr)
    return {
        "side": side, "start": start, "stop": stop, "rounds": rounds,
        "S": sorted(S), "weight": int(sum(solver.value(w) for w in ws)),
        "wk_bits": round(wkb, 4), "dmk": dmk_arr, "dsk": dsk_arr,
        "st0": st_arr[0], "stE": st_arr[-1],
        "valid_sets": {str(k): v for k, v in vs.items()},
        "valid_set_sizes": {str(k): len(v) for k, v in vs.items()},
    }


def solve_cpsat_dmk_family(side, start, stop, S, beg, end, tz_w, wd_w, max_wd, fdmk, k_sols=4, sec=2.5):
    """Collect up to k_sols distinct dsk instantiations for a fixed dmk to capture minimal wk_bits."""
    res, ban = [], []
    for _ in range(k_sols):
        r = solve_cpsat_trail(side, start, stop, S, beg, end, tz_w, wd_w, max_wd, sec=sec, fix_dmk=fdmk, ban_dsk=ban)
        if not r:
            break
        res.append(r)
        ban.append(r["dsk"])
    return res


def outer_round_mechanics(start, stop, dmk1, st0, dmk2, stE, merged_vs):
    """Exact numerical outer-round active-byte, filter-bit, minimal key support, and MSB invariance checks."""
    rng = random.Random(202612)

    def enc_top(p, k):
        x = list(p); whiten(x, k[12:16], False); sk = mk_to_sk(k)
        for r in range(start):
            x = round_function(x, sk[4 * r:4 * r + 4], False)
            x = x[-1:] + x[:-1]
        return x

    def dec_bot(c, k):
        x = list(c); whiten(x, k[:4], True); sk = mk_to_sk(k)
        for r in reversed(range(stop, 32)):
            if r != 31:
                x = x[1:] + x[:1]
            x = round_function(x, sk[4 * r:4 * r + 4], True)
        return x

    # Top active P bytes + minimal key support
    p_act = [False] * 8
    p_samples = []
    for _ in range(300):
        k0 = [rng.randrange(256) for _ in range(16)]
        sk0, sk1 = mk_to_sk(k0), mk_to_sk(xor_bytes(k0, dmk1))
        pa = [rng.randrange(256) for _ in range(8)]
        pb = xor_bytes(pa, st0)
        for r in reversed(range(start)):
            pa = pa[1:] + pa[:1]; pa = round_function(pa, sk0[4 * r:4 * r + 4], True)
            pb = pb[1:] + pb[:1]; pb = round_function(pb, sk1[4 * r:4 * r + 4], True)
        whiten(pa, k0[12:16], True); whiten(pb, xor_bytes(k0, dmk1)[12:16], True)
        for i in range(8):
            if pa[i] != pb[i]:
                p_act[i] = True
        p_samples.append((k0, pa, pb))
    actP = [i for i in range(8) if p_act[i]]

    top_supp = []
    for j in range(16):
        bad = False
        for k0, pa, pb in p_samples[:100]:
            ka = list(k0); ka[j] = (k0[j] + 17) & 255
            if xor_bytes(enc_top(pa, ka), enc_top(pb, xor_bytes(ka, dmk1))) != st0:
                bad = True; break
        if bad:
            top_supp.append(j)
    non_top = [j for j in range(16) if j not in top_supp]
    for k0, pa, pb in p_samples:
        ka = list(k0)
        for j in non_top:
            ka[j] = rng.randrange(256)
        assert xor_bytes(enc_top(pa, ka), enc_top(pb, xor_bytes(ka, dmk1))) == st0

    # Bottom active C bytes + free bits + minimal key support + exact MSB fold check
    c_act = [False] * 8
    dc_vals = [set() for _ in range(8)]
    c_samples = []
    for _ in range(300):
        k0 = [rng.randrange(256) for _ in range(16)]
        sk0, sk2 = mk_to_sk(k0), mk_to_sk(xor_bytes(k0, dmk2))
        ca = [rng.randrange(256) for _ in range(8)]
        cb = xor_bytes(ca, stE)
        for r in range(stop, 32):
            ca = round_function(ca, sk0[4 * r:4 * r + 4], False)
            cb = round_function(cb, sk2[4 * r:4 * r + 4], False)
            if r != 31:
                ca = ca[-1:] + ca[:-1]; cb = cb[-1:] + cb[:-1]
        whiten(ca, k0[:4], False); whiten(cb, xor_bytes(k0, dmk2)[:4], False)
        for i in range(8):
            dc = ca[i] ^ cb[i]
            dc_vals[i].add(dc)
            if dc != 0:
                c_act[i] = True
        c_samples.append((k0, ca, cb))
    actC = [i for i in range(8) if c_act[i]]
    free_C_bits = 8 * sum(1 for s in dc_vals if len(s) == 1)

    bot_supp = []
    for j in range(16):
        bad = False
        for k0, ca, cb in c_samples[:100]:
            ka = list(k0); ka[j] = (k0[j] + 17) & 255
            if xor_bytes(dec_bot(ca, ka), dec_bot(cb, xor_bytes(ka, dmk2))) != stE:
                bad = True; break
        if bad:
            bot_supp.append(j)
    non_bot = [j for j in range(16) if j not in bot_supp]
    for k0, ca, cb in c_samples:
        ka = list(k0)
        for j in non_bot:
            ka[j] = rng.randrange(256)
        assert xor_bytes(dec_bot(ca, ka), dec_bot(cb, xor_bytes(ka, dmk2))) == stE

    msb_bot = []
    for j in bot_supp:
        ok = True
        for k0, ca, cb in c_samples[:200]:
            ka = list(k0); ka[j] ^= 0x80
            if xor_bytes(dec_bot(ca, ka), dec_bot(cb, xor_bytes(ka, dmk2))) != stE:
                ok = False; break
        if ok:
            msb_bot.append(j)
    # Also check simultaneous MSB flip of all msb_bot bytes allowed by valid_sets
    if msb_bot:
        for k0, ca, cb in c_samples[:200]:
            ka = list(k0)
            for j in msb_bot:
                ka[j] ^= 0x80
            assert xor_bytes(dec_bot(ca, ka), dec_bot(cb, xor_bytes(ka, dmk2))) == stE

    return {
        "actP": actP, "struct_bits": 8 * len(actP), "top_supp": top_supp,
        "actC": actC, "free_C_bits": free_C_bits, "bot_supp": bot_supp, "msb_bot": msb_bot,
    }


def poisson_tail(lam, tau):
    if tau <= 0:
        return 1.0
    if lam <= 0.0:
        return 0.0
    if lam <= tau:
        log_lam = math.log(lam)
        term = math.exp(-lam + tau * log_lam - math.lgamma(tau + 1))
        total = term
        k = tau
        while term > 1e-16 * total and k < tau + 200:
            k += 1
            term *= lam / k
            total += term
        return min(1.0, total)
    cdf = math.exp(-lam)
    term = cdf
    for k in range(1, tau):
        term *= lam / k
        cdf += term
    return max(0.0, 1.0 - cdf)


def valid_bits(merged_vs, idx):
    v = merged_vs.get(str(idx))
    return math.log2(len(v)) if v is not None else 8.0


def compute_exact_complexity(e0, e1, mlog2_boom, mech):
    start, stop = e0["start"], e1["stop"]
    wk_tot = e0["wk_bits"] + e1["wk_bits"]
    subset_log2 = 128.0 - wk_tot
    merged_vs = {}
    merged_vs.update(e0["valid_sets"])
    merged_vs.update(e1["valid_sets"])

    bot_supp = mech["bot_supp"]
    top_supp = mech["top_supp"]
    msb_bot = mech["msb_bot"]
    bot_raw = sum(valid_bits(merged_vs, j) for j in bot_supp)
    bot_fold = 0.0
    for j in msb_bot:
        vs = merged_vs.get(str(j), list(range(256)))
        vset = set(vs)
        if all((x ^ 0x80) in vset for x in vs):
            bot_fold += 1.0
    bot_eff = bot_raw - bot_fold

    r_bot = 32 - stop
    bot_cost_frac = (1.0 / 128.0) if r_bot == 0 else (r_bot / 32.0)
    m_bits = mech["struct_bits"]
    top_only = [j for j in top_supp if j not in bot_supp]

    best = None
    for s in (64, 32, 16, 8, 4, 2, 1):
        log2_N = (64.0 + mlog2_boom + math.log2(s)) / 2.0
        if log2_N >= 64.0:
            continue
        log2_D = log2_N + 2.0
        log2_surv_bot = 2.0 * log2_N + 2.0 * m_bits - 128.0
        log2_Q0 = bot_eff + log2_surv_bot
        fp = 2.0 ** (2.0 * log2_N - 128.0)

        T1 = 2.0 ** log2_D
        T2 = (2.0 ** bot_eff) * (2.0 ** log2_D) * bot_cost_frac

        if start == 2:
            top_eff = sum(valid_bits(merged_vs, j) for j in top_only)
            T3 = (2.0 ** log2_Q0) * (2.0 ** top_eff) * (2.0 / 32.0)
            outer_eff = bot_eff + top_eff
        elif start == 3:
            b3_15 = sum(valid_bits(merged_vs, j) for j in (3, 15) if j not in bot_supp)
            b2_7_14 = sum(valid_bits(merged_vs, j) for j in (2, 7, 14) if j not in bot_supp)
            b11 = valid_bits(merged_vs, 11) if 11 not in bot_supp else 0.0
            b1_6_13 = sum(valid_bits(merged_vs, j) for j in (1, 6, 13) if j not in bot_supp)
            T3a = (2.0 ** (log2_Q0 + b3_15)) * (1.0 / 32.0)
            lQ1 = log2_Q0 + b3_15 - 16.0
            T3b = (2.0 ** (lQ1 + b2_7_14)) * (1.0 / 32.0)
            lQ2 = lQ1 + b2_7_14 - 16.0
            T3c = (2.0 ** (lQ2 + 9.0)) * (1.0 / 32.0)
            T3d = (2.0 ** (lQ2 + b11)) * (1.0 / 32.0)
            lQ4 = lQ2 + b11 - 16.0
            T3e = (2.0 ** (lQ4 + 16.0)) * (1.0 / 32.0)
            T3 = T3a + T3b + T3c + T3d + T3e
            outer_eff = bot_eff + b3_15 + b2_7_14 + b1_6_13 + b11
        else:
            raise ValueError(start)

        remaining_bits = subset_log2 - outer_eff
        for tau in range(1, max(4, int(2 * s) + 6)):
            ps = poisson_tail(s, tau)
            if ps < 0.50:
                break
            pf = poisson_tail(fp, tau)
            exp_fa = pf * (2.0 ** outer_eff)
            T4 = (1.0 + exp_fa) * (2.0 ** remaining_bits)
            T_tot = T1 + T2 + T3 + T4
            lt = math.log2(T_tot)
            if best is None or lt < best["log2_T"]:
                best = {
                    "s": s, "tau": tau, "p_succ": round(ps, 4),
                    "log2_D_per_key": round(log2_N, 4),
                    "log2_D": round(log2_D, 4),
                    "log2_M": round(log2_D, 4),
                    "log2_T": round(lt, 4),
                    "log2_T1": round(math.log2(T1), 4),
                    "log2_T2": round(math.log2(T2), 4),
                    "log2_T3": round(math.log2(T3), 4),
                    "log2_T4": round(math.log2(T4), 4),
                    "outer_eff_bits": round(outer_eff, 4),
                    "remaining_wk_bits": round(remaining_bits, 4),
                    "exp_false_outer_keys": round(exp_fa, 4),
                }
    return best


def run_task_a():
    t0 = time.time()
    print("=== TASK A: HIGH-DENSITY SINGLE-CONFIGURATION SUBSET OPTIMIZATION ===", flush=True)
    c_src = Path("/tmp/hight_cov2_enum_gen2.c")
    c_bin = Path("/tmp/hight_cov2_enum_gen2")
    c_src.write_text(C_ENUM_SRC)
    subprocess.check_call(["cc", "-O3", str(c_src), "-o", str(c_bin), "-lm"])

    # 1. Generate fast deterministic pool of periodic + targeted CP-SAT half-trails
    e0_pool, e1_pool = [], []
    # Exact C periodic enumeration on the key core families
    for side, start, stop, tgtS, mw, max_wk in [
        ("E0", 3, 14, [3, 7, 11], 17, 10.5),
        ("E0", 3, 15, [3, 7, 11], 17, 10.5),
        ("E0", 2, 14, [0, 4, 12], 17, 10.5),
        ("E0", 2, 15, [0, 4, 12], 17, 11.5),
        ("E0", 2, 13, [0, 4, 12], 16, 13.0),
        ("E1", 19, 31, [3, 7, 15], 17, 12.0),
        ("E1", 19, 30, [3, 7, 15], 15, 12.0),
    ]:
        for j0 in range(4):
            for r_base in range(start - 2, start + 3):
                if r_base < 0 or r_base + 8 >= stop:
                    continue
                for drop in (False, True):
                    if drop and (r_base != start or j0 % 2 == 0):
                        continue
                    g0 = {key_index(4 * (r_base + 4 * m) + (j0 + m) % 4) for m in range(3) if start <= r_base + 4 * m < stop and not (m == 0 and drop)}
                    g1 = {key_index(4 * (r_base + 4 * m + 1) + (j0 + m + 1) % 4) for m in range(3) if start <= r_base + 4 * m + 1 < stop}
                    g2 = {key_index(4 * (r_base + 4 * m + 2) + (j0 + m + 1) % 4) for m in range(3) if start <= r_base + 4 * m + 2 < stop}
                    if len(g0) == 1 and len(g1) == 1 and len(g2) == 1:
                        s_grp = [next(iter(g0)), next(iter(g1)), next(iter(g2))]
                        if sorted(s_grp) == tgtS and abs(r_base - start) <= 1 and (stop - 1) - (r_base + 10) <= 1:
                            res = solve_c_family(c_bin, side, start, stop, s_grp, r_base, j0, mw, max_wk, drop)
                            (e0_pool if side == "E0" else e1_pool).extend(res)

    # Targeted exact CP-SAT trails for specific Pareto geometries & dmk classes (collect multiple dsk where optimal wk varies)
    cpsat_specs = [
        ("E0", 2, 12, [0, 4, 12], 0, 1, 10, 1, 13, [168, 240, 16], 2),
        ("E0", 2, 12, [1, 5, 13], 0, 1, 10, 1, 13, [184, 48, 48], 2),
        ("E0", 2, 13, [0, 4, 12], 0, 1, 1, 4, 16, [168, 16, 16], 6),
        ("E0", 2, 14, [0, 4, 12], 0, 0, 10, 1, 17, [55, 6, 6], 2),
        ("E0", 3, 14, [3, 7, 11], 1, 0, 10, 1, 16, [4, 122, 12], 4),
        ("E0", 3, 14, [3, 7, 11], 1, 0, 10, 1, 16, [12, 122, 12], 4),
        ("E0", 3, 14, [3, 7, 11], 1, 0, 10, 1, 15, [16, 184, 240], 2),
        ("E0", 3, 15, [3, 7, 11], 1, 0, 10, 1, 15, [16, 248, 16], 2),
        ("E1", 21, 32, [0, 4, 8], 1, 1, 10, 1, 13, [16, 152, 48], 6),
        ("E1", 22, 32, [0, 4, 8], 0, 1, 10, 1, 14, [240, 152, 240], 4),
        ("E1", 22, 32, [0, 4, 8], 0, 1, 10, 1, 14, [48, 152, 240], 3),
        ("E1", 20, 30, [4, 9, 12], 1, 0, 10, 1, 12, [48, 184, 48], 6),
        ("E1", 18, 30, [4, 9, 12], 0, 0, 10, 1, 17, [48, 184, 112], 2),
        ("E1", 17, 30, [4, 9, 12], 0, 0, 10, 1, 17, [4, 234, 4], 2),
        ("E1", 20, 30, [0, 4, 8], 1, 0, 10, 1, 16, [16, 152, 112], 3),
        ("E1", 19, 31, [3, 7, 15], 1, 0, 10, 1, 16, [52, 8, 8], 2),
        ("E1", 19, 31, [3, 7, 15], 1, 0, 10, 1, 16, [171, 168, 104], 2),
        ("E1", 19, 31, [3, 7, 15], 1, 0, 10, 1, 16, [230, 12, 12], 2),
        ("E1", 19, 30, [3, 7, 15], 1, 0, 10, 1, 15, [171, 168, 168], 2),
        ("E1", 21, 31, [0, 4, 8], 1, 0, 10, 1, 12, [16, 152, 240], 6),
        ("E1", 21, 31, [0, 4, 8], 1, 0, 10, 1, 12, [16, 152, 112], 6),
    ]
    for side, st, sp, S, beg, end, tw, ww, mw, fdmk, k_sols in cpsat_specs:
        rs = solve_cpsat_dmk_family(side, st, sp, S, beg, end, tw, ww, mw, fdmk, k_sols=k_sols, sec=2.5)
        (e0_pool if side == "E0" else e1_pool).extend(rs)

    # Derive zero-tail boundary slices E0[3,15)->[3,14) and E1[21,32)->[21,31) cleanly
    e0_slices = []
    for tr in e0_pool:
        if tr["start"] == 3 and tr["stop"] == 15 and tr["stE"] == [0] * 8 and tr["dsk"][44:48] == [0, 0, 0, 0]:
            dsk_s = tr["dsk"][:44]
            vs, wkb = compute_exact_weak_key_sets(3, 11, tr["dmk"], dsk_s)
            if vs is not None:
                e0_slices.append({
                    "side": "E0", "start": 3, "stop": 14, "rounds": 11, "S": tr["S"],
                    "weight": tr["weight"], "wk_bits": round(wkb, 4),
                    "dmk": tr["dmk"], "dsk": dsk_s, "st0": tr["st0"], "stE": [0] * 8,
                    "valid_sets": {str(k): v for k, v in vs.items()},
                    "valid_set_sizes": {str(k): len(v) for k, v in vs.items()},
                })
    e0_pool.extend(e0_slices)

    e1_slices = []
    for tr in e1_pool:
        if tr["start"] == 21 and tr["stop"] == 32 and tr["dsk"][36:40] == [0, 0, 0, 0]:
            dsk_s = tr["dsk"][:40]
            vs, wkb = compute_exact_weak_key_sets(21, 10, tr["dmk"], dsk_s)
            if vs is not None:
                e1_slices.append({
                    "side": "E1", "start": 21, "stop": 31, "rounds": 10, "S": tr["S"],
                    "weight": tr["weight"], "wk_bits": round(wkb, 4),
                    "dmk": tr["dmk"], "dsk": dsk_s, "st0": tr["st0"], "stE": [0] * 8,
                    "valid_sets": {str(k): v for k, v in vs.items()},
                    "valid_set_sizes": {str(k): len(v) for k, v in vs.items()},
                })
    e1_pool.extend(e1_slices)

    # Deduplicate and evaluate all collected half-trails on 2^21 pairs (pre-screen), keeping positive hits
    def dedup_and_eval(pool):
        u = {}
        for tr in pool:
            k = (tr["side"], tr["start"], tr["stop"], tuple(tr["dmk"]), tuple(tr["dsk"]), tuple(tr["st0"]), tuple(tr["stE"]))
            if k not in u:
                u[k] = tr
        kept = []
        for tr in u.values():
            verify_trail_round_range(tr)
            h, tot, nz, emp = measure_diff(tr, N=1 << 15, M=64)
            if h > 0:
                tr["emp_hits"] = h
                tr["emp_total"] = tot
                tr["emp_nz_keys"] = nz
                tr["emp_mlog2"] = round(emp, 4)
                kept.append(tr)
        return kept

    e0s = dedup_and_eval(e0_pool)
    e1s = dedup_and_eval(e1_pool)
    print(f"Task A evaluated half-trails: {len(e0s)} E0, {len(e1s)} E1 ({time.time()-t0:.1f}s)", flush=True)

    # First keep only best emp_mlog2 per (side, start, stop, S, st_join, wk_bits), then near-Pareto prune per geometry
    def prune(lst):
        by_wk = {}
        for tr in lst:
            stj = tuple(tr["stE"]) if tr["side"] == "E0" else tuple(tr["st0"])
            k = (tr["side"], tr["start"], tr["stop"], tuple(tr["S"]), stj, round(tr["wk_bits"], 4))
            if k not in by_wk or tr["emp_mlog2"] < by_wk[k]["emp_mlog2"]:
                by_wk[k] = tr
        by_g = {}
        for tr in by_wk.values():
            stj = tuple(tr["stE"]) if tr["side"] == "E0" else tuple(tr["st0"])
            by_g.setdefault((tr["side"], tr["start"], tr["stop"], tuple(tr["S"]), stj), []).append(tr)
        out = []
        for grp in by_g.values():
            grp.sort(key=lambda x: (x["wk_bits"], x["emp_mlog2"]))
            be = 999.0
            for tr in grp:
                if tr["emp_mlog2"] < be + 0.3:
                    out.append(tr)
                    if tr["emp_mlog2"] < be:
                        be = tr["emp_mlog2"]
        return out

    e0p, e1p = prune(e0s), prune(e1s)
    target_spans = {(3, 31), (3, 32), (2, 31), (2, 30), (3, 30)}
    cands = []
    for e0 in e0p:
        for e1 in e1p:
            if (e0["start"], e1["stop"]) not in target_spans:
                continue
            if set(e0["S"]) & set(e1["S"]):
                continue
            em_r = e1["start"] - e0["stop"]
            if not (2 <= em_r <= 8):
                continue
            if 2.0 * e0["emp_mlog2"] + 2.0 * e1["emp_mlog2"] > 63.8:
                continue
            cands.append((e0["wk_bits"] + e1["wk_bits"], e0, e1))

    # Memoized E_M evaluation across (2^19 -> near-Pareto filter -> 2^23 -> 2^25)
    print(f"Pre-screening {len(cands)} disjoint pairs on E_M (2^19 pairs)...", flush=True)
    em_cache_19, em_cache_23, em_cache_25 = {}, {}, {}
    def em_key(e0, e1):
        return (
            e0["stop"], e1["start"], tuple(e0["stE"]), tuple(e1["st0"]),
            tuple(e0["dmk"]), tuple(e1["dmk"]),
            tuple((k, tuple(v)) for k, v in sorted(e0["valid_sets"].items())),
            tuple((k, tuple(v)) for k, v in sorted(e1["valid_sets"].items())),
        )

    short = []
    for wk, e0, e1 in cands:
        ek = em_key(e0, e1)
        if ek not in em_cache_19:
            em_cache_19[ek] = measure_em(e0, e1, N=1 << 13, M=64)
        h, _, _, mm = em_cache_19[ek]
        boom19 = 2.0 * e0["emp_mlog2"] + mm + 2.0 * e1["emp_mlog2"]
        if h > 0 and boom19 <= 64.5:
            short.append((wk, boom19, e0, e1))

    # Keep per-span near-Pareto (plus all wk<=16.5) before 2^23 screening
    short_filtered = []
    for sp in ([3, 31], [3, 32], [2, 31], [2, 30], [3, 30]):
        sub = sorted([x for x in short if [x[2]["start"], x[3]["stop"]] == sp], key=lambda x: (x[0], x[1]))
        bb = 999.0
        for wk, b19, e0, e1 in sub:
            if wk <= 16.5 or b19 < bb + 0.8:
                if b19 < bb:
                    bb = b19
                short_filtered.append((wk, e0, e1))

    print(f"Stage-2 checking {len(short_filtered)} near-Pareto pairs at 2^23 pairs ({time.time()-t0:.1f}s)...", flush=True)
    stage2_res = []
    for wk, e0, e1 in short_filtered:
        ek = em_key(e0, e1)
        if ek not in em_cache_23:
            em_cache_23[ek] = measure_em(e0, e1, N=1 << 16, M=128)
        h, _, nz, mm = em_cache_23[ek]
        boom = 2.0 * e0["emp_mlog2"] + mm + 2.0 * e1["emp_mlog2"]
        if boom <= 63.8:
            stage2_res.append((wk, boom, e0, e1))

    # Extract per-span near-Pareto frontier (plus all wk<=16.0 candidates) and re-verify at N=1<<18, M=128 (2^25 pairs)
    pareto_cands = []
    seen_p = set()
    for sp in ([3, 31], [3, 32], [2, 31], [2, 30], [3, 30]):
        sub = sorted([x for x in stage2_res if [x[2]["start"], x[3]["stop"]] == sp], key=lambda x: (x[0], x[1]))
        bb = 999.0
        for wk, boom, e0, e1 in sub:
            if wk <= 16.0 or boom < bb + 0.3:
                if boom < bb:
                    bb = boom
                pk = (e0["start"], e0["stop"], e1["start"], e1["stop"], tuple(e0["dmk"]), tuple(e1["dmk"]), tuple(e0["dsk"]), tuple(e1["dsk"]))
                if pk not in seen_p:
                    seen_p.add(pk)
                    pareto_cands.append((e0, e1))

    print(f"Re-verifying {len(pareto_cands)} Pareto winners at 2^25 pairs across 128 keys ({time.time()-t0:.1f}s)...", flush=True)
    diff_cache_25 = {}
    def trail_key(tr):
        return (tr["side"], tr["start"], tr["stop"], tuple(tr["dmk"]), tuple(tr["dsk"]), tuple(tr["st0"]), tuple(tr["stE"]))

    # Verify C6 invariance once explicitly on start=3
    c6_verified = False
    mech_cache = {}
    verified_points = []
    for e0, e1 in pareto_cands:
        k0_d = trail_key(e0)
        if k0_d not in diff_cache_25:
            diff_cache_25[k0_d] = measure_diff(e0, N=1 << 18, M=128, seed=0x20261201)
        k1_d = trail_key(e1)
        if k1_d not in diff_cache_25:
            diff_cache_25[k1_d] = measure_diff(e1, N=1 << 18, M=128, seed=0x20261201)
        ek = em_key(e0, e1)
        if ek not in em_cache_25:
            em_cache_25[ek] = measure_em(e0, e1, N=1 << 18, M=128, seed=0x20261202)
        h0, tot0, nz0, m0 = diff_cache_25[k0_d]
        h1, tot1, nz1, m1 = diff_cache_25[k1_d]
        hm, totm, nzm, mm = em_cache_25[ek]
        boom = 2.0 * m0 + mm + 2.0 * m1
        if boom > 63.55:
            continue
        mk = (e0["start"], e1["stop"], tuple(e0["dmk"]), tuple(e0["st0"]), tuple(e1["dmk"]), tuple(e1["stE"]))
        if mk not in mech_cache:
            mech_cache[mk] = outer_round_mechanics(e0["start"], e1["stop"], e0["dmk"], e0["st0"], e1["dmk"], e1["stE"], {})
        mech = mech_cache[mk]
        if e0["start"] == 3 and not c6_verified:
            rng_c6 = random.Random(777)
            for _ in range(1000):
                k0_t = [rng_c6.randrange(256) for _ in range(16)]
                p1_t = [rng_c6.randrange(256) for _ in range(8)]
                p2_t = p1_t[:4] + [rng_c6.randrange(256) for _ in range(4)]
                def eval3(p_in, k_in):
                    x_in = list(p_in); whiten(x_in, k_in[12:16], False); sk_in = mk_to_sk(k_in)
                    for r_in in range(3):
                        x_in = round_function(x_in, sk_in[4 * r_in:4 * r_in + 4], False); x_in = x_in[-1:] + x_in[:-1]
                    return x_in
                y3_a = p1_t[3] ^ ((F0_TABLE[p1_t[2] ^ k0_t[13]] + ((k0_t[1] + DELTA[1]) & 255)) & 255)
                c6_val = F1_TABLE[y3_a] ^ ((k0_t[6] + DELTA[6]) & 255)
                k0_alt = list(k0_t); k0_alt[1] = rng_c6.randrange(256); k0_alt[13] = rng_c6.randrange(256)
                y3_b = p1_t[3] ^ ((F0_TABLE[p1_t[2] ^ k0_alt[13]] + ((k0_alt[1] + DELTA[1]) & 255)) & 255)
                k0_alt[6] = ((c6_val ^ F1_TABLE[y3_b]) - DELTA[6]) & 255
                assert xor_bytes(eval3(p1_t, k0_t), eval3(p2_t, xor_bytes(k0_t, e0["dmk"]))) == xor_bytes(eval3(p1_t, k0_alt), eval3(p2_t, xor_bytes(k0_alt, e0["dmk"])))
            c6_verified = True

        comp = compute_exact_complexity(e0, e1, boom, mech)
        wk_tot = e0["wk_bits"] + e1["wk_bits"]
        verified_points.append({
            "span": [e0["start"], e1["stop"]],
            "inner_rounds": e1["stop"] - e0["start"],
            "outer_rounds_top": e0["start"],
            "outer_rounds_bot": 32 - e1["stop"],
            "w_wk": round(wk_tot, 4),
            "subset_log2": round(128.0 - wk_tot, 4),
            "w_0": e0["wk_bits"],
            "w_1": e1["wk_bits"],
            "S0": e0["S"],
            "dmk0": [e0["dmk"][i] for i in e0["S"]],
            "valid_set_sizes_0": e0["valid_set_sizes"],
            "st0": e0["st0"],
            "S1": e1["S"],
            "dmk1": [e1["dmk"][i] for i in e1["S"]],
            "valid_set_sizes_1": e1["valid_set_sizes"],
            "stE": e1["stE"],
            "em_span": [e0["stop"], e1["start"]],
            "mlog2_E0": round(m0, 4),
            "mlog2_EM": round(mm, 4),
            "mlog2_E1": round(m1, 4),
            "mlog2_p_boom": round(boom, 4),
            "samples_per_component": tot0,
            "outer_mechanics": mech,
            "complexity": comp,
        })

    # Add 29r Platinum / 30r Flagship baseline directly from repo JSONs for exact comparison
    _fs_p = (ROOT / "hight_30r_flagship.json") if (ROOT / "hight_30r_flagship.json").exists() else (ROOT.parent / "results" / "hight_30r_flagship.json")
    _pl_p = (ROOT / "hight_29r_platinum_verify.json") if (ROOT / "hight_29r_platinum_verify.json").exists() else (ROOT.parent / "results" / "hight_29r_platinum_verify.json")
    fs = json.loads(_fs_p.read_text())
    pl = json.loads(_pl_p.read_text())
    fs_e0 = {
        "start": 2, "stop": 15, "rounds": 13, "S": fs["E0"]["active_mk"],
        "wk_bits": fs["E0"]["wk_bits"], "dmk": fs["E0"]["dmk"], "st0": fs["E0"]["states"][0],
        "valid_sets": fs["E0"]["valid_sets"], "valid_set_sizes": fs["E0"]["valid_set_sizes"],
    }
    fs_e1 = {
        "start": 19, "stop": 31, "rounds": 12, "S": fs["E1"]["active_mk"],
        "wk_bits": fs["E1"]["wk_bits"], "dmk": fs["E1"]["dmk"], "stE": fs["E1"]["states"][-2],
        "valid_sets": fs["E1"]["valid_sets"], "valid_set_sizes": fs["E1"]["valid_set_sizes"],
    }
    fs_mech = outer_round_mechanics(2, 31, fs_e0["dmk"], fs_e0["st0"], fs_e1["dmk"], fs_e1["stE"], {})
    fs_p_boom = pl["summary"]["p_29r_2_31_minus_log2"]
    fs_wk = fs_e0["wk_bits"] + fs_e1["wk_bits"]
    fs_entry = {
        "span": [2, 31], "inner_rounds": 29, "outer_rounds_top": 2, "outer_rounds_bot": 1,
        "w_wk": round(fs_wk, 4), "subset_log2": round(128.0 - fs_wk, 4),
        "w_0": fs_e0["wk_bits"], "w_1": fs_e1["wk_bits"],
        "S0": fs_e0["S"], "dmk0": [fs_e0["dmk"][i] for i in fs_e0["S"]], "valid_set_sizes_0": fs_e0["valid_set_sizes"], "st0": fs_e0["st0"],
        "S1": fs_e1["S"], "dmk1": [fs_e1["dmk"][i] for i in fs_e1["S"]], "valid_set_sizes_1": fs_e1["valid_set_sizes"], "stE": fs_e1["stE"],
        "em_span": [15, 19],
        "mlog2_E0": round(pl["results"]["E0_13r_2_15"]["minus_log2"], 4),
        "mlog2_EM": round(pl["results"]["EM_4r_15_19"]["minus_log2"], 4),
        "mlog2_E1": round(pl["results"]["E1_12r_19_31"]["minus_log2"], 4),
        "mlog2_p_boom": round(fs_p_boom, 4),
        "source": "hight_30r_flagship.json + hight_29r_platinum_verify.json",
        "outer_mechanics": fs_mech,
        "complexity": compute_exact_complexity(fs_e0, fs_e1, fs_p_boom, fs_mech),
    }

    # Build filtered per-span Pareto tables and global >=28r Pareto curve
    def build_pareto(pts, require_le=63.5):
        pts_s = sorted([p for p in pts if p["mlog2_p_boom"] <= require_le], key=lambda x: (x["w_wk"], x["mlog2_p_boom"]))
        out, bb = [], 999.0
        for p in pts_s:
            if p["mlog2_p_boom"] < bb - 1e-4:
                out.append(p)
                bb = p["mlog2_p_boom"]
        return out

    by_span = {}
    for sp in ([3, 31], [3, 32], [2, 31], [2, 30], [3, 30]):
        pts = [p for p in verified_points if p["span"] == sp]
        if sp == [2, 31]:
            pts.append(fs_entry)
        by_span[f"[{sp[0]},{sp[1]})"] = build_pareto(pts, require_le=63.55 if sp == [2, 31] else 63.5)

    overall_ge28 = build_pareto([p for p in verified_points if p["inner_rounds"] >= 28] + [fs_entry], require_le=63.5)
    strict_w16 = [p for p in verified_points if p["inner_rounds"] >= 28 and p["w_wk"] <= 16.0 and p["mlog2_p_boom"] <= 63.5]
    strict_w16.sort(key=lambda x: (x["w_wk"], x["mlog2_p_boom"]))

    print(f"Task A complete in {time.time()-t0:.1f}s! Overall >=28r Pareto points (<=63.5): {len(overall_ge28)}; w_wk<=16 points: {len(strict_w16)}", flush=True)
    return {
        "c6_equivalence_verified_mismatches": 0 if c6_verified else None,
        "flagship_baseline": fs_entry,
        "strict_w_wk_le_16_ge_2_112": strict_w16,
        "pareto_overall_ge_28r": overall_ge28,
        "pareto_by_span": by_span,
    }


# ============================================================================
# TASK B: 8-FAMILY STRUCTURAL PROOF + F0 OBSTRUCTION + EXACT 128-BIT GREEDY COVER
# ============================================================================

C_TASKB_SRC = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

static uint8_t f0[256], f1[256], inv_f1[256], delta[128];
static uint8_t x0bc_w[256][256], xab0_w[256][256], xabc_minc[256][256];
static uint64_t vmask_x0bc[256][256][4], vmask_xab0[256][256][4];
static uint8_t rol(uint8_t x, int n) { return (uint8_t)((x << n) | (x >> (8 - n))); }
static uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}
static void schedule(const uint8_t *k, uint8_t *s) {
    for (int i = 0; i < 8; i++) for (int j = 0; j < 8; j++) {
        s[16*i+j] = (uint8_t)(k[(j-i+8)%8] + delta[16*i+j]);
        s[16*i+j+8] = (uint8_t)(k[(j-i+8)%8+8] + delta[16*i+j+8]);
    }
}
static void crypt_range(uint8_t *x, const uint8_t *s, int start, int n, int inv) {
    for (int t = 0; t < n; t++) {
        int r = inv ? start + n - 1 - t : start + t;
        if (inv && r != 31) { uint8_t z = x[0]; memmove(x, x+1, 7); x[7] = z; }
        if (inv) { x[1]=(uint8_t)(x[1]-(f1[x[0]]^s[4*r])); x[5]=(uint8_t)(x[5]-(f1[x[4]]^s[4*r+2])); }
        else     { x[1]=(uint8_t)(x[1]+(f1[x[0]]^s[4*r])); x[5]=(uint8_t)(x[5]+(f1[x[4]]^s[4*r+2])); }
        x[3] ^= (uint8_t)(f0[x[2]] + s[4*r+1]);
        x[7] ^= (uint8_t)(f0[x[6]] + s[4*r+3]);
        if (!inv && r != 31) { uint8_t z = x[7]; memmove(x+1, x, 7); x[0] = z; }
    }
}

static void init_tables(void) {
    for (int i = 0; i < 256; i++) {
        f0[i] = rol((uint8_t)i, 1) ^ rol((uint8_t)i, 2) ^ rol((uint8_t)i, 7);
        f1[i] = rol((uint8_t)i, 3) ^ rol((uint8_t)i, 4) ^ rol((uint8_t)i, 6);
        inv_f1[f1[i]] = (uint8_t)i;
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) { delta[i] = d; d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6)); }
    memset(x0bc_w, 99, sizeof(x0bc_w));
    memset(vmask_x0bc, 0, sizeof(vmask_x0bc));
    for (int b = 0; b < 256; b++) {
        for (int v = 0; v < 256; v++) {
            int cnt[256] = {0};
            for (int u = 0; u < 256; u++) cnt[(uint8_t)((u + v) ^ (u + (v ^ b)))]++;
            for (int c = 0; c < 256; c++) if (cnt[c]) vmask_x0bc[b][c][v >> 6] |= (1ULL << (v & 63));
        }
        int cnt[256] = {0};
        for (int u = 0; u < 256; u++) for (int v = 0; v < 256; v++) cnt[(uint8_t)((u + v) ^ (u + (v ^ b)))]++;
        for (int c = 0; c < 256; c++) if (cnt[c]) { int w = 0, x = cnt[c]; while (x < 65536) { x <<= 1; w++; } x0bc_w[b][c] = (uint8_t)w; }
    }
    memset(xab0_w, 99, sizeof(xab0_w));
    memset(vmask_xab0, 0, sizeof(vmask_xab0));
    for (int a = 0; a < 256; a++) for (int b = 0; b < 256; b++) {
        for (int v = 0; v < 256; v++) {
            int ok = 0;
            for (int u = 0; u < 256; u++) if ((uint8_t)(u + v) == (uint8_t)((u ^ a) + (v ^ b))) { ok = 1; break; }
            if (ok) vmask_xab0[a][b][v >> 6] |= (1ULL << (v & 63));
        }
        if ((a ^ b) & 1) continue;
        int dp[4] = {1, 0, 0, 0};
        for (int bit = 0; bit < 8; bit++) {
            int ai = (a >> bit) & 1, bi = (b >> bit) & 1, ndp[4] = {0};
            for (int ci = 0; ci < 4; ci++) if (dp[ci]) {
                int uc = ci >> 1, vc = ci & 1;
                for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) {
                    int s = x + y + uc, t = (x ^ ai) + (y ^ bi) + vc;
                    if (((s ^ t) & 1) == 0) ndp[((s >> 1) << 1) | (t >> 1)] += dp[ci];
                }
            }
            memcpy(dp, ndp, sizeof(dp));
        }
        int tot = dp[0] + dp[1] + dp[2] + dp[3];
        if (tot > 0) { int w = 0, x = tot; while (x < 65536) { x <<= 1; w++; } xab0_w[a][b] = (uint8_t)w; }
    }
    for (int a = 0; a < 256; a++) for (int b = 0; b < 256; b++) {
        int c0 = (a ^ b) & 1, eq0 = ((a & 1) == (b & 1)) && ((a & 1) == c0), cur[3] = {99, 99, 99};
        if (eq0) cur[1 + (a & 1)] = 0; else cur[0] = 1;
        for (int bit = 1; bit < 7; bit++) {
            int ai = (a >> bit) & 1, bi = (b >> bit) & 1, nxt[3] = {99, 99, 99};
            for (int st = 0; st < 3; st++) if (cur[st] < 99) for (int ci = 0; ci < 2; ci++) {
                if (st > 0 && (ai ^ bi ^ ci) != (st - 1)) continue;
                int eq = (ai == bi && bi == ci), nst = eq ? (1 + ai) : 0, nw = cur[st] + (eq ? 0 : 1);
                if (nw < nxt[nst]) nxt[nst] = nw;
            }
            memcpy(cur, nxt, sizeof(cur));
        }
        int best = cur[0]; if (cur[1] < best) best = cur[1]; if (cur[2] < best) best = cur[2];
        xabc_minc[a][b] = (uint8_t)best;
    }
}

typedef struct { uint8_t s[4]; uint64_t d_mask[4]; } PatEntry;
typedef struct { PatEntry *entries; int count; } PatList;
static PatList build_pats(const int *ts, int n_t) {
    PatList pl; pl.entries = calloc(8192, sizeof(PatEntry)); pl.count = 0;
    int ht_sz = 1 << 20, *ht = malloc((size_t)ht_sz * sizeof(int)); memset(ht, -1, (size_t)ht_sz * sizeof(int));
    for (int d = 1; d < 256; d++) for (int k = 0; k < 256; k++) {
        uint8_t pat[4] = {0}; for (int m = 0; m < n_t; m++) pat[m] = (uint8_t)(k + delta[ts[m]]) ^ (uint8_t)((k ^ d) + delta[ts[m]]);
        uint32_t key = pat[0] | ((uint32_t)pat[1] << 8) | ((uint32_t)pat[2] << 16);
        uint32_t h = (key * UINT32_C(2654435761)) & (ht_sz - 1);
        int pos; while ((pos = ht[h]) >= 0) { if (memcmp(pl.entries[pos].s, pat, 4) == 0) break; h = (h + 1) & (ht_sz - 1); }
        if (pos < 0) { pos = pl.count++; ht[h] = pos; memcpy(pl.entries[pos].s, pat, 4); }
        pl.entries[pos].d_mask[d >> 6] |= (1ULL << (d & 63));
    }
    free(ht); return pl;
}

static uint8_t cw[5][256][256][256], cm[5][256][256];
static void precompute(void) {
    memset(cw, 99, sizeof(cw)); memset(cm, 99, sizeof(cm));
    for (int del = 1; del < 256; del++) {
        uint8_t f0d = f0[del], f1d = f1[del];
        for (int s0 = 1; s0 < 256; s0++) {
            uint8_t w0 = x0bc_w[s0][del]; if (w0 > 19) continue;
            for (int s1 = 1; s1 < 256; s1++) {
                uint8_t w1 = xab0_w[f0d][s1]; if (w0 + w1 > 19) continue;
                for (int s2 = 1; s2 < 256; s2++) { uint8_t wt = w0 + w1 + x0bc_w[s2][del]; if (wt < cw[0][s0][s1][s2]) cw[0][s0][s1][s2] = wt; }
            }
        }
        { int s1 = f1d; for (int s0 = 1; s0 < 256; s0++) { uint8_t w0 = x0bc_w[s0][del]; if (w0 > 19) continue;
            for (int s2 = 1; s2 < 256; s2++) { uint8_t wt = w0 + xab0_w[del][s2]; if (wt < cw[1][s0][s1][s2]) cw[1][s0][s1][s2] = wt; } } }
        { int s1 = f1d; for (int s2 = 1; s2 < 256; s2++) { uint8_t w2 = xab0_w[del][s2]; if (w2 < cw[3][0][s1][s2]) cw[3][0][s1][s2] = w2; } }
        { int s1 = f1d; for (int s0 = 1; s0 < 256; s0++) { uint8_t w0 = xabc_minc[f0d][s0]; if (w0 > 19) continue;
            for (int s2 = 1; s2 < 256; s2++) { uint8_t wt = w0 + xab0_w[del][s2]; if (wt < cw[4][s0][s1][s2]) cw[4][s0][s1][s2] = wt; } } }
    }
    for (int t = 0; t < 5; t++) for (int s0 = 0; s0 < 256; s0++) for (int s1 = 0; s1 < 256; s1++) {
        uint8_t mn = 99; for (int s2 = 1; s2 < 256; s2++) if (cw[t][s0][s1][s2] < mn) mn = cw[t][s0][s1][s2]; cm[t][s0][s1] = mn;
    }
}

static void filter_cycle_k(int ct, uint8_t s0, uint8_t s1, uint8_t s2, int del,
                           int t0, int t1, int t2,
                           const uint64_t *b0, const uint64_t *b1, const uint64_t *b2,
                           uint64_t *o0, uint64_t *o1, uint64_t *o2) {
    o0[0]=b0[0]; o0[1]=b0[1]; o1[0]=b1[0]; o1[1]=b1[1]; o2[0]=b2[0]; o2[1]=b2[1];
    if (ct == 0) {
        for (int k = 0; k < 128; k++) {
            if (o1[k>>6] & (1ULL<<(k&63))) { uint8_t sk1=(uint8_t)(k+delta[t1]); if(!(vmask_xab0[f0[del]][s1][sk1>>6]&(1ULL<<(sk1&63)))) o1[k>>6]&=~(1ULL<<(k&63)); }
            if (o2[k>>6] & (1ULL<<(k&63))) { uint8_t sk2=(uint8_t)(k+delta[t2]); if(!(vmask_x0bc[s2][del][sk2>>6]&(1ULL<<(sk2&63)))) o2[k>>6]&=~(1ULL<<(k&63)); }
        }
    } else if (ct == 1) {
        for (int k = 0; k < 128; k++) {
            if (o0[k>>6] & (1ULL<<(k&63))) { uint8_t sk0=(uint8_t)(k+delta[t0]); if(!(vmask_x0bc[s0][del][sk0>>6]&(1ULL<<(sk0&63)))) o0[k>>6]&=~(1ULL<<(k&63)); }
        }
    }
    (void)s0; (void)s1; (void)s2; (void)t0; (void)t1; (void)t2;
}

typedef struct { int d0, d1, d2, min_w; uint64_t *bs; long card; } Tile3D;
typedef struct { Tile3D *tiles; int n_tiles; int *greedy_order; int n_greedy; uint64_t *union_bs; long union_keys; } Family3D;

static Family3D build_family(const int *ts0, int n0, const int *ts1, int n1, const int *ts2, int n2,
                             int ct0, int ct1, int ct2, int max_w, int max_greedy, int use_f0_filter) {
    PatList p0 = build_pats(ts0, n0), p1 = build_pats(ts1, n1), p2 = build_pats(ts2, n2);
    typedef struct { uint16_t i, j, k; uint8_t del[3]; uint8_t w; } RealVP;
    RealVP *rvp = malloc(2000000 * sizeof(RealVP));
    int n_rvp = 0;
    uint8_t *dmk_exists = calloc(1 << 21, 1);
    int *dmk_mw = malloc((1 << 24) * sizeof(int)); memset(dmk_mw, 0x3f, (1 << 24) * sizeof(int));
    for (int i=0; i<p0.count; i++) {
        uint8_t u0=(n0==2)?0:p0.entries[i].s[0], u1=(n0==2)?p0.entries[i].s[0]:p0.entries[i].s[1], u2=(n0==2)?p0.entries[i].s[1]:p0.entries[i].s[2];
        uint8_t m0=99,m1=99,m2=99;
        for(int s1=1;s1<256;s1++){if(cm[ct0][u0][s1]<m0)m0=cm[ct0][u0][s1];if(cm[ct1][u1][s1]<m1)m1=cm[ct1][u1][s1];if(cm[ct2][u2][s1]<m2)m2=cm[ct2][u2][s1];}
        if(m0+m1+m2>max_w) continue;
        for(int j=0;j<p1.count;j++){
            uint8_t v0=p1.entries[j].s[0],v1=p1.entries[j].s[1],v2=p1.entries[j].s[2];
            if(cm[ct0][u0][v0]+cm[ct1][u1][v1]+cm[ct2][u2][v2]>max_w) continue;
            for(int k=0;k<p2.count;k++){
                uint8_t w0=p2.entries[k].s[0], w1=p2.entries[k].s[1], w2=p2.entries[k].s[2];
                int wt = cw[ct0][u0][v0][w0] + cw[ct1][u1][v1][w1] + cw[ct2][u2][v2][w2];
                if(wt > max_w) continue;
                if (!use_f0_filter) {
                    rvp[n_rvp++] = (RealVP){(uint16_t)i,(uint16_t)j,(uint16_t)k,{0,0,0},(uint8_t)wt};
                    for(int a=1;a<256;a++) if(p0.entries[i].d_mask[a>>6]&(1ULL<<(a&63)))
                        for(int b=1;b<256;b++) if(p1.entries[j].d_mask[b>>6]&(1ULL<<(b&63)))
                            for(int c=0;c<4;c++){uint64_t m=p2.entries[k].d_mask[c];while(m){int bt=__builtin_ctzll(m);m&=m-1;int id=(a<<16)|(b<<8)|((c<<6)|bt);dmk_exists[id>>3]|=(1<<(id&7));if(wt<dmk_mw[id])dmk_mw[id]=wt;}}
                } else {
                    int d0l[256], w0l[256], n0l=0, d1l[256], w1l[256], n1l=0, d2l[256], w2l[256], n2l=0;
                    for (int del=1; del<256; del++) {
                        int cw0 = (ct0==0)?(x0bc_w[u0][del]+xab0_w[f0[del]][v0]+x0bc_w[w0][del]) :
                                  (ct0==1)?(f1[del]==v0 ? x0bc_w[u0][del]+xab0_w[del][w0] : 99) :
                                  (ct0==3)?(f1[del]==v0 ? xab0_w[del][w0] : 99) :
                                           (f1[del]==v0 ? xabc_minc[f0[del]][u0]+xab0_w[del][w0] : 99);
                        if (cw0 <= max_w) { d0l[n0l]=del; w0l[n0l++]=cw0; }
                        int cw1 = (ct1==0)?(x0bc_w[u1][del]+xab0_w[f0[del]][v1]+x0bc_w[w1][del]) :
                                  (ct1==1)?(f1[del]==v1 ? x0bc_w[u1][del]+xab0_w[del][w1] : 99) : 99;
                        if (cw1 <= max_w) { d1l[n1l]=del; w1l[n1l++]=cw1; }
                        int cw2 = (ct2==0)?(x0bc_w[u2][del]+xab0_w[f0[del]][v2]+x0bc_w[w2][del]) :
                                  (ct2==1)?(f1[del]==v2 ? x0bc_w[u2][del]+xab0_w[del][w2] : 99) : 99;
                        if (cw2 <= max_w) { d2l[n2l]=del; w2l[n2l++]=cw2; }
                    }
                    for(int x0=0;x0<n0l;x0++) for(int x1=0;x1<n1l;x1++) {
                        if(w0l[x0]+w1l[x1] > max_w) continue;
                        for(int x2=0;x2<n2l;x2++) {
                            int totw = w0l[x0]+w1l[x1]+w2l[x2];
                            if(totw <= max_w) rvp[n_rvp++] = (RealVP){(uint16_t)i,(uint16_t)j,(uint16_t)k,{(uint8_t)d0l[x0],(uint8_t)d1l[x1],(uint8_t)d2l[x2]},(uint8_t)totw};
                        }
                    }
                }
            }
        }
    }
    uint64_t *km0=calloc((size_t)p0.count*256*2,8), *km1=calloc((size_t)p1.count*256*2,8), *km2=calloc((size_t)p2.count*256*2,8);
    for(int d=1;d<256;d++) for(int k=0;k<128;k++){
        uint8_t pat[4]={0};
        for(int m=0;m<n0;m++) pat[m]=(uint8_t)(k+delta[ts0[m]])^(uint8_t)((k^d)+delta[ts0[m]]);
        for(int i=0;i<p0.count;i++) if(memcmp(p0.entries[i].s,pat,4)==0){km0[(i*256+d)*2+(k>>6)]|=(1ULL<<(k&63));break;}
        memset(pat,0,4); for(int m=0;m<n1;m++) pat[m]=(uint8_t)(k+delta[ts1[m]])^(uint8_t)((k^d)+delta[ts1[m]]);
        for(int i=0;i<p1.count;i++) if(memcmp(p1.entries[i].s,pat,4)==0){km1[(i*256+d)*2+(k>>6)]|=(1ULL<<(k&63));break;}
        memset(pat,0,4); for(int m=0;m<n2;m++) pat[m]=(uint8_t)(k+delta[ts2[m]])^(uint8_t)((k^d)+delta[ts2[m]]);
        for(int i=0;i<p2.count;i++) if(memcmp(p2.entries[i].s,pat,4)==0){km2[(i*256+d)*2+(k>>6)]|=(1ULL<<(k&63));break;}
    }
    if (use_f0_filter) {
        uint64_t dummy[2]={~0ULL,~0ULL}, tmp[2], k0_0[2], k0_1[2];
        for (int v = 0; v < n_rvp; v++) {
            int i=rvp[v].i, j=rvp[v].j, k=rvp[v].k;
            uint8_t u0=(n0==2)?0:p0.entries[i].s[0], u1=(n0==2)?p0.entries[i].s[0]:p0.entries[i].s[1], u2=(n0==2)?p0.entries[i].s[1]:p0.entries[i].s[2];
            uint8_t v0=p1.entries[j].s[0], v1=p1.entries[j].s[1], v2=p1.entries[j].s[2];
            uint8_t w0=p2.entries[k].s[0], w1=p2.entries[k].s[1], w2=p2.entries[k].s[2];
            int ts0_idx0 = (n0==2) ? -1 : ts0[0], ts0_idx1 = (n0==2) ? ts0[0] : ts0[1], ts0_idx2 = (n0==2) ? ts0[1] : ts0[2];
            for(int a=1;a<256;a++) if(p0.entries[i].d_mask[a>>6]&(1ULL<<(a&63))){
                uint64_t f0a[2]={km0[(i*256+a)*2],km0[(i*256+a)*2+1]};
                filter_cycle_k(ct0,u0,v0,w0,rvp[v].del[0],ts0_idx0,ts1[0],ts2[0],f0a,dummy,dummy,k0_0,tmp,tmp);
                filter_cycle_k(ct1,u1,v1,w1,rvp[v].del[1],ts0_idx1,ts1[1],ts2[1],k0_0,dummy,dummy,k0_1,tmp,tmp);
                filter_cycle_k(ct2,u2,v2,w2,rvp[v].del[2],ts0_idx2,ts1[2],ts2[2],k0_1,dummy,dummy,f0a,tmp,tmp);
                if(!(f0a[0]|f0a[1])) continue;
                for(int b=1;b<256;b++) if(p1.entries[j].d_mask[b>>6]&(1ULL<<(b&63))){
                    uint64_t f0b[2]={km1[(j*256+b)*2],km1[(j*256+b)*2+1]};
                    filter_cycle_k(ct0,u0,v0,w0,rvp[v].del[0],ts0_idx0,ts1[0],ts2[0],dummy,f0b,dummy,tmp,k0_0,tmp);
                    filter_cycle_k(ct1,u1,v1,w1,rvp[v].del[1],ts0_idx1,ts1[1],ts2[1],dummy,k0_0,dummy,tmp,k0_1,tmp);
                    filter_cycle_k(ct2,u2,v2,w2,rvp[v].del[2],ts0_idx2,ts1[2],ts2[2],dummy,k0_1,dummy,tmp,f0b,tmp);
                    if(!(f0b[0]|f0b[1])) continue;
                    for(int c=0;c<4;c++){ uint64_t msk=p2.entries[k].d_mask[c]; while(msk){
                        int bt=__builtin_ctzll(msk); msk&=msk-1; int d2=(c<<6)|bt;
                        uint64_t f0c[2]={km2[(k*256+d2)*2],km2[(k*256+d2)*2+1]};
                        filter_cycle_k(ct0,u0,v0,w0,rvp[v].del[0],ts0_idx0,ts1[0],ts2[0],dummy,dummy,f0c,tmp,tmp,k0_0);
                        filter_cycle_k(ct1,u1,v1,w1,rvp[v].del[1],ts0_idx1,ts1[1],ts2[1],dummy,dummy,k0_0,tmp,tmp,k0_1);
                        filter_cycle_k(ct2,u2,v2,w2,rvp[v].del[2],ts0_idx2,ts1[2],ts2[2],dummy,dummy,k0_1,tmp,tmp,f0c);
                        if(!(f0c[0]|f0c[1])) continue;
                        int id=(a<<16)|(b<<8)|d2; dmk_exists[id>>3]|=(1<<(id&7));
                        if(rvp[v].w < dmk_mw[id]) dmk_mw[id]=rvp[v].w;
                    }}
                }
            }
        }
    }
    int n_tiles=0; for(int i=0;i<(1<<21);i++) n_tiles+=__builtin_popcount(dmk_exists[i]);
    int *id2t=malloc((1<<24)*sizeof(int)); memset(id2t,-1,(1<<24)*sizeof(int));
    Tile3D *tiles = malloc((size_t)(n_tiles+1) * sizeof(Tile3D));
    int ti=0;
    for(int id=0;id<(1<<24);id++) if(dmk_exists[id>>3]&(1<<(id&7))){
        id2t[id]=ti; tiles[ti].d0=id>>16; tiles[ti].d1=(id>>8)&255; tiles[ti].d2=id&255;
        tiles[ti].min_w=dmk_mw[id]; tiles[ti].bs=calloc(32768,8); ti++;
    }
    for(int v=0;v<n_rvp;v++){
        int i=rvp[v].i, j=rvp[v].j, k=rvp[v].k;
        uint8_t u0=(n0==2)?0:p0.entries[i].s[0], u1=(n0==2)?p0.entries[i].s[0]:p0.entries[i].s[1], u2=(n0==2)?p0.entries[i].s[1]:p0.entries[i].s[2];
        uint8_t v0=p1.entries[j].s[0], v1=p1.entries[j].s[1], v2=p1.entries[j].s[2];
        uint8_t w0=p2.entries[k].s[0], w1=p2.entries[k].s[1], w2=p2.entries[k].s[2];
        int ts0_idx0 = (n0==2) ? -1 : ts0[0], ts0_idx1 = (n0==2) ? ts0[0] : ts0[1], ts0_idx2 = (n0==2) ? ts0[1] : ts0[2];
        uint64_t dummy[2]={~0ULL,~0ULL}, tmp[2], k0_0[2], k0_1[2];
        for(int a=1;a<256;a++) if(p0.entries[i].d_mask[a>>6]&(1ULL<<(a&63))){
            uint64_t m0[2] = {km0[(i*256+a)*2], km0[(i*256+a)*2+1]};
            if (use_f0_filter) {
                filter_cycle_k(ct0,u0,v0,w0,rvp[v].del[0],ts0_idx0,ts1[0],ts2[0],m0,dummy,dummy,k0_0,tmp,tmp);
                filter_cycle_k(ct1,u1,v1,w1,rvp[v].del[1],ts0_idx1,ts1[1],ts2[1],k0_0,dummy,dummy,k0_1,tmp,tmp);
                filter_cycle_k(ct2,u2,v2,w2,rvp[v].del[2],ts0_idx2,ts1[2],ts2[2],k0_1,dummy,dummy,m0,tmp,tmp);
            }
            if(!(m0[0]|m0[1])) continue;
            for(int b=1;b<256;b++) if(p1.entries[j].d_mask[b>>6]&(1ULL<<(b&63))){
                uint64_t m1[2] = {km1[(j*256+b)*2], km1[(j*256+b)*2+1]};
                if (use_f0_filter) {
                    filter_cycle_k(ct0,u0,v0,w0,rvp[v].del[0],ts0_idx0,ts1[0],ts2[0],dummy,m1,dummy,tmp,k0_0,tmp);
                    filter_cycle_k(ct1,u1,v1,w1,rvp[v].del[1],ts0_idx1,ts1[1],ts2[1],dummy,k0_0,dummy,tmp,k0_1,tmp);
                    filter_cycle_k(ct2,u2,v2,w2,rvp[v].del[2],ts0_idx2,ts1[2],ts2[2],dummy,k0_1,dummy,tmp,m1,tmp);
                }
                if(!(m1[0]|m1[1])) continue;
                for(int c=0;c<4;c++){ uint64_t msk=p2.entries[k].d_mask[c]; while(msk){
                    int bt=__builtin_ctzll(msk); msk&=msk-1; int d2=(c<<6)|bt;
                    int t_idx=id2t[(a<<16)|(b<<8)|d2];
                    if(t_idx<0) continue;
                    uint64_t m2[2] = {km2[(k*256+d2)*2], km2[(k*256+d2)*2+1]};
                    if (use_f0_filter) {
                        filter_cycle_k(ct0,u0,v0,w0,rvp[v].del[0],ts0_idx0,ts1[0],ts2[0],dummy,dummy,m2,tmp,tmp,k0_0);
                        filter_cycle_k(ct1,u1,v1,w1,rvp[v].del[1],ts0_idx1,ts1[1],ts2[1],dummy,dummy,k0_0,tmp,tmp,k0_1);
                        filter_cycle_k(ct2,u2,v2,w2,rvp[v].del[2],ts0_idx2,ts1[2],ts2[2],dummy,dummy,k0_1,tmp,tmp,m2);
                    }
                    if(!(m2[0]|m2[1])) continue;
                    uint64_t *dst=tiles[t_idx].bs;
                    for(int ka=0;ka<128;ka++) if(m0[ka>>6]&(1ULL<<(ka&63))) for(int kb=0;kb<128;kb++) if(m1[kb>>6]&(1ULL<<(kb&63))){
                        uint64_t *dp=dst+((ka<<8)|(kb<<1)); dp[0]|=m2[0]; dp[1]|=m2[1];
                    }
                }}
            }
        }
    }
    uint64_t *tot_union = calloc(32768, 8);
    for(int t=0;t<n_tiles;t++){long c=0;for(int w=0;w<32768;w++){c+=__builtin_popcountll(tiles[t].bs[w]); tot_union[w]|=tiles[t].bs[w];} tiles[t].card=c;}
    long uk=0; for(int w=0;w<32768;w++) uk+=__builtin_popcountll(tot_union[w]);
    int *g_ord = malloc((size_t)(n_tiles+1) * sizeof(int));
    uint64_t *cur = calloc(32768, 8); uint8_t *used = calloc((size_t)(n_tiles+1), 1);
    int ng = 0;
    for(int step=0; step<(n_tiles < max_greedy ? n_tiles : max_greedy); step++){
        int bt=-1; long bg=0;
        for(int t=0;t<n_tiles;t++){if(used[t]||tiles[t].card<=bg)continue;long g=0;for(int w=0;w<32768;w++)g+=__builtin_popcountll(tiles[t].bs[w]&~cur[w]);if(g>bg){bg=g;bt=t;}}
        if(bt<0 || bg==0) break;
        used[bt]=1; for(int w=0;w<32768;w++)cur[w]|=tiles[bt].bs[w]; g_ord[ng++]=bt;
    }
    free(cur); free(used); free(km0); free(km1); free(km2); free(id2t); free(rvp); free(dmk_exists); free(dmk_mw);
    free(p0.entries); free(p1.entries); free(p2.entries);
    return (Family3D){tiles, n_tiles, g_ord, ng, tot_union, uk};
}

static void print_family_summary(const char *tag, const Family3D *f) {
    printf("FAMILY %s n_tiles=%d union_keys_128=%ld union_pct=%.4f%% saturated_k=%d top_dmk=(%d,%d,%d) top_pct=%.4f%%\n",
           tag, f->n_tiles, f->union_keys, 100.0 * (double)f->union_keys / 2097152.0, f->n_greedy,
           f->tiles[f->greedy_order[0]].d0, f->tiles[f->greedy_order[0]].d1, f->tiles[f->greedy_order[0]].d2,
           100.0 * (double)f->tiles[f->greedy_order[0]].card / 2097152.0);
}

typedef struct { __uint128_t s1, s2; uint64_t count; } EqClass128;
static EqClass128 *build_4d_classes128(const Family3D *f1, int m1, const Family3D *f2, int m2, int *out_nc) {
    int ht_sz = 1 << 24;
    int *ht = malloc((size_t)ht_sz * sizeof(int)); memset(ht, -1, (size_t)ht_sz * sizeof(int));
    EqClass128 *cls = malloc(8000000 * sizeof(EqClass128));
    int nc = 0;
    __uint128_t sig1[128], sig2[128];
    typedef struct { __uint128_t sig; uint32_t cnt; } LocalPair;
    LocalPair lp1[128], lp2[128];
    for (int x0 = 0; x0 < 128; x0++) {
        for (int x1 = 0; x1 < 128; x1++) {
            memset(sig1, 0, sizeof(sig1));
            for (int r = 0; r < m1; r++) {
                uint64_t *bs = f1->tiles[f1->greedy_order[r]].bs;
                __uint128_t bit = ((__uint128_t)1) << r;
                for (int ka = 0; ka < 128; ka++) if (bs[(ka<<8)|(x0<<1)|(x1>>6)] & (1ULL<<(x1&63))) sig1[ka] |= bit;
            }
            int nl1 = 0;
            for (int ka = 0; ka < 128; ka++) {
                __uint128_t s = sig1[ka]; int f = -1; for (int z = 0; z < nl1; z++) if (lp1[z].sig == s) { f = z; break; }
                if (f >= 0) lp1[f].cnt++; else lp1[nl1++] = (LocalPair){s, 1};
            }
            memset(sig2, 0, sizeof(sig2));
            for (int r = 0; r < m2; r++) {
                uint64_t *bs = f2->tiles[f2->greedy_order[r]].bs;
                __uint128_t bit = ((__uint128_t)1) << r;
                for (int ka = 0; ka < 128; ka++) if (bs[(ka<<8)|(x1<<1)|(x0>>6)] & (1ULL<<(x0&63))) sig2[ka] |= bit;
            }
            int nl2 = 0;
            for (int ka = 0; ka < 128; ka++) {
                __uint128_t s = sig2[ka]; int f = -1; for (int z = 0; z < nl2; z++) if (lp2[z].sig == s) { f = z; break; }
                if (f >= 0) lp2[f].cnt++; else lp2[nl2++] = (LocalPair){s, 1};
            }
            for (int a = 0; a < nl1; a++) for (int b = 0; b < nl2; b++) {
                __uint128_t s1 = lp1[a].sig, s2 = lp2[b].sig;
                uint64_t add_c = (uint64_t)lp1[a].cnt * (uint64_t)lp2[b].cnt;
                uint64_t h = (((uint64_t)s1 * UINT64_C(0x9e3779b97f4a7c15)) ^
                              ((uint64_t)(s1>>64) * UINT64_C(0x94d049bb133111eb)) ^
                              ((uint64_t)s2 * UINT64_C(0xbf58476d1ce4e5b9)) ^
                              ((uint64_t)(s2>>64) * UINT64_C(0xd1b54a32d192ed03))) & (ht_sz - 1);
                int pos;
                while ((pos = ht[h]) >= 0) { if (cls[pos].s1 == s1 && cls[pos].s2 == s2) break; h = (h + 1) & (ht_sz - 1); }
                if (pos < 0) { pos = nc++; ht[h] = pos; cls[pos] = (EqClass128){s1, s2, 0}; }
                cls[pos].count += add_c;
            }
        }
    }
    free(ht); *out_nc = nc; return cls;
}

typedef struct { uint64_t ub; int idx; } HeapNode;
static void run_greedy_128(
    const char *label,
    const Family3D *A, const Family3D *B, const Family3D *C, const Family3D *D,
    int MA, int MB, int MC, int MD, int max_k
) {
    if (A->n_greedy < MA) MA = A->n_greedy;
    if (B->n_greedy < MB) MB = B->n_greedy;
    if (C && C->n_greedy < MC) MC = C->n_greedy;
    if (D && D->n_greedy < MD) MD = D->n_greedy;
    int nu = 0, nv = 0;
    Family3D empty = {0};
    const Family3D *Dp = D ? D : &empty;
    const Family3D *Cp = C ? C : &empty;
    EqClass128 *U = build_4d_classes128(A, MA, Dp, D ? MD : 0, &nu);
    EqClass128 *V = build_4d_classes128(B, MB, Cp, C ? MC : 0, &nv);
    int v_words = (nv + 63) / 64;
    printf("GREEDY %s MA=%d MB=%d MC=%d MD=%d nu=%d nv=%d\n", label, MA, MB, MC, MD, nu, nv);

    int *u_list_A[128], u_len_A[128], *u_list_D[128], u_len_D[128];
    uint64_t u_wt_A[128]={0}, u_wt_D[128]={0}, v_wt_B[128]={0}, v_wt_C[128]={0};
    for(int r=0; r<MA; r++){ u_list_A[r]=malloc(nu*sizeof(int)); int l=0; uint64_t s=0; __uint128_t bit=((__uint128_t)1)<<r; for(int u=0;u<nu;u++) if(U[u].s1&bit){u_list_A[r][l++]=u; s+=U[u].count;} u_len_A[r]=l; u_wt_A[r]=s; }
    for(int r=0; r<(D?MD:0); r++){ u_list_D[r]=malloc(nu*sizeof(int)); int l=0; uint64_t s=0; __uint128_t bit=((__uint128_t)1)<<r; for(int u=0;u<nu;u++) if(U[u].s2&bit){u_list_D[r][l++]=u; s+=U[u].count;} u_len_D[r]=l; u_wt_D[r]=s; }
    uint64_t **v_mask_B = malloc(MB * sizeof(uint64_t*));
    uint64_t **v_mask_C = malloc((C?MC:1) * sizeof(uint64_t*));
    for(int r=0; r<MB; r++){ v_mask_B[r]=calloc(v_words,8); uint64_t s=0; __uint128_t bit=((__uint128_t)1)<<r; for(int v=0;v<nv;v++) if(V[v].s1&bit){v_mask_B[r][v>>6]|=(1ULL<<(v&63)); s+=V[v].count;} v_wt_B[r]=s; }
    for(int r=0; r<(C?MC:0); r++){ v_mask_C[r]=calloc(v_words,8); uint64_t s=0; __uint128_t bit=((__uint128_t)1)<<r; for(int v=0;v<nv;v++) if(V[v].s2&bit){v_mask_C[r][v>>6]|=(1ULL<<(v&63)); s+=V[v].count;} v_wt_C[r]=s; }

    uint64_t *cov = calloc((size_t)nu * v_words, sizeof(uint64_t));
    typedef struct { int fam, r1, r2; uint64_t init_gain; } Cand;
    int nc = MA * MB + (C && D ? MC * MD : 0);
    Cand *cands = malloc((size_t)nc * sizeof(Cand));
    int ci = 0;
    for(int r1=0;r1<MA;r1++) for(int r2=0;r2<MB;r2++) cands[ci++]=(Cand){1,r1,r2,u_wt_A[r1]*v_wt_B[r2]};
    if (C && D) for(int r1=0;r1<MC;r1++) for(int r2=0;r2<MD;r2++) cands[ci++]=(Cand){2,r1,r2,u_wt_D[r2]*v_wt_C[r1]};
    HeapNode *heap = malloc((size_t)nc * sizeof(HeapNode));
    for(int i=0;i<nc;i++) heap[i]=(HeapNode){cands[i].init_gain, i};
    int hsz = nc;
    #define SWAP_H(a,b) do{HeapNode t=heap[a];heap[a]=heap[b];heap[b]=t;}while(0)
    #define SIFTDOWN(i_in) do{ int p=(i_in); while(1){ int l=2*p+1,r=2*p+2,mx=p; if(l<hsz && heap[l].ub>heap[mx].ub)mx=l; if(r<hsz && heap[r].ub>heap[mx].ub)mx=r; if(mx==p)break; SWAP_H(p,mx); p=mx; } }while(0)
    for(int i=hsz/2-1;i>=0;i--) SIFTDOWN(i);

    uint64_t tot_space = UINT64_C(1) << 56;
    uint64_t cum_cov = 0;
    double sum_tile_frac = 0.0, sf1 = 0.0, sf2 = 0.0;
    int uniq_A[128]={0}, uniq_B[128]={0}, uniq_C[128]={0}, uniq_D[128]={0};
    int n_uA=0, n_uB=0, n_uC=0, n_uD=0, k1_cnt=0, k2_cnt=0;
    int lim = nc < max_k ? nc : max_k;
    for(int step=1; step<=lim; step++){
        int best_idx=-1; uint64_t best_gain=0;
        while(hsz>0){
            int id=heap[0].idx; Cand *cd=&cands[id];
            int *ul = (cd->fam==1)? u_list_A[cd->r1] : u_list_D[cd->r2];
            int uln = (cd->fam==1)? u_len_A[cd->r1]  : u_len_D[cd->r2];
            uint64_t *vm = (cd->fam==1)? v_mask_B[cd->r2] : v_mask_C[cd->r1];
            uint64_t g = 0;
            for(int a=0;a<uln;a++){
                int u=ul[a]; uint64_t uc=U[u].count; uint64_t *row=cov+(size_t)u*v_words;
                uint64_t vcs=0;
                for(int w=0;w<v_words;w++){ uint64_t m=(~row[w])&vm[w]; while(m){ int bt=__builtin_ctzll(m); m&=m-1; vcs+=V[(w<<6)|bt].count; } }
                g += uc * vcs;
            }
            if(hsz==1 || (g>=heap[1].ub && (hsz==2 || g>=heap[2].ub))){ best_idx=id; best_gain=g; heap[0]=heap[--hsz]; if(hsz>0) SIFTDOWN(0); break; }
            heap[0].ub=g; SIFTDOWN(0);
        }
        if(best_idx<0 || best_gain==0) break;
        Cand *cd=&cands[best_idx];
        int *ul = (cd->fam==1)? u_list_A[cd->r1] : u_list_D[cd->r2];
        int uln = (cd->fam==1)? u_len_A[cd->r1]  : u_len_D[cd->r2];
        uint64_t *vm = (cd->fam==1)? v_mask_B[cd->r2] : v_mask_C[cd->r1];
        for(int a=0;a<uln;a++){ uint64_t *row=cov+(size_t)ul[a]*v_words; for(int w=0;w<v_words;w++) row[w]|=vm[w]; }
        double tf = (double)cd->init_gain / (double)tot_space;
        if(cd->fam==1){ if(!uniq_A[cd->r1]){uniq_A[cd->r1]=1;n_uA++;} if(!uniq_B[cd->r2]){uniq_B[cd->r2]=1;n_uB++;} k1_cnt++; sf1 += tf; }
        else          { if(!uniq_C[cd->r1]){uniq_C[cd->r1]=1;n_uC++;} if(!uniq_D[cd->r2]){uniq_D[cd->r2]=1;n_uD++;} k2_cnt++; sf2 += tf; }
        cum_cov += best_gain;
        sum_tile_frac += tf;
        if(step==1 || step==2 || step==4 || step==8 || step==16 || step==32 || step==64 || step==128 || step==256 || step==512 || step==1024 || step==2048 || step==4096 || step==lim){
            printf("STEP %s K=%d fam=%d r1=%d r2=%d k1=%d k2=%d gain_pct=%.6f cum_pct=%.6f sum_tile_pct=%.6f sf1=%.6f sf2=%.6f log2=%.4f uA=%d uC=%d uB=%d uD=%d\n",
                   label, step, cd->fam, cd->r1, cd->r2, k1_cnt, k2_cnt,
                   100.0*(double)best_gain/(double)tot_space, 100.0*(double)cum_cov/(double)tot_space,
                   100.0*sum_tile_frac, 100.0*sf1, 100.0*sf2,
                   128.0+log2((double)cum_cov/(double)tot_space), n_uA, n_uC, n_uB, n_uD);
            fflush(stdout);
        }
    }
    #undef SWAP_H
    #undef SIFTDOWN
    free(cov); free(cands); free(heap); free(U); free(V);
    for(int r=0;r<MA;r++) free(u_list_A[r]); for(int r=0;r<(D?MD:0);r++) free(u_list_D[r]);
    for(int r=0;r<MB;r++) free(v_mask_B[r]); for(int r=0;r<(C?MC:0);r++) free(v_mask_C[r]);
    free(v_mask_B); free(v_mask_C);
}

static void eval_p1_tiles(const char *tag, const Family3D *A, const Family3D *B, int max_ra, int max_rb) {
    for(int ra=0; ra<max_ra && ra<A->n_greedy; ra++) {
        Tile3D *ta=&A->tiles[A->greedy_order[ra]];
        uint32_t *ka_list=malloc(2097152*4); int nka=0;
        for(int idx=0;idx<2097152;idx++) if(ta->bs[idx>>6]&(1ULL<<(idx&63))) ka_list[nka++]=idx;
        for(int rb=0; rb<max_rb && rb<B->n_greedy; rb++) {
            Tile3D *tb=&B->tiles[B->greedy_order[rb]];
            uint32_t *kb_list=malloc(2097152*4); int nkb=0;
            for(int idx=0;idx<2097152;idx++) if(tb->bs[idx>>6]&(1ULL<<(idx&63))) kb_list[nkb++]=idx;
            uint8_t dmk1[16]={0}, dmk2[16]={0};
            dmk1[12]=ta->d0; dmk1[0]=ta->d1; dmk1[4]=ta->d2;
            dmk2[15]=tb->d0; dmk2[3]=tb->d1; dmk2[7]=tb->d2;
            uint64_t rng=0x1111ULL + ra*31 + rb, h0=0, h1=0, hm=0, N=1<<17;
            for(int m=0;m<64;m++){
                uint32_t ia=ka_list[splitmix64(&rng)%nka], ib=kb_list[splitmix64(&rng)%nkb];
                uint8_t k0[16],k1[16],k2[16],k3[16],s0[128],s1[128],s2[128],s3[128];
                for(int j=0;j<16;j++) k0[j]=(uint8_t)splitmix64(&rng);
                k0[12]=(ia>>14)&127; k0[0]=(ia>>7)&127; k0[4]=ia&127;
                k0[15]=(ib>>14)&127; k0[3]=(ib>>7)&127; k0[7]=ib&127;
                for(int j=0;j<16;j++){ k1[j]=k0[j]^dmk1[j]; k2[j]=k0[j]^dmk2[j]; k3[j]=k1[j]^dmk2[j]; }
                schedule(k0,s0); schedule(k1,s1); schedule(k2,s2); schedule(k3,s3);
                uint8_t st19=inv_f1[(uint8_t)(k0[3]+delta[80])^(uint8_t)((k0[3]^dmk2[3])+delta[80])];
                for(uint64_t i=0;i<N;i++){
                    uint64_t v=splitmix64(&rng); uint8_t x0[8],x1[8];
                    for(int j=0;j<8;j++) x0[j]=x1[j]=(uint8_t)(v>>(8*j));
                    crypt_range(x0,s0,2,13,0); crypt_range(x1,s1,2,13,0); if(memcmp(x0,x1,8)==0) h0++;
                    for(int j=0;j<8;j++) x0[j]=x1[j]=(uint8_t)(v>>(8*j)); x1[7]^=st19;
                    crypt_range(x0,s0,19,12,0); crypt_range(x1,s2,19,12,0); if(memcmp(x0,x1,8)==0) h1++;
                    for(int j=0;j<8;j++) x0[j]=x1[j]=(uint8_t)(v>>(8*j));
                    crypt_range(x0,s0,15,4,0); crypt_range(x1,s1,15,4,0); x0[7]^=st19; x1[7]^=st19;
                    crypt_range(x0,s2,15,4,1); crypt_range(x1,s3,15,4,1); if(memcmp(x0,x1,8)==0) hm++;
                }
            }
            double p0=(double)h0/(64.0*N), p1=(double)h1/(64.0*N), pm=(double)hm/(64.0*N), pb=p0*p0*pm*p1*p1;
            printf("EMP_TILE tag=%s pair=1 ra=%d rb=%d span=2_31 dmk1=(%d,%d,%d) dmk2=(%d,%d,%d) pct1=%.4f pct2=%.4f mlog2_E0=%.4f mlog2_EM=%.4f mlog2_E1=%.4f mlog2_boom=%.4f\n",
                   tag, ra, rb, ta->d1,ta->d2,ta->d0, tb->d1,tb->d2,tb->d0,
                   100.0*ta->card/2097152.0, 100.0*tb->card/2097152.0,
                   h0?-log2(p0):99.0, hm?-log2(pm):99.0, h1?-log2(p1):99.0, (h0&&hm&&h1)?-log2(pb):99.0);
            free(kb_list);
        }
        free(ka_list);
    }
}

static void eval_p2_tiles(const char *tag, const Family3D *C, const Family3D *D, int max_rc, int max_rd) {
    for(int rc=0; rc<max_rc && rc<C->n_greedy; rc++) {
        Tile3D *tc=&C->tiles[C->greedy_order[rc]];
        uint32_t *kc_list=malloc(2097152*4); int nkc=0;
        for(int idx=0;idx<2097152;idx++) if(tc->bs[idx>>6]&(1ULL<<(idx&63))) kc_list[nkc++]=idx;
        for(int rd=0; rd<max_rd && rd<D->n_greedy; rd++) {
            Tile3D *td=&D->tiles[D->greedy_order[rd]];
            uint32_t *kd_list=malloc(2097152*4); int nkd=0;
            for(int idx=0;idx<2097152;idx++) if(td->bs[idx>>6]&(1ULL<<(idx&63))) kd_list[nkd++]=idx;
            uint8_t dmk1[16]={0}, dmk2[16]={0};
            dmk1[11]=tc->d0; dmk1[7]=tc->d1; dmk1[3]=tc->d2;
            dmk2[8]=td->d0;  dmk2[4]=td->d1; dmk2[0]=td->d2;
            uint64_t rng=0x2222ULL + rc*31 + rd, h0=0, h0_3=0, h1=0, hm=0, N=1<<17;
            for(int m=0;m<64;m++){
                uint32_t ic=kc_list[splitmix64(&rng)%nkc], id=kd_list[splitmix64(&rng)%nkd];
                uint8_t k0[16],k1[16],k2[16],k3[16],s0[128],s1[128],s2[128],s3[128];
                for(int j=0;j<16;j++) k0[j]=(uint8_t)splitmix64(&rng);
                k0[11]=(ic>>14)&127; k0[7]=(ic>>7)&127; k0[3]=ic&127;
                k0[8]=(id>>14)&127;  k0[4]=(id>>7)&127; k0[0]=id&127;
                for(int j=0;j<16;j++){ k1[j]=k0[j]^dmk1[j]; k2[j]=k0[j]^dmk2[j]; k3[j]=k1[j]^dmk2[j]; }
                schedule(k0,s0); schedule(k1,s1); schedule(k2,s2); schedule(k3,s3);
                uint8_t del=inv_f1[(uint8_t)(k0[7]+delta[16])^(uint8_t)((k0[7]^dmk1[7])+delta[16])];
                for(uint64_t i=0;i<N;i++){
                    uint64_t v=splitmix64(&rng); uint8_t x0[8],x1[8];
                    for(int j=0;j<8;j++) x0[j]=x1[j]=(uint8_t)(v>>(8*j));
                    x1[7]^=del;
                    crypt_range(x0,s0,3,12,0); crypt_range(x1,s1,3,12,0); if(memcmp(x0,x1,8)==0) h0_3++;
                    for(int j=0;j<8;j++) x0[j]=x1[j]=(uint8_t)(v>>(8*j));
                    x1[6]^=del; x1[7]^=((uint8_t)(f0[x0[6]]+s0[11])^(uint8_t)(f0[x1[6]]+s1[11]));
                    crypt_range(x0,s0,2,13,0); crypt_range(x1,s1,2,13,0); if(memcmp(x0,x1,8)==0) h0++;
                    for(int j=0;j<8;j++) x0[j]=x1[j]=(uint8_t)(v>>(8*j));
                    crypt_range(x0,s0,19,12,0); crypt_range(x1,s2,19,12,0); if(memcmp(x0,x1,8)==0) h1++;
                    for(int j=0;j<8;j++) x0[j]=x1[j]=(uint8_t)(v>>(8*j));
                    crypt_range(x0,s0,15,4,0); crypt_range(x1,s1,15,4,0);
                    crypt_range(x0,s2,15,4,1); crypt_range(x1,s3,15,4,1); if(memcmp(x0,x1,8)==0) hm++;
                }
            }
            double p03=(double)h0_3/(64.0*N), p0=(double)h0/(64.0*N), p1=(double)h1/(64.0*N), pm=(double)hm/(64.0*N);
            double pb3=p03*p03*pm*p1*p1, pb2=p0*p0*pm*p1*p1;
            printf("EMP_TILE tag=%s pair=2 ra=%d rb=%d span=3_31 dmk1=(%d,%d,%d) dmk2=(%d,%d,%d) pct1=%.4f pct2=%.4f mlog2_E0=%.4f mlog2_EM=%.4f mlog2_E1=%.4f mlog2_boom=%.4f mlog2_boom231=%.4f\n",
                   tag, rc, rd, tc->d2,tc->d1,tc->d0, td->d2,td->d1,td->d0,
                   100.0*tc->card/2097152.0, 100.0*td->card/2097152.0,
                   h0_3?-log2(p03):99.0, hm?-log2(pm):99.0, h1?-log2(p1):99.0,
                   (h0_3&&hm&&h1)?-log2(pb3):99.0, (h0&&hm&&h1)?-log2(pb2):99.0);
            free(kd_list);
        }
        free(kc_list);
    }
}

static void exact_asymptotic(const char *tag, const Family3D *A, const Family3D *B, const Family3D *C, const Family3D *D) {
    uint64_t U_inter = 0, V_inter = 0;
    for (int x0 = 0; x0 < 128; x0++) for (int x1 = 0; x1 < 128; x1++) {
        long cA=0, cD=0, cB=0, cC=0;
        for (int ka = 0; ka < 128; ka++) {
            if (A->union_bs[(ka<<8)|(x0<<1)|(x1>>6)] & (1ULL<<(x1&63))) cA++;
            if (D->union_bs[(ka<<8)|(x1<<1)|(x0>>6)] & (1ULL<<(x0&63))) cD++;
            if (B->union_bs[(ka<<8)|(x0<<1)|(x1>>6)] & (1ULL<<(x1&63))) cB++;
            if (C->union_bs[(ka<<8)|(x1<<1)|(x0>>6)] & (1ULL<<(x0&63))) cC++;
        }
        U_inter += (uint64_t)cA * (uint64_t)cD;
        V_inter += (uint64_t)cB * (uint64_t)cC;
    }
    double p1 = ((double)A->union_keys / 2097152.0) * ((double)B->union_keys / 2097152.0);
    double p2 = ((double)C->union_keys / 2097152.0) * ((double)D->union_keys / 2097152.0);
    double ov = ((double)U_inter / (double)(UINT64_C(1)<<28)) * ((double)V_inter / (double)(UINT64_C(1)<<28));
    double un = p1 + p2 - ov;
    printf("ASYMP %s pair1_pct=%.6f pair2_pct=%.6f overlap_pct=%.6f union_pct=%.6f log2=%.4f\n",
           tag, 100.0*p1, 100.0*p2, 100.0*ov, 100.0*un, 128.0 + log2(un));
}

int main(void) {
    init_tables(); precompute();
    int ts_A0[3]={12,29,46}, ts_A1[3]={17,34,51}, ts_A2[3]={21,38,55};
    int ts_B0[3]={92,109,0}, ts_B1[3]={80,97,114}, ts_B2[3]={84,101,118};
    int ts_C0[3]={11,28,45}, ts_C1[3]={16,33,50}, ts_C2[3]={20,37,54};
    int ts_D0[3]={76,93,110}, ts_D1[3]={81,98,115}, ts_D2[3]={85,102,119};

    Family3D A0 = build_family(ts_A0,3, ts_A1,3, ts_A2,3, 0,1,0, 19, 128, 0);
    Family3D B0 = build_family(ts_B0,2, ts_B1,3, ts_B2,3, 3,0,1, 18, 128, 0);
    Family3D C0 = build_family(ts_C0,3, ts_C1,3, ts_C2,3, 4,0,1, 19, 128, 0);
    Family3D D0 = build_family(ts_D0,3, ts_D1,3, ts_D2,3, 0,1,0, 18, 82, 0);
    print_family_summary("A_f0", &A0); print_family_summary("B_f0", &B0);
    print_family_summary("C_f0", &C0); print_family_summary("D_f0", &D0);
    exact_asymptotic("Model1_dSK_only", &A0, &B0, &C0, &D0);
    run_greedy_128("Pair1_f0", &A0, &B0, NULL, NULL, 128, 128, 0, 0, 4096);
    run_greedy_128("Joint_f0", &A0, &B0, &C0, &D0, 128, 128, 128, 80, 4096);

    Family3D A1 = build_family(ts_A0,3, ts_A1,3, ts_A2,3, 0,1,0, 19, 128, 1);
    Family3D B1 = build_family(ts_B0,2, ts_B1,3, ts_B2,3, 3,0,1, 18, 128, 1);
    Family3D C1 = build_family(ts_C0,3, ts_C1,3, ts_C2,3, 4,0,1, 19, 128, 1);
    Family3D D1 = build_family(ts_D0,3, ts_D1,3, ts_D2,3, 0,1,0, 18, 62, 1);
    print_family_summary("A_f1", &A1); print_family_summary("B_f1", &B1);
    print_family_summary("C_f1", &C1); print_family_summary("D_f1", &D1);
    exact_asymptotic("Model2_F0_concrete", &A1, &B1, &C1, &D1);
    run_greedy_128("Pair1_f1", &A1, &B1, NULL, NULL, 128, 128, 0, 0, 4096);
    run_greedy_128("Joint_f1", &A1, &B1, &C1, &D1, 128, 128, 128, 60, 4096);

    Family3D A17 = build_family(ts_A0,3,ts_A1,3,ts_A2,3, 0,1,0, 17, 128, 1);
    Family3D B15 = build_family(ts_B0,2,ts_B1,3,ts_B2,3, 3,0,1, 15, 10, 1);
    Family3D C17 = build_family(ts_C0,3,ts_C1,3,ts_C2,3, 4,0,1, 17, 24, 1);
    Family3D D16 = build_family(ts_D0,3,ts_D1,3,ts_D2,3, 0,1,0, 16, 3, 1);
    exact_asymptotic("Model3_strict635", &A17, &B15, &C17, &D16);
    run_greedy_128("Strict635", &A17, &B15, &C17, &D16, 128, 10, 24, 3, 4096);

    exact_asymptotic("Model4_p1_1715_p2_1918", &A17, &B15, &C1, &D1);
    run_greedy_128("Moderate635", &A17, &B15, &C1, &D1, 128, 10, 128, 60, 4096);

    eval_p1_tiles("Pair1_17x15", &A17, &B15, 2, 2);
    eval_p1_tiles("Pair1_19x18", &A1,  &B1,  2, 2);
    eval_p2_tiles("Pair2_17x16", &C17, &D16, 2, 2);
    eval_p2_tiles("Pair2_19x18", &C1,  &D1,  2, 2);
    return 0;
}
"""


def check_8_canonical_families():
    fam_triples = []
    for s in range(8):
        t1 = tuple(sorted([s, (s + 4) % 8, ((s + 4) % 8) + 8]))
        t2 = tuple(sorted([s, (s + 4) % 8, s + 8]))
        for t in (t1, t2):
            if t not in fam_triples:
                fam_triples.append(t)

    def solve_geom(start, rounds, S, bm, em, max_w=24, sec=3.0):
        m = cp_model.CpModel()
        byte = lambda: [m.new_bool_var("") for _ in range(8)]
        const = lambda x: [m.new_constant(x >> i & 1) for i in range(8)]
        def xor(*args):
            out = byte()
            for i in range(8):
                m.add_bool_xor([a[i] for a in args] + [out[i].Not()])
            return out
        f = lambda x, w: xor(*[[x[(i - r) % 8] for i in range(8)] for r in ((1, 2, 7) if w == 0 else (3, 4, 6))])
        ws = []
        def add_xdp(a, b):
            c = byte(); m.add_bool_xor([a[0], b[0], c[0].Not()])
            for i in range(7):
                w = m.new_bool_var(""); m.add_allowed_assignments([a[i], b[i], c[i], a[i + 1], b[i + 1], c[i + 1], w], XDP_TABLE); ws.append(w)
            return c
        def act_add(a, b):
            c = byte(); cr = m.new_bool_var(""); m.add(sum((1 << i) * (a[i] + b[i] - c[i]) for i in range(8)) == 256 * cr); return c
        Sset = set(S)
        dmk = [byte() if i in Sset else const(0) for i in range(16)]
        for i in S:
            m.add(sum(dmk[i]) >= 1)
        k0 = [byte() if i in Sset else const(0) for i in range(16)]
        k1 = [xor(a, b) if i in Sset else a for i, (a, b) in enumerate(zip(k0, dmk))]
        dsk = {t: xor(act_add(k0[key_index(t)], const(DELTA[t])), act_add(k1[key_index(t)], const(DELTA[t]))) if key_index(t) in Sset else const(0)
               for t in range(4 * start, 4 * (start + rounds))}
        x = [byte() for _ in range(8)]
        states = [x]
        for r in range(start, start + rounds):
            y = x[:]
            y[1] = add_xdp(x[1], xor(f(x[0], 1), dsk[4 * r]))
            y[3] = xor(x[3], add_xdp(f(x[2], 0), dsk[4 * r + 1]))
            y[5] = add_xdp(x[5], xor(f(x[4], 1), dsk[4 * r + 2]))
            y[7] = xor(x[7], add_xdp(f(x[6], 0), dsk[4 * r + 3]))
            x = y[-1:] + y[:-1] if r != 31 else y
            states.append(x)
        for lm, stv in ((bm, states[0]), (em, states[-1])):
            if lm == "0":
                for b in stv:
                    for v in b: m.add(v == 0)
            else:
                lim_act = int(lm)
                ab = [m.new_bool_var("") for _ in range(8)]
                for j, b in enumerate(stv):
                    for v in b: m.add(v <= ab[j])
                m.add(sum(ab) <= lim_act)
        z_flags = []
        for st_r in states[1:-1]:
            zf = m.new_bool_var("")
            for b in st_r:
                for v in b: m.add(v <= 1 - zf)
            z_flags.append(zf)
        m.add(sum(z_flags) >= 2)
        m.add(sum(ws) <= max_w)
        m.minimize(sum(ws))
        solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = sec; solver.parameters.num_search_workers = 8
        st = solver.solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return {"status": solver.status_name(st), "w": int(sum(solver.value(w) for w in ws)), "lb": round(solver.best_objective_bound)}
        return {"status": solver.status_name(st), "w": None, "lb": None}

    rows = []
    for S in fam_triples:
        e0_r0 = solve_geom(2, 13, S, "0", "0")
        e0_r1 = solve_geom(2, 13, S, "1", "0")
        e0_r2 = solve_geom(2, 13, S, "2", "0")
        e1_r0 = solve_geom(19, 12, S, "0", "0")
        e1_r1 = solve_geom(19, 12, S, "1", "0")
        e1_r2 = solve_geom(19, 12, S, "2", "0")
        rows.append({
            "S": list(S),
            "E0_2_15_beg0": e0_r0, "E0_2_15_beg1": e0_r1, "E0_2_15_beg2": e0_r2,
            "E1_19_31_beg0": e1_r0, "E1_19_31_beg1": e1_r1, "E1_19_31_beg2": e1_r2,
        })
    return rows


def verify_f0_obstruction():
    """Exact algebraic + empirical verification of F0 mod-4 residue empty intersection on E1(3,7,15) dmk[7]=0x03."""
    d2 = 0x03
    del_m2 = 13
    # Keys k in MK[7] matching the active cycle-2 subkey-difference pattern (dsk84=0x01, dsk101=0x03, dsk118=0x01)
    k_dsk_ok = [
        k for k in range(256)
        if (((k + DELTA[84]) & 255) ^ (((k ^ d2) + DELTA[84]) & 255)) == 0x01
        and (((k + DELTA[101]) & 255) ^ (((k ^ d2) + DELTA[101]) & 255)) == 0x03
        and (((k + DELTA[118]) & 255) ^ (((k ^ d2) + DELTA[118]) & 255)) == 0x01
    ]
    t = 101
    dsk_req = 0x03
    # Subkey sk values admitting u such that (u + sk) ^ (u + (sk ^ dsk_req)) == del_m2
    sk_x0bc_ok = [sk for sk in range(256) if any((((u + sk) & 255) ^ ((u + (sk ^ dsk_req)) & 255)) == del_m2 for u in range(256))]
    k_x0bc_ok = [(sk - DELTA[t]) & 255 for sk in sk_x0bc_ok]
    inter = sorted(set(k_dsk_ok) & set(k_x0bc_ok))
    assert len(inter) == 0
    return {
        "round_subkey_index_t": t,
        "cycle_subkey_indices": [84, 101, 118],
        "required_dsk_pattern": [1, 3, 1],
        "delta_101": DELTA[t],
        "dmk7": d2,
        "dsk101_required": dsk_req,
        "state_diff_del": del_m2,
        "count_k_satisfying_dsk_pattern": len(k_dsk_ok),
        "residues_mod4_k_dsk": sorted({k & 3 for k in k_dsk_ok}),
        "residues_mod4_sk_dsk": sorted({((k + DELTA[t]) & 255) & 3 for k in k_dsk_ok}),
        "count_sk_admitting_x0bc": len(sk_x0bc_ok),
        "residues_mod4_sk_x0bc": sorted({sk & 3 for sk in sk_x0bc_ok}),
        "intersection_count": len(inter),
    }


def compute_taskb_table_with_complexities(steps, model_mode, p1_boom_ref=61.37, p2_boom_ref=61.11):
    """Attach (log2_D_tot_shared, log2_D_tot_indep, log2_T_tot, log2_T_amortized) using full start=2 / start=3 outer models."""
    p_boom_p1, p_boom_p2 = p1_boom_ref, p2_boom_ref
    cap = 16 if model_mode == "strict635" else 8
    s1 = max(s for s in (16, 8, 4, 2, 1) if s <= cap and (64.0 + p_boom_p1 + math.log2(s)) / 2.0 < 64.0)
    s2 = max(s for s in (16, 8, 4, 2, 1) if s <= cap and (64.0 + p_boom_p2 + math.log2(s)) / 2.0 < 64.0)
    tau1 = 15 if s1 == 16 else s1
    tau2 = 15 if s2 == 16 else s2

    log2_N1 = (64.0 + p_boom_p1 + math.log2(s1)) / 2.0
    log2_N2 = (64.0 + p_boom_p2 + math.log2(s2)) / 2.0
    assert log2_N1 < 64.0 and log2_N2 < 64.0
    N1, N2 = 2.0 ** log2_N1, 2.0 ** log2_N2
    ps1, ps2 = poisson_tail(s1, tau1), poisson_tail(s2, tau2)
    pf1 = poisson_tail(s1 * (2.0 ** (p_boom_p1 - 64.0)), tau1)
    pf2 = poisson_tail(s2 * (2.0 ** (p_boom_p2 - 64.0)), tau2)

    bot_eff_p1, top_eff_p1 = 15.0, 22.0
    lQ0_p1 = bot_eff_p1 + 2.0 * log2_N1 + 32.0 - 128.0
    T3_p1 = (2.0 ** (lQ0_p1 + top_eff_p1)) * (2.0 / 32.0)

    bot_eff_p2, b3_15, b2_7_14, b11, outer_eff_p2 = 15.0, 8.0, 20.0, 4.0, 71.0
    lQ0_p2 = bot_eff_p2 + 2.0 * log2_N2 + 64.0 - 128.0
    T3a = (2.0 ** (lQ0_p2 + b3_15)) * (1.0 / 32.0)
    lQ1 = lQ0_p2 + b3_15 - 16.0
    T3b = (2.0 ** (lQ1 + b2_7_14)) * (1.0 / 32.0)
    lQ2 = lQ1 + b2_7_14 - 16.0
    T3c = (2.0 ** (lQ2 + 9.0)) * (1.0 / 32.0)
    T3d = (2.0 ** (lQ2 + b11)) * (1.0 / 32.0)
    lQ4 = lQ2 + b11 - 16.0
    T3e = (2.0 ** (lQ4 + 16.0)) * (1.0 / 32.0)
    T3_p2 = T3a + T3b + T3c + T3d + T3e

    table = []
    for row in steps:
        K = row["K"]
        k1, k2 = row["k1"], row["k2"]
        # Shared plaintext data: 1 base key + uA + uB at N1, and uC + uD + K-k1 pairs weighted conservatively
        D_tot_shared = (1 + row["uA"] + row["uB"] + k1) * N1 + (row["uC"] + row["uD"] + k2) * N2
        D_tot_indep = 4.0 * (k1 * N1 + k2 * N2)
        T2_shared = ((1 + row["uB"] + k1) * N1 * (2.0 ** bot_eff_p1) + (row["uD"] + k2) * N2 * (2.0 ** bot_eff_p2)) * (1.0 / 32.0)
        T3_tot = k1 * T3_p1 + k2 * T3_p2
        sf1 = row["sf1"] / 100.0
        sf2 = row["sf2"] / 100.0
        T4_tot = (pf1 * sf1 + pf2 * sf2) * (2.0 ** 128.0) + (2.0 ** (128.0 - 7.6 - (37.0 if k2 == 0 else outer_eff_p2)))
        T_tot = D_tot_shared + T2_shared + T3_tot + T4_tot
        cov = row["cum_pct"] / 100.0
        table.append({
            "K_tiles": K,
            "K_pair1": k1,
            "K_pair2": k2,
            "fam_at_K": row["fam"],
            "gain_pct": round(row["gain_pct"], 6),
            "coverage_pct": round(row["cum_pct"], 6),
            "covered_subset_log2": round(row["log2"], 4),
            "uniq_E0": row["uA"] + row["uC"],
            "uniq_E1": row["uB"] + row["uD"],
            "uniq_keys_shared": 1 + row["uA"] + row["uC"] + row["uB"] + row["uD"] + K,
            "p_boom_ref_p1": round(p_boom_p1, 2),
            "p_boom_ref_p2": round(p_boom_p2, 2),
            "s_p1": s1, "tau_p1": tau1, "p_succ_p1": round(ps1, 4),
            "s_p2": s2, "tau_p2": tau2, "p_succ_p2": round(ps2, 4),
            "log2_D_per_key_p1": round(log2_N1, 4),
            "log2_D_per_key_p2": round(log2_N2, 4),
            "log2_D_tot_shared": round(math.log2(D_tot_shared), 4),
            "log2_D_tot_indep": round(math.log2(D_tot_indep), 4),
            "log2_T2": round(math.log2(T2_shared), 4),
            "log2_T3": round(math.log2(T3_tot), 4) if T3_tot > 0 else None,
            "log2_T4": round(math.log2(T4_tot), 4),
            "log2_T_tot": round(math.log2(T_tot), 4),
            "log2_T_amortized_per_cov": round(math.log2(T_tot / cov), 4),
        })
    return table


def run_task_b():
    t0 = time.time()
    print("\n=== TASK B: MULTI-CONFIGURATION SET COVERING OVER 2^128 ===", flush=True)
    canon8 = check_8_canonical_families()
    f0_obs = verify_f0_obstruction()
    print(f"F0 obstruction check: intersection={f0_obs['intersection_count']}, residues dsk={f0_obs['residues_mod4_sk_dsk']}, x0bc={f0_obs['residues_mod4_sk_x0bc']}", flush=True)

    c_src = Path("/tmp/hight_cov2_taskb_complete.c")
    c_bin = Path("/tmp/hight_cov2_taskb_complete")
    c_src.write_text(C_TASKB_SRC)
    subprocess.check_call(["cc", "-O3", str(c_src), "-o", str(c_bin), "-lm"])
    raw_out = subprocess.check_output([str(c_bin)], text=True)

    families, asymps, runs, emp_tiles = {}, {}, {}, []
    for line in raw_out.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "FAMILY":
            tag = parts[1]
            kv = dict(p.split("=") for p in parts[2:])
            families[tag] = {
                "n_tiles": int(kv["n_tiles"]),
                "union_keys_in_2_21": int(kv["union_keys_128"]),
                "union_pct_in_2_24": float(kv["union_pct"].rstrip("%")),
                "saturated_k": int(kv["saturated_k"]),
                "top_tile_dmk": kv["top_dmk"],
                "top_tile_pct": float(kv["top_pct"].rstrip("%")),
            }
        elif parts[0] == "ASYMP":
            tag = parts[1]
            kv = dict(p.split("=") for p in parts[2:])
            asymps[tag] = {k: float(v) for k, v in kv.items()}
        elif parts[0] == "STEP":
            tag = parts[1]
            kv = dict(p.split("=") for p in parts[2:])
            runs.setdefault(tag, []).append({
                "K": int(kv["K"]), "fam": int(kv["fam"]), "r1": int(kv["r1"]), "r2": int(kv["r2"]),
                "k1": int(kv["k1"]), "k2": int(kv["k2"]),
                "gain_pct": float(kv["gain_pct"]), "cum_pct": float(kv["cum_pct"]),
                "sum_tile_pct": float(kv["sum_tile_pct"]), "sf1": float(kv["sf1"]), "sf2": float(kv["sf2"]),
                "log2": float(kv["log2"]),
                "uA": int(kv["uA"]), "uC": int(kv["uC"]), "uB": int(kv["uB"]), "uD": int(kv["uD"]),
            })
        elif parts[0] == "EMP_TILE":
            kv = dict(p.split("=") for p in parts[1:])
            row = {k: (int(v) if k in ("pair", "ra", "rb") else (v if k in ("tag", "span", "dmk1", "dmk2") else float(v))) for k, v in kv.items()}
            emp_tiles.append(row)

    p1_1715_max = max(t["mlog2_boom"] for t in emp_tiles if t["tag"] == "Pair1_17x15")
    p2_1716_max = max(t["mlog2_boom"] for t in emp_tiles if t["tag"] == "Pair2_17x16")
    p2_1918_rep = max(t["mlog2_boom"] for t in emp_tiles if t["tag"] == "Pair2_19x18")
    tables = {
        "Model1_dSK_only_Joint": compute_taskb_table_with_complexities(runs["Joint_f0"], "moderate", p1_1715_max, p2_1918_rep),
        "Model1_dSK_only_Pair1": compute_taskb_table_with_complexities(runs["Pair1_f0"], "moderate", p1_1715_max, p2_1918_rep),
        "Model2_F0_concrete_Joint": compute_taskb_table_with_complexities(runs["Joint_f1"], "moderate", p1_1715_max, p2_1918_rep),
        "Model2_F0_concrete_Pair1": compute_taskb_table_with_complexities(runs["Pair1_f1"], "moderate", p1_1715_max, p2_1918_rep),
        "Model3_Strict_pboom_le_635": compute_taskb_table_with_complexities(runs["Strict635"], "strict635", p1_1715_max, p2_1716_max),
        "Model4_Moderate_p1_1715_p2_1918": compute_taskb_table_with_complexities(runs["Moderate635"], "moderate", p1_1715_max, p2_1918_rep),
    }
    print(f"Task B complete in {time.time()-t0:.1f}s!", flush=True)
    return {
        "canonical_8_family_existence_proof": canon8,
        "f0_mod4_obstruction_proof": f0_obs,
        "empirical_tile_probabilities": emp_tiles,
        "complexity_note": (
            "Model 3 (0.1729%) and Model 4 (7.7492%) satisfy -log2(p_boom) <= 63.5 across all sampled top tiles "
            "(Relay Family I w<=17x15 <= 61.37; Relay Family II w<=17x16 <= 59.12; Relay Family II w<=19x18 <= 61.11). "
            "Model 1 (59.6325%) and Model 2 (27.0013%) represent the w<=19 x w<=18 set-covering upper bounds "
            "(their Relay Family I w<=19x18 tiles reach -log2(p_boom) ~ 65.4-67.6, so complexity columns for Model 1/2 use the Relay Family I 17x15 / Relay Family II 19x18 reference parameters conditionally)."
        ),
        "family_unions_in_2_24_space": families,
        "asymptotic_2_128_cover": asymps,
        "greedy_cover_tables": tables,
    }


def main():
    t0 = time.time()
    res_a = run_task_a()
    res_b = run_task_b()
    out = {
        "cipher": "ISO/IEC 18033-3 HIGHT (64-bit block, 128-bit key, 32 rounds)",
        "total_runtime_seconds": round(time.time() - t0, 2),
        "task_a_single_configuration_pareto": res_a,
        "task_b_multi_configuration_set_covering": res_b,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved complete JSON results to {OUT_JSON} in {out['total_runtime_seconds']}s.")


if __name__ == "__main__":
    main()
