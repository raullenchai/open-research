/* C11 multi-threaded HIGHT Path-1 relay-boomerang verification engine.
 * All byte arrays use ascending index order: X0..X7, MK0..MK15.
 * Thread-count invariant SplitMix64 sampling over arbitrary per-byte weak-key sets.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <limits.h>

static uint8_t f0[256], f1[256], delta[128];
static pthread_once_t once = PTHREAD_ONCE_INIT;

static uint8_t rol(uint8_t x, int n) {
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

static void crypt_range(uint8_t *x, const uint8_t *s, int start, int n, int inv) {
    for (int t = 0; t < n; t++) {
        int r = inv ? start + n - 1 - t : start + t;
        uint8_t z;
        if (inv && r != 31) {
            z = x[0];
            memmove(x, x + 1, 7);
            x[7] = z;
        }
        if (inv) {
            x[1] = (uint8_t)(x[1] - (f1[x[0]] ^ s[4 * r]));
            x[5] = (uint8_t)(x[5] - (f1[x[4]] ^ s[4 * r + 2]));
        } else {
            x[1] = (uint8_t)(x[1] + (f1[x[0]] ^ s[4 * r]));
            x[5] = (uint8_t)(x[5] + (f1[x[4]] ^ s[4 * r + 2]));
        }
        x[3] ^= (uint8_t)(f0[x[2]] + s[4 * r + 1]);
        x[7] ^= (uint8_t)(f0[x[6]] + s[4 * r + 3]);
        if (!inv && r != 31) {
            z = x[7];
            memmove(x + 1, x, 7);
            x[0] = z;
        }
    }
}

static void whiten(uint8_t *x, const uint8_t *wk, int inv) {
    int sign = inv ? -1 : 1;
    x[0] = (uint8_t)(x[0] + sign * wk[0]);
    x[2] ^= wk[1];
    x[4] = (uint8_t)(x[4] + sign * wk[2]);
    x[6] ^= wk[3];
}

int hight_round_range(const uint8_t *in, const uint8_t *key, int start, int n, int inv, uint8_t *out) {
    if (!in || !key || !out || start < 0 || n < 0 || n > 32 || start > 32 - n || (inv != 0 && inv != 1)) return -1;
    pthread_once(&once, init_tables);
    uint8_t s[128];
    schedule(key, s);
    memmove(out, in, 8);
    crypt_range(out, s, start, n, inv);
    return 0;
}

int hight_full(const uint8_t *in, const uint8_t *key, int inv, uint8_t *out) {
    if (!in || !key || !out || (inv != 0 && inv != 1)) return -1;
    pthread_once(&once, init_tables);
    uint8_t s[128];
    schedule(key, s);
    memmove(out, in, 8);
    whiten(out, inv ? key : key + 12, inv);
    crypt_range(out, s, 0, 32, inv);
    whiten(out, inv ? key + 12 : key, inv);
    return 0;
}

static uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static void u64_to_bytes(uint64_t v, uint8_t *x) {
    for (int j = 0; j < 8; j++) x[j] = (uint8_t)(v >> (8 * j));
}

static uint64_t bytes_to_u64(const uint8_t *x) {
    uint64_t v = 0;
    for (int j = 0; j < 8; j++) v |= (uint64_t)x[j] << (8 * j);
    return v;
}

typedef struct {
    uint8_t k[16];
    uint8_t p1[8], p2[8], p3[8], p4[8];
    uint8_t c1[8], c2[8], c3[8], c4[8];
} QuartetWitness;

typedef struct {
    int mode; /* 0=diff, 1=bct/boomerang */
    int start, n, with_whitening;
    int id, threads;
    uint64_t N, M, seed;
    const uint8_t *dp, *dk1, *db, *dk2;
    const uint16_t *wk_counts; /* length 16; 0 or 256 = unconstrained */
    const uint8_t *wk_vals;    /* 16 * 256 */
    uint64_t *out;
    QuartetWitness *wbuf;
    int max_w;
    int *wcount;
    pthread_mutex_t *wlock;
} WkJob;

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

static void *wk_worker(void *arg) {
    WkJob *a = (WkJob *)arg;
    uint64_t dp = bytes_to_u64(a->dp);
    uint64_t db = bytes_to_u64(a->db);

    for (uint64_t m = (uint64_t)a->id; m < a->M; m += (uint64_t)a->threads) {
        uint64_t ks = a->seed ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t k[4][16], s[4][128];
        sample_wk_key(&ks, a->wk_counts, a->wk_vals, k[0]);
        for (int j = 0; j < 16; j++) {
            k[1][j] = k[0][j] ^ a->dk1[j];
            if (a->mode == 1) {
                k[2][j] = k[0][j] ^ a->dk2[j];
                k[3][j] = k[1][j] ^ a->dk2[j];
            }
        }
        int nkeys = (a->mode == 1) ? 4 : 2;
        for (int j = 0; j < nkeys; j++) schedule(k[j], s[j]);

        uint64_t ds = ks ^ UINT64_C(0x94d049bb133111eb);
        uint64_t hits = 0;
        for (uint64_t i = 0; i < a->N; i++) {
            uint8_t x1[8], x2[8], p1[8], p2[8];
            uint64_t p = splitmix64(&ds);
            u64_to_bytes(p, p1);
            u64_to_bytes(p ^ dp, p2);
            memcpy(x1, p1, 8);
            memcpy(x2, p2, 8);

            if (a->with_whitening) {
                whiten(x1, k[0] + 12, 0);
                whiten(x2, k[1] + 12, 0);
            }
            crypt_range(x1, s[0], a->start, a->n, 0);
            crypt_range(x2, s[1], a->start, a->n, 0);
            if (a->with_whitening) {
                whiten(x1, k[0], 0);
                whiten(x2, k[1], 0);
            }

            if (a->mode == 0) {
                hits += ((bytes_to_u64(x1) ^ bytes_to_u64(x2)) == db);
            } else {
                uint8_t c1[8], c2[8], c3[8], c4[8];
                memcpy(c1, x1, 8);
                memcpy(c2, x2, 8);
                for (int j = 0; j < 8; j++) {
                    c3[j] = c1[j] ^ a->db[j];
                    c4[j] = c2[j] ^ a->db[j];
                }
                uint8_t y3[8], y4[8];
                memcpy(y3, c3, 8);
                memcpy(y4, c4, 8);
                if (a->with_whitening) {
                    whiten(y3, k[2], 1);
                    whiten(y4, k[3], 1);
                }
                crypt_range(y3, s[2], a->start, a->n, 1);
                crypt_range(y4, s[3], a->start, a->n, 1);
                if (a->with_whitening) {
                    whiten(y3, k[2] + 12, 1);
                    whiten(y4, k[3] + 12, 1);
                }
                if ((bytes_to_u64(y3) ^ bytes_to_u64(y4)) == dp) {
                    hits++;
                    if (a->wbuf && a->wcount && a->wlock && a->max_w > 0) {
                        pthread_mutex_lock(a->wlock);
                        if (*(a->wcount) < a->max_w) {
                            QuartetWitness *w = &a->wbuf[(*(a->wcount))++];
                            memcpy(w->k, k[0], 16);
                            memcpy(w->p1, p1, 8);
                            memcpy(w->p2, p2, 8);
                            memcpy(w->p3, y3, 8);
                            memcpy(w->p4, y4, 8);
                            memcpy(w->c1, c1, 8);
                            memcpy(w->c2, c2, 8);
                            memcpy(w->c3, c3, 8);
                            memcpy(w->c4, c4, 8);
                        }
                        pthread_mutex_unlock(a->wlock);
                    }
                }
            }
        }
        a->out[m] = hits;
    }
    return NULL;
}

static int run_wk(int mode, int start, int n, int with_whitening,
                  const uint8_t *dp, const uint8_t *dk1, const uint8_t *db, const uint8_t *dk2,
                  const uint16_t *wk_counts, const uint8_t *wk_vals,
                  uint64_t N, uint64_t M, int threads, uint64_t seed, uint64_t *out,
                  QuartetWitness *wbuf, int max_w, int *wcount) {
    if (start < 0 || n < 0 || n > 32 || start > 32 - n || !dp || !dk1 || !db || !out || !N || !M || threads < 1 || threads > 256)
        return -1;
    if (mode == 1 && !dk2) return -1;
    if (with_whitening && !(start == 0 && n == 32)) {
        /* whitening allowed on reduced sandwiches too if explicitly requested, matches hight_32r_boomerang_attack.py */
    }
    pthread_once(&once, init_tables);
    if (M < (uint64_t)threads) threads = (int)M;
    pthread_t *ts = calloc((size_t)threads, sizeof(*ts));
    WkJob *jobs = calloc((size_t)threads, sizeof(*jobs));
    if (!ts || !jobs) {
        free(ts);
        free(jobs);
        return -2;
    }
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    if (wcount) *wcount = 0;
    int made = 0, rc = 0;
    for (int t = 0; t < threads; t++) {
        jobs[t] = (WkJob){mode, start, n, with_whitening, t, threads, N, M, seed, dp, dk1, db, dk2, wk_counts, wk_vals, out, wbuf, max_w, wcount, &lock};
        if (pthread_create(&ts[t], NULL, wk_worker, &jobs[t])) {
            rc = -2;
            break;
        }
        made++;
    }
    for (int t = 0; t < made; t++) {
        if (pthread_join(ts[t], NULL)) rc = -2;
    }
    free(ts);
    free(jobs);
    return rc;
}

int hight_path1_diff_wk(int start, int n, const uint8_t *dp, const uint8_t *dk1, const uint8_t *db,
                        const uint16_t *wk_counts, const uint8_t *wk_vals,
                        uint64_t N, uint64_t M, int threads, uint64_t seed, uint64_t *out) {
    return run_wk(0, start, n, 0, dp, dk1, db, NULL, wk_counts, wk_vals, N, M, threads, seed, out, NULL, 0, NULL);
}

int hight_path1_boomerang_wk(int start, int n, int with_whitening,
                             const uint8_t *dp, const uint8_t *dk1, const uint8_t *db, const uint8_t *dk2,
                             const uint16_t *wk_counts, const uint8_t *wk_vals,
                             uint64_t N, uint64_t M, int threads, uint64_t seed, uint64_t *out,
                             QuartetWitness *wbuf, int max_w, int *wcount) {
    return run_wk(1, start, n, with_whitening, dp, dk1, db, dk2, wk_counts, wk_vals, N, M, threads, seed, out, wbuf, max_w, wcount);
}
