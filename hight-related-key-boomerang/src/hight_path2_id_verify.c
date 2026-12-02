/* Multi-threaded C11 verification engine for ISO/IEC 18033-3 HIGHT Path 2 (WK-RK-ID).
 *
 * Internal arrays use ascending index order: state[0..7] = X0..X7, mk[0..15] = MK0..MK15.
 * Public KISA test vectors (printed order X7..X0, MK15..MK0) are reversed on input/output.
 * Weak-key F0-linearization enforces SK[t] in {0x00, 0x80}, i.e., (MK[ki(t)] + DELTA[t]) & 0x7f == 0,
 * uniformly preserving the MSB and all non-linearized key bits.
 */
#include <inttypes.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static uint8_t F0[256], F1[256], DELTA[128];
static pthread_once_t tables_once = PTHREAD_ONCE_INIT;

static inline uint8_t rol8(uint8_t x, int n) {
    return (uint8_t)((x << n) | (x >> (8 - n)));
}

static int key_index(int t) {
    int i = t / 16;
    int j = t % 16;
    return ((j % 8 - i + 8) % 8) + (j >= 8 ? 8 : 0);
}

static void init_tables(void) {
    for (int i = 0; i < 256; i++) {
        F0[i] = rol8((uint8_t)i, 1) ^ rol8((uint8_t)i, 2) ^ rol8((uint8_t)i, 7);
        F1[i] = rol8((uint8_t)i, 3) ^ rol8((uint8_t)i, 4) ^ rol8((uint8_t)i, 6);
    }
    uint8_t d = 0x5a;
    for (int i = 0; i < 128; i++) {
        DELTA[i] = d;
        d = (uint8_t)((d >> 1) | (((d ^ (d >> 3)) & 1) << 6));
    }
}

static void key_schedule(const uint8_t mk[16], uint8_t sk[128]) {
    for (int i = 0; i < 8; i++) {
        for (int j = 0; j < 8; j++) {
            sk[16 * i + j] = (uint8_t)(mk[(j - i + 8) % 8] + DELTA[16 * i + j]);
            sk[16 * i + j + 8] = (uint8_t)(mk[(j - i + 8) % 8 + 8] + DELTA[16 * i + j + 8]);
        }
    }
}

static void round_range(uint8_t x[8], const uint8_t sk[128], int start, int count, int inv) {
    for (int step = 0; step < count; step++) {
        int r = inv ? (start + count - 1 - step) : (start + step);
        if (inv && r != 31) {
            uint8_t z = x[0];
            memmove(x, x + 1, 7);
            x[7] = z;
        }
        if (inv) {
            x[1] = (uint8_t)(x[1] - (F1[x[0]] ^ sk[4 * r]));
            x[5] = (uint8_t)(x[5] - (F1[x[4]] ^ sk[4 * r + 2]));
        } else {
            x[1] = (uint8_t)(x[1] + (F1[x[0]] ^ sk[4 * r]));
            x[5] = (uint8_t)(x[5] + (F1[x[4]] ^ sk[4 * r + 2]));
        }
        x[3] ^= (uint8_t)(F0[x[2]] + sk[4 * r + 1]);
        x[7] ^= (uint8_t)(F0[x[6]] + sk[4 * r + 3]);
        if (!inv && r != 31) {
            uint8_t z = x[7];
            memmove(x + 1, x, 7);
            x[0] = z;
        }
    }
}

static void full_encrypt(const uint8_t pt_idx[8], const uint8_t mk[16], uint8_t ct_idx[8]) {
    uint8_t sk[128];
    key_schedule(mk, sk);
    memcpy(ct_idx, pt_idx, 8);
    ct_idx[0] = (uint8_t)(ct_idx[0] + mk[12]);
    ct_idx[2] ^= mk[13];
    ct_idx[4] = (uint8_t)(ct_idx[4] + mk[14]);
    ct_idx[6] ^= mk[15];
    round_range(ct_idx, sk, 0, 32, 0);
    ct_idx[0] = (uint8_t)(ct_idx[0] + mk[0]);
    ct_idx[2] ^= mk[1];
    ct_idx[4] = (uint8_t)(ct_idx[4] + mk[2]);
    ct_idx[6] ^= mk[3];
}

static void full_decrypt(const uint8_t ct_idx[8], const uint8_t mk[16], uint8_t pt_idx[8]) {
    uint8_t sk[128];
    key_schedule(mk, sk);
    memcpy(pt_idx, ct_idx, 8);
    pt_idx[0] = (uint8_t)(pt_idx[0] - mk[0]);
    pt_idx[2] ^= mk[1];
    pt_idx[4] = (uint8_t)(pt_idx[4] - mk[2]);
    pt_idx[6] ^= mk[3];
    round_range(pt_idx, sk, 0, 32, 1);
    pt_idx[0] = (uint8_t)(pt_idx[0] - mk[12]);
    pt_idx[2] ^= mk[13];
    pt_idx[4] = (uint8_t)(pt_idx[4] - mk[14]);
    pt_idx[6] ^= mk[15];
}

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static int hex_nibble(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

static void parse_rev_hex(const char *hex, uint8_t *out, int nbytes) {
    for (int i = 0; i < nbytes; i++) {
        int hi = hex_nibble(hex[2 * i]);
        int lo = hex_nibble(hex[2 * i + 1]);
        if (hi < 0 || lo < 0) { fprintf(stderr, "invalid hex\n"); exit(2); }
        out[nbytes - 1 - i] = (uint8_t)((hi << 4) | lo);
    }
}

static int run_self_test(void) {
    pthread_once(&tables_once, init_tables);
    const char *kats[3][3] = {
        {"00112233445566778899aabbccddeeff", "0000000000000000", "00f418aed94f03f2"},
        {"ffeeddccbbaa99887766554433221100", "0011223344556677", "23ce9f72e543e6d8"},
        {"8905d40a3794f3e9f17917088f4fe388", "62c57e32180d6dd7", "dde47722312ebce4"},
    };
    for (int v = 0; v < 3; v++) {
        uint8_t mk[16], pt[8], exp_ct[8], ct[8], dec[8];
        parse_rev_hex(kats[v][0], mk, 16);
        parse_rev_hex(kats[v][1], pt, 8);
        parse_rev_hex(kats[v][2], exp_ct, 8);
        full_encrypt(pt, mk, ct);
        if (memcmp(ct, exp_ct, 8) != 0) return 1;
        full_decrypt(ct, mk, dec);
        if (memcmp(dec, pt, 8) != 0) return 1;
    }
    uint64_t seed = UINT64_C(0x48494748545f5032);
    for (int t = 0; t < 10000; t++) {
        uint8_t mk[16], sk[128], p[8], x[8];
        uint64_t k0 = splitmix64(&seed), k1 = splitmix64(&seed), pv = splitmix64(&seed);
        memcpy(mk, &k0, 8); memcpy(mk + 8, &k1, 8); memcpy(p, &pv, 8);
        key_schedule(mk, sk);
        int start = (int)(splitmix64(&seed) % 33);
        int count = (int)(splitmix64(&seed) % (uint64_t)(33 - start));
        memcpy(x, p, 8);
        round_range(x, sk, start, count, 0);
        round_range(x, sk, start, count, 1);
        if (memcmp(x, p, 8) != 0) return 1;
    }
    printf("{\"kat_vectors\": 3, \"round_range_checks\": 10000, \"mismatches\": 0, \"status\": \"passed\"}\n");
    return 0;
}

typedef enum { SPEC_EXACT = 0, SPEC_NZ = 1, SPEC_ANY = 2 } ByteSpecKind;
typedef struct {
    ByteSpecKind kind;
    uint8_t val;
} ByteSpec;

static void parse_state_spec(const char *s, ByteSpec out[8]) {
    char buf[128];
    strncpy(buf, s, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';
    char *tok = strtok(buf, ",");
    int i = 0;
    while (tok && i < 8) {
        if (strcmp(tok, "nz") == 0) {
            out[i].kind = SPEC_NZ; out[i].val = 0;
        } else if (strcmp(tok, "any") == 0) {
            out[i].kind = SPEC_ANY; out[i].val = 0;
        } else {
            out[i].kind = SPEC_EXACT;
            out[i].val = (uint8_t)strtoul(tok, NULL, 16);
        }
        i++;
        tok = strtok(NULL, ",");
    }
    if (i != 8) { fprintf(stderr, "need 8 comma-separated byte specs\n"); exit(2); }
}

typedef struct {
    int tid, threads;
    int r_start, R_id;
    uint8_t dmk[16];
    int lin_t[16];
    int n_lin;
    ByteSpec din[8], dout[8];
    uint64_t M, N_per_key, seed;
    uint64_t hits;
} VerifyJob;

static void *verify_worker(void *arg) {
    VerifyJob *j = (VerifyJob *)arg;
    uint64_t local_hits = 0;
    for (uint64_t m = (uint64_t)j->tid; m < j->M; m += (uint64_t)j->threads) {
        uint64_t ks = j->seed ^ (UINT64_C(0xd1b54a32d192ed03) * (m + 1));
        uint8_t mk0[16], mk1[16], sk0[128], sk1[128];
        uint64_t w0 = splitmix64(&ks), w1 = splitmix64(&ks);
        memcpy(mk0, &w0, 8);
        memcpy(mk0 + 8, &w1, 8);
        for (int idx = 0; idx < j->n_lin; idx++) {
            int t = j->lin_t[idx];
            int mi = key_index(t);
            uint8_t low7 = (uint8_t)((256 - DELTA[t]) & 0x7f);
            mk0[mi] = (uint8_t)((mk0[mi] & 0x80) | low7);
        }
        for (int i = 0; i < 16; i++) mk1[i] = mk0[i] ^ j->dmk[i];
        key_schedule(mk0, sk0);
        key_schedule(mk1, sk1);
        uint64_t ds = ks ^ UINT64_C(0x94d049bb133111eb);
        for (uint64_t p = 0; p < j->N_per_key; p++) {
            uint64_t pv = splitmix64(&ds);
            uint8_t x0[8], x1[8];
            memcpy(x0, &pv, 8);
            uint64_t dv = 0;
            int need_rand = 0;
            for (int b = 0; b < 8; b++) {
                if (j->din[b].kind != SPEC_EXACT) { need_rand = 1; break; }
            }
            if (need_rand) dv = splitmix64(&ds);
            for (int b = 0; b < 8; b++) {
                uint8_t d;
                if (j->din[b].kind == SPEC_EXACT) {
                    d = j->din[b].val;
                } else if (j->din[b].kind == SPEC_NZ) {
                    uint8_t r = (uint8_t)((dv >> (8 * b)) % 255U) + 1U;
                    d = r;
                } else {
                    d = (uint8_t)(dv >> (8 * b));
                }
                x1[b] = x0[b] ^ d;
            }
            round_range(x0, sk0, j->r_start, j->R_id, 0);
            round_range(x1, sk1, j->r_start, j->R_id, 0);
            int ok = 1;
            for (int b = 0; b < 8; b++) {
                uint8_t d = x0[b] ^ x1[b];
                if (j->dout[b].kind == SPEC_EXACT) {
                    if (d != j->dout[b].val) { ok = 0; break; }
                } else if (j->dout[b].kind == SPEC_NZ) {
                    if (d == 0) { ok = 0; break; }
                }
            }
            local_hits += (uint64_t)ok;
        }
    }
    j->hits = local_hits;
    return NULL;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return run_self_test();
    }
    if (argc < 10 || strcmp(argv[1], "--verify") != 0) {
        fprintf(stderr, "Usage:\n  %s --self-test\n  %s --verify r_start R_id dmk_idx_hex lin_csv din_csv dout_csv M N_per_key threads [seed]\n", argv[0], argv[0]);
        return 2;
    }
    pthread_once(&tables_once, init_tables);
    int r_start = atoi(argv[2]);
    int R_id = atoi(argv[3]);
    if (r_start < 0 || R_id < 0 || R_id > 32 || r_start > 32 - R_id) {
        fprintf(stderr, "invalid round range: r_start=%d R_id=%d\n", r_start, R_id);
        return 2;
    }
    const char *dmk_hex = argv[4]; // 32 hex chars in index order MK0..MK15
    if (strlen(dmk_hex) != 32) { fprintf(stderr, "dmk_idx_hex must be 32 hex chars\n"); return 2; }
    uint8_t dmk[16];
    for (int i = 0; i < 16; i++) {
        int hi = hex_nibble(dmk_hex[2*i]), lo = hex_nibble(dmk_hex[2*i+1]);
        if (hi < 0 || lo < 0) return 2;
        dmk[i] = (uint8_t)((hi << 4) | lo);
    }
    int lin_t[16], n_lin = 0;
    if (strcmp(argv[5], "none") != 0 && strlen(argv[5]) > 0) {
        char buf[256];
        strncpy(buf, argv[5], sizeof(buf)-1); buf[sizeof(buf)-1] = '\0';
        char *tok = strtok(buf, ",");
        while (tok) {
            if (n_lin >= 16) {
                fprintf(stderr, "too many linearized subkey indices (max 16)\n");
                return 2;
            }
            int t = atoi(tok);
            if (t < 0 || t >= 128) {
                fprintf(stderr, "invalid linearized subkey index: %d\n", t);
                return 2;
            }
            lin_t[n_lin++] = t;
            tok = strtok(NULL, ",");
        }
    }
    ByteSpec din[8], dout[8];
    parse_state_spec(argv[6], din);
    parse_state_spec(argv[7], dout);
    uint64_t M = strtoull(argv[8], NULL, 10);
    uint64_t N_per_key = strtoull(argv[9], NULL, 10);
    int threads = argc > 10 ? atoi(argv[10]) : 8;
    uint64_t seed = argc > 11 ? strtoull(argv[11], NULL, 10) : UINT64_C(0x50415448324944);
    if (threads < 1) threads = 1;
    if ((uint64_t)threads > M) threads = (int)M;

    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    pthread_t *ths = calloc((size_t)threads, sizeof(pthread_t));
    VerifyJob *jobs = calloc((size_t)threads, sizeof(VerifyJob));
    for (int t = 0; t < threads; t++) {
        jobs[t] = (VerifyJob){
            .tid = t, .threads = threads, .r_start = r_start, .R_id = R_id,
            .n_lin = n_lin, .M = M, .N_per_key = N_per_key, .seed = seed, .hits = 0
        };
        memcpy(jobs[t].dmk, dmk, 16);
        memcpy(jobs[t].lin_t, lin_t, sizeof(lin_t));
        memcpy(jobs[t].din, din, sizeof(din));
        memcpy(jobs[t].dout, dout, sizeof(dout));
        pthread_create(&ths[t], NULL, verify_worker, &jobs[t]);
    }
    uint64_t total_hits = 0;
    for (int t = 0; t < threads; t++) {
        pthread_join(ths[t], NULL);
        total_hits += jobs[t].hits;
    }
    free(ths); free(jobs);
    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double elapsed = (double)(ts1.tv_sec - ts0.tv_sec) + 1e-9 * (double)(ts1.tv_nsec - ts0.tv_nsec);
    uint64_t total_pairs = M * N_per_key;
    printf("{\"r_start\": %d, \"R_id\": %d, \"M_keys\": %" PRIu64 ", \"N_per_key\": %" PRIu64 ", \"total_pairs\": %" PRIu64 ", \"hits\": %" PRIu64 ", \"seconds\": %.4f}\n",
           r_start, R_id, M, N_per_key, total_pairs, total_hits, elapsed);
    return 0;
}
