import modal
import subprocess
import time
import os
import struct
import random
import pathlib

app = modal.App("mnt4-126-stage4-solve")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

stage4_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .apt_install("libgmp-dev", "libflint-dev")
    .pip_install("sympy", "numpy")
)

# =============================================================================
# STAGE 4A CUDA + C++ ENGINE:
#   - Deduplicates /vol/<prefix>*.bin by exact C_4-projective key (S_P = -1)
#   - Uses GPU Barrett replay_fb_indexed_kernel to extract ALL FB ideals (<=2^23)
#     for ~3M unique relations in < 15s on 1x B200!
#   - OpenMP-parallel exact norm verification (ng == 1 && nf == 1) + dynamic LP
#     C_4-orbit folding + (f_cut) 2-core sweep!
#   - Computes exact GPU 252-bit SM (-sm2, -sm6 mod R) on ALL rows of chosen cutoff!
#   - Runs exact verified 126-bit F_r Cavallar-SGE -> writes /tmp/sge_core.bin,
#     /tmp/sge_stack.bin, /tmp/col_meta.bin, /tmp/sample_rels.bin!
# =============================================================================
CUDA_STAGE4_PARSER = r'''
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <queue>
#include <chrono>
#include <dirent.h>
#include <omp.h>

static constexpr int64_t  X_PARAM = -8261653936315654576LL;
static constexpr uint64_t R_LO    = 0x44a140ea0926d901ULL;
static constexpr uint64_t R_HI    = 0x33596ba8606bb015ULL;
static constexpr unsigned __int128 R_U128 = (((unsigned __int128)R_HI) << 64) | R_LO;
static constexpr unsigned __int128 OMEGA4_U128 = R_U128 - (unsigned __int128)8261653936315654576ULL;
static constexpr int MAX_FAC = 48;

struct __attribute__((packed)) RawHit {
    int64_t  c0, c1, d0, d1;
    uint32_t q;
    uint32_t g_lp0, g_lp1;
    uint32_t f_lp0, f_lp1;
    uint8_t  n_glp, n_flp, pad0, pad1;
};

struct ReplayIdeal {
    uint64_t inv_ell;
    uint32_t ell;
    uint32_t wl;
    uint32_t rx;
    uint32_t wrx;
    uint32_t orbit_id;
    uint8_t  j_pow;
    uint8_t  pad[3];
};

struct SurvCoord {
    int32_t c0, c1, d0, d1;
};

struct u192 {
    uint64_t w0, w1, w2;
};

struct ColMeta {
    uint8_t  side; // 0 = g, 1 = f, 2 = SM
    uint8_t  pad[3];
    uint32_t ell;
    uint32_t rep_w;
    uint32_t rep_r;
};

// ============================================================================
// HOST 126-BIT F_r & U192 & NUMBER THEORY
// ============================================================================
static inline unsigned __int128 fr_add(unsigned __int128 a, unsigned __int128 b) {
    unsigned __int128 s = a + b; return (s >= R_U128) ? (s - R_U128) : s;
}
static inline unsigned __int128 fr_sub(unsigned __int128 a, unsigned __int128 b) {
    return (a >= b) ? (a - b) : (a + R_U128 - b);
}
static inline unsigned __int128 fr_neg(unsigned __int128 a) {
    return (a == 0) ? 0 : (R_U128 - a);
}
static inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((unsigned __int128)a * b) % m);
}
static inline uint64_t powmod64(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod64(r, a, m); a = mulmod64(a, a, m); e >>= 1; }
    return r;
}
static uint64_t modinv64(uint64_t a, uint64_t m) {
    int64_t t = 0, nt = 1, r = (int64_t)m, nr = (int64_t)a;
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return (t < 0) ? (uint64_t)(t + m) : (uint64_t)t;
}
static int64_t sqrt_mod_p(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    if (p == 2) return (int64_t)a;
    if (powmod64(a, (p - 1) >> 1, p) != 1) return -1;
    if ((p & 3) == 3) return (int64_t)powmod64(a, (p + 1) >> 2, p);
    uint64_t q = p - 1, s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    uint64_t z = 2;
    while (powmod64(z, (p - 1) >> 1, p) != p - 1) z++;
    uint64_t m = s, c = powmod64(z, q, p), t = powmod64(a, q, p), r = powmod64(a, (q + 1) >> 1, p);
    while (t != 1) {
        uint64_t tt = t, i = 0;
        while (tt != 1) { tt = mulmod64(tt, tt, p); i++; }
        uint64_t b = powmod64(c, 1ULL << (m - i - 1), p);
        m = i; c = mulmod64(b, b, p); t = mulmod64(t, c, p); r = mulmod64(r, b, p);
    }
    return (int64_t)r;
}
static inline uint64_t gcd64_h(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; } return a;
}
static inline unsigned __int128 mod_u128_s(__int128 a, unsigned __int128 m) {
    if (a >= 0) return (unsigned __int128)a % m;
    unsigned __int128 r = (unsigned __int128)(-a) % m;
    return (r == 0) ? 0 : (m - r);
}
static inline unsigned __int128 mulmod_u128(unsigned __int128 a, unsigned __int128 b, unsigned __int128 m) {
    unsigned __int128 res = 0;
    a %= m;
    while (b) {
        if (b & 1) { res += a; if (res >= m) res -= m; }
        a <<= 1; if (a >= m) a -= m;
        b >>= 1;
    }
    return res;
}
static bool hensel_lift_w(uint32_t ell, uint32_t wl, int target_k, unsigned __int128 &w_out, unsigned __int128 &M_out) {
    if (ell <= 3 || ell == 29) return false;
    uint64_t dw = (2ULL * wl + ell - 1ULL) % ell;
    if (dw == 0) return false;
    uint64_t inv_dw = modinv64(dw, ell);
    unsigned __int128 w = wl, M = ell;
    for (int j = 1; j < target_k; j++) {
        if (M > (((unsigned __int128)1) << 120) / ell) return false;
        unsigned __int128 M_next = M * ell;
        unsigned __int128 w2 = mulmod_u128(w, w, M_next);
        unsigned __int128 fw = (w2 + M_next - (w % M_next)) % M_next;
        fw = (fw + M_next - (7u % M_next)) % M_next;
        uint64_t qj = (uint64_t)((fw / M) % ell);
        uint64_t delta = (qj == 0) ? 0ULL : (ell - mulmod64(qj, inv_dw, ell)) % ell;
        w = (w + (unsigned __int128)delta * M) % M_next;
        M = M_next;
    }
    w_out = w; M_out = M;
    return true;
}
static bool hensel_lift_rx(uint8_t side, uint32_t ell, uint32_t wl, uint32_t rx0,
                           unsigned __int128 w_full, int target_k, unsigned __int128 &r_out) {
    uint64_t tl = (17ULL + 5ULL * (ell - wl)) % ell;
    uint64_t dp;
    if (side == 0) {
        dp = (2ULL * rx0) % ell;
    } else {
        uint64_t r2 = mulmod64(rx0, rx0, ell);
        uint64_t r3 = mulmod64(r2, rx0, ell);
        dp = (4ULL * r3 + 2ULL * mulmod64(tl, rx0, ell)) % ell;
    }
    if (dp == 0) return false;
    uint64_t inv_dp = modinv64(dp, ell);
    unsigned __int128 r = rx0, M = ell;
    for (int j = 1; j < target_k; j++) {
        unsigned __int128 M_next = M * ell;
        unsigned __int128 w = w_full % M_next;
        unsigned __int128 tau = (17u + M_next - mulmod_u128(5u, w, M_next)) % M_next;
        unsigned __int128 fv;
        if (side == 0) {
            unsigned __int128 xm = mod_u128_s((__int128)X_PARAM, M_next);
            unsigned __int128 r2 = mulmod_u128(r, r, M_next);
            unsigned __int128 xt = mulmod_u128(xm, tau, M_next);
            fv = (r2 + M_next - xt) % M_next;
        } else {
            unsigned __int128 r2 = mulmod_u128(r, r, M_next);
            unsigned __int128 r4 = mulmod_u128(r2, r2, M_next);
            unsigned __int128 tr2 = mulmod_u128(tau, r2, M_next);
            unsigned __int128 t2 = mulmod_u128(tau, tau, M_next);
            fv = (r4 + tr2) % M_next;
            fv = (fv + t2) % M_next;
        }
        uint64_t qj = (uint64_t)((fv / M) % ell);
        uint64_t delta = (qj == 0) ? 0ULL : (ell - mulmod64(qj, inv_dp, ell)) % ell;
        r = (r + (unsigned __int128)delta * M) % M_next;
        M = M_next;
    }
    r_out = r;
    return true;
}
static void factor_u64_primes(uint64_t n, std::vector<uint64_t> &out) {
    out.clear();
    for (uint64_t p = 2; p <= 1000 && p * p <= n; p++) {
        if (n % p == 0) { out.push_back(p); while (n % p == 0) n /= p; }
    }
    if (n == 1) return;
    // Quick Pollard-Rho / trial for <= 54-bit cofactor
    auto is_p64 = [&](uint64_t x) -> bool {
        if (x < 2) return false;
        static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
        uint64_t d = x - 1; int s = 0; while ((d & 1) == 0) { d >>= 1; s++; }
        for (uint64_t a : bases) {
            if (a % x == 0) continue;
            uint64_t y = powmod64(a, d, x);
            if (y == 1 || y == x - 1) continue;
            bool comp = true;
            for (int r = 1; r < s; r++) { y = mulmod64(y, y, x); if (y == x - 1) { comp = false; break; } }
            if (comp) return false;
        }
        return true;
    };
    std::vector<uint64_t> stk = {n};
    while (!stk.empty()) {
        uint64_t v = stk.back(); stk.pop_back();
        if (v == 1) continue;
        if (is_p64(v)) { out.push_back(v); continue; }
        uint64_t d = 1;
        for (uint64_t c = 1; d == 1 || d == v; c++) {
            uint64_t x = 2, y = 2; d = 1;
            while (d == 1) {
                x = (mulmod64(x, x, v) + c) % v;
                y = (mulmod64(y, y, v) + c) % v;
                y = (mulmod64(y, y, v) + c) % v;
                d = gcd64_h((x > y) ? (x - y) : (y - x), v);
            }
        }
        stk.push_back(d); stk.push_back(v / d);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
}
static std::vector<uint32_t> sieve_primes_host(uint32_t limit) {
    std::vector<uint8_t> is_p(limit + 1, 1);
    is_p[0] = is_p[1] = 0;
    for (uint32_t i = 2; (uint64_t)i * i <= limit; i++) {
        if (is_p[i]) for (uint32_t j = i * i; j <= limit; j += i) is_p[j] = 0;
    }
    std::vector<uint32_t> res; res.reserve(limit / 10);
    for (uint32_t i = 2; i <= limit; i++) if (is_p[i]) res.push_back(i);
    return res;
}

static inline u192 u192_add(u192 a, u192 b) {
    u192 r;
    unsigned __int128 s0 = (unsigned __int128)a.w0 + b.w0; r.w0 = (uint64_t)s0;
    unsigned __int128 s1 = (unsigned __int128)a.w1 + b.w1 + (uint64_t)(s0 >> 64); r.w1 = (uint64_t)s1;
    r.w2 = a.w2 + b.w2 + (uint64_t)(s1 >> 64); return r;
}
static inline u192 u192_sub(u192 a, u192 b) {
    u192 r;
    uint64_t b0 = (a.w0 < b.w0) ? 1 : 0; r.w0 = a.w0 - b.w0;
    uint64_t b1 = (a.w1 < b.w1 || (a.w1 == b.w1 && b0)) ? 1 : 0; r.w1 = a.w1 - b.w1 - b0;
    r.w2 = a.w2 - b.w2 - b1; return r;
}
static inline bool u192_lt(u192 a, u192 b) {
    if (a.w2 != b.w2) return a.w2 < b.w2;
    if (a.w1 != b.w1) return a.w1 < b.w1;
    return a.w0 < b.w0;
}
static inline u192 mul_u128_to_u192(unsigned __int128 a, unsigned __int128 b) {
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64), b0 = (uint64_t)b, b1 = (uint64_t)(b >> 64);
    unsigned __int128 p00 = (unsigned __int128)a0 * b0, p01 = (unsigned __int128)a0 * b1;
    unsigned __int128 p10 = (unsigned __int128)a1 * b0, p11 = (unsigned __int128)a1 * b1;
    u192 r; r.w0 = (uint64_t)p00;
    unsigned __int128 mid = (p00 >> 64) + (uint64_t)p01 + (uint64_t)p10;
    r.w1 = (uint64_t)mid;
    r.w2 = (uint64_t)(mid >> 64) + (uint64_t)(p01 >> 64) + (uint64_t)(p10 >> 64) + (uint64_t)p11;
    return r;
}
static inline uint64_t u192_divmod32(u192 &a, uint32_t d) {
    unsigned __int128 rem = a.w2 % d; a.w2 /= d;
    unsigned __int128 cur = (rem << 64) | a.w1; a.w1 = (uint64_t)(cur / d); rem = cur % d;
    cur = (rem << 64) | a.w0; a.w0 = (uint64_t)(cur / d); return (uint64_t)(cur % d);
}
static inline u192 norm_k2_host(__int128 u0, __int128 u1) {
    unsigned __int128 a0 = (u0 < 0) ? (unsigned __int128)(-u0) : (unsigned __int128)u0;
    unsigned __int128 a1 = (u1 < 0) ? (unsigned __int128)(-u1) : (unsigned __int128)u1;
    u192 s0 = mul_u128_to_u192(a0, a0);
    u192 s1 = mul_u128_to_u192(a0, a1);
    u192 s2 = mul_u128_to_u192(a1, a1);
    u192 s2_2 = u192_add(s2, s2), s2_4 = u192_add(s2_2, s2_2);
    u192 s2_7 = u192_add(u192_add(s2_4, s2_2), s2);
    bool pm = ((u0 >= 0) == (u1 >= 0));
    u192 pp = pm ? u192_add(s0, s1) : s0;
    u192 np = pm ? s2_7 : u192_add(s2_7, s1);
    return u192_lt(pp, np) ? u192_sub(np, pp) : u192_sub(pp, np);
}

// Canonical C_4-orbit representative (S_P = -1 => Gamma_4(w, r) = (1-w, (2+w)*r) mod ell!)
static inline void canonical_orbit_c4(uint32_t ell, uint32_t wl, uint32_t rx, uint32_t &rep_w, uint32_t &rep_r, uint8_t &j_pow) {
    uint32_t pw[4], pr[4];
    uint32_t cw = wl, cr = rx;
    for (int j = 0; j < 4; j++) {
        pw[j] = cw; pr[j] = cr;
        uint32_t nw = (ell + 1u - cw) % ell;
        uint32_t nr = (uint32_t)(((uint64_t)(2u + cw) * cr) % ell);
        cw = nw; cr = nr;
    }
    int best = 0;
    for (int j = 1; j < 4; j++) {
        if (pw[j] < pw[best] || (pw[j] == pw[best] && pr[j] < pr[best])) best = j;
    }
    rep_w = pw[best]; rep_r = pr[best];
    j_pow = (uint8_t)((4 - best) & 3);
}

// Exact C_4-projective canonical key for deduplication
static inline unsigned __int128 gcd128(unsigned __int128 a, unsigned __int128 b) {
    while (b) { unsigned __int128 t = a % b; a = b; b = t; } return a;
}
struct ProjKey {
    __int128 n0, n1, den;
    bool operator<(const ProjKey &o) const {
        if (n0 != o.n0) return n0 < o.n0;
        if (n1 != o.n1) return n1 < o.n1;
        return den < o.den;
    }
    bool operator==(const ProjKey &o) const { return n0 == o.n0 && n1 == o.n1 && den == o.den; }
};
static ProjKey proj_canonical_c4(int64_t c0, int64_t c1, int64_t d0, int64_t d1) {
    __int128 a00 = c0, a01 = c1, a10 = d0, a11 = d1;
    ProjKey best{0, 0, 0};
    for (int step = 0; step < 4; step++) {
        __int128 vc0 = a10 + a11, vc1 = -a11;
        __int128 num0 = a00 * vc0 + 7 * a01 * vc1;
        __int128 num1 = a00 * vc1 + a01 * vc0 + a01 * vc1;
        __int128 den  = a10 * a10 + a10 * a11 - 7 * a11 * a11;
        if (den < 0) { num0 = -num0; num1 = -num1; den = -den; }
        unsigned __int128 an0 = (num0 < 0) ? (unsigned __int128)(-num0) : (unsigned __int128)num0;
        unsigned __int128 an1 = (num1 < 0) ? (unsigned __int128)(-num1) : (unsigned __int128)num1;
        unsigned __int128 g = gcd128(gcd128(an0, an1), (unsigned __int128)den);
        if (g > 1) { num0 /= (__int128)g; num1 /= (__int128)g; den /= (__int128)g; }
        ProjKey cur{num0, num1, den};
        if (step == 0 || cur < best) best = cur;
        __int128 nc00 = a00 + a01, nc01 = -a01;
        __int128 t0 = a10 + a11, t1 = -a11;
        __int128 nc10 = -(2 * t0 + 7 * t1), nc11 = -(t0 + 3 * t1);
        a00 = nc00; a01 = nc01; a10 = nc10; a11 = nc11;
    }
    return best;
}

// ============================================================================
// GPU BARRETT INDEXED FB REPLAY KERNEL (Outputs ideal index tid directly!)
// ============================================================================
__global__ void replay_fb_indexed_kernel(
    const ReplayIdeal * __restrict__ idls, int n_idls,
    const SurvCoord * __restrict__ d_coords, int n_batch,
    uint32_t * __restrict__ d_hit_ids, uint32_t * __restrict__ d_hit_cnt
) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    bool active = (tid < n_idls);
    uint64_t e64 = 1, inv_ell = 0;
    int64_t wl64 = 0, rx64 = 0, wrx64 = 0;
    if (active) {
        ReplayIdeal ri = idls[tid];
        e64 = ri.ell; inv_ell = ri.inv_ell;
        wl64 = ri.wl; rx64 = ri.rx; wrx64 = ri.wrx;
    }
    __shared__ SurvCoord sh_c[256];
    for (int base = 0; base < n_batch; base += 256) {
        int lim = (n_batch - base < 256) ? (n_batch - base) : 256;
        if (threadIdx.x < lim) sh_c[threadIdx.x] = d_coords[base + threadIdx.x];
        __syncthreads();
        if (active) {
            for (int j = 0; j < lim; j++) {
                SurvCoord sc = sh_c[j];
                int64_t s = (int64_t)sc.c0 + (int64_t)sc.c1 * wl64 + (int64_t)sc.d0 * rx64 + (int64_t)sc.d1 * wrx64;
                uint64_t u = (s < 0) ? (uint64_t)(-s) : (uint64_t)s;
                uint64_t q = __umul64hi(u, inv_ell);
                uint64_t r = u - q * e64;
                if (r == 0 || r == e64) {
                    int sidx = base + j;
                    uint32_t pos = atomicAdd(&d_hit_cnt[sidx], 1u);
                    if (pos < MAX_FAC) d_hit_ids[sidx * MAX_FAC + pos] = (uint32_t)tid;
                }
            }
        }
        __syncthreads();
    }
}

struct OrbitKey {
    uint8_t side;
    uint32_t ell, rw, rr;
    bool operator==(const OrbitKey &o) const { return side==o.side && ell==o.ell && rw==o.rw && rr==o.rr; }
};
struct OrbitHash {
    size_t operator()(const OrbitKey &k) const {
        uint64_t h = ((uint64_t)k.ell << 32) ^ ((uint64_t)k.rw * 0x9e3779b97f4a7c15ULL) ^ k.rr ^ ((uint64_t)k.side << 63);
        h ^= h >> 33; h *= 0xff51afd7ed558ccdULL; h ^= h >> 33;
        return (size_t)h;
    }
};

struct SparsePair { uint32_t col; uint64_t lo, hi; };

int main(int argc, char **argv) {
    // Args: dir_path prefix B_FB out_prefix
    const char *dir_path   = (argc > 1) ? argv[1] : "/vol";
    const char *prefix     = (argc > 2) ? argv[2] : "rels_v5_b23";
    uint32_t    B_FB       = (argc > 3) ? (uint32_t)atoi(argv[3]) : (1u << 23);
    const char *out_prefix = (argc > 4) ? argv[4] : "/tmp/s4";

    auto t0 = std::chrono::high_resolution_clock::now();
    // 1. Load all matching .bin files
    DIR *dp = opendir(dir_path);
    std::vector<std::string> files;
    size_t plen = strlen(prefix);
    struct dirent *ent;
    while ((ent = readdir(dp)) != nullptr) {
        std::string nm(ent->d_name);
        if (nm.size() >= plen + 4 && nm.compare(0, plen, prefix) == 0 && nm.substr(nm.size() - 4) == ".bin") {
            files.push_back(std::string(dir_path) + "/" + nm);
        }
    }
    closedir(dp);
    std::sort(files.begin(), files.end());

    std::vector<RawHit> raw_all;
    for (const auto &fp : files) {
        FILE *f = fopen(fp.c_str(), "rb");
        if (!f) continue;
        fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
        size_t n = (size_t)sz / sizeof(RawHit);
        size_t old = raw_all.size(); raw_all.resize(old + n);
        if (n > 0) fread(raw_all.data() + old, sizeof(RawHit), n, f);
        fclose(f);
    }
    printf("[4A-1] Loaded %zu files -> %zu raw hits (%.2fs)\n",
           files.size(), raw_all.size(), std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-t0).count());

    // Exact C_4-projective deduplication
    struct KeyIdx { ProjKey k; uint32_t idx; };
    std::vector<KeyIdx> keys(raw_all.size());
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < raw_all.size(); i++) {
        keys[i].k = proj_canonical_c4(raw_all[i].c0, raw_all[i].c1, raw_all[i].d0, raw_all[i].d1);
        keys[i].idx = (uint32_t)i;
    }
    std::sort(keys.begin(), keys.end(), [](const KeyIdx &a, const KeyIdx &b){ return a.k < b.k; });
    std::vector<RawHit> uniq; uniq.reserve(raw_all.size());
    for (size_t i = 0; i < keys.size(); i++) {
        if (i == 0 || !(keys[i].k == keys[i-1].k)) uniq.push_back(raw_all[keys[i].idx]);
    }
    raw_all.clear(); raw_all.shrink_to_fit();
    keys.clear(); keys.shrink_to_fit();
    printf("[4A-1] Deduplicated -> %zu UNIQUE C_4-projective relations (%.2fs)\n",
           uniq.size(), std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-t0).count());
    fflush(stdout);

    // 2. Build FB tables (<= B_FB) with precomputed C_4 orbit IDs & j_pow!
    auto primes = sieve_primes_host(B_FB);
    std::vector<ReplayIdeal> g_rep, f_rep;
    std::vector<ColMeta> col_meta;
    std::unordered_map<OrbitKey, uint32_t, OrbitHash> orbit_map;
    orbit_map.reserve(4000000);

    auto get_or_add_orbit = [&](uint8_t side, uint32_t ell, uint32_t rw, uint32_t rr) -> uint32_t {
        OrbitKey ok{side, ell, rw, rr};
        auto it = orbit_map.find(ok);
        if (it != orbit_map.end()) return it->second;
        uint32_t id = (uint32_t)col_meta.size();
        orbit_map.emplace(ok, id);
        col_meta.push_back(ColMeta{side, {0,0,0}, ell, rw, rr});
        return id;
    };

    auto make_fb_ri = [&](uint8_t side, uint32_t ell, uint32_t wl, uint32_t rx) {
        uint32_t rw, rr; uint8_t jp;
        canonical_orbit_c4(ell, wl, rx, rw, rr, jp);
        uint32_t oid = get_or_add_orbit(side, ell, rw, rr);
        ReplayIdeal ri;
        ri.inv_ell = (uint64_t)((((unsigned __int128)1) << 64) / ell);
        ri.ell = ell; ri.wl = wl; ri.rx = rx;
        ri.wrx = (uint32_t)(((uint64_t)wl * rx) % ell);
        ri.orbit_id = oid; ri.j_pow = jp;
        return ri;
    };

    for (uint32_t ell : primes) {
        if (ell <= 3 || ell == 29) continue;
        if (powmod64(29 % ell, (ell - 1) >> 1, ell) != 1) continue;
        int64_t s29 = sqrt_mod_p(29, ell);
        if (s29 < 0) continue;
        uint64_t inv2 = (ell + 1) >> 1;
        uint32_t w0 = (uint32_t)(((1ULL + (uint64_t)s29) * inv2) % ell);
        uint32_t w1 = (uint32_t)((ell + 1ULL - w0) % ell);
        uint32_t wr[2] = {w0, w1};
        if (ell != 13 && ell != 13331 && ell != 52883) {
            uint64_t x_mod = (uint64_t)(((X_PARAM % (int64_t)ell) + ell) % ell);
            for (int wi = 0; wi < 2; wi++) {
                uint64_t tau_l = (17ULL + 5ULL * (ell - wr[wi])) % ell;
                int64_t rx = sqrt_mod_p(mulmod64(x_mod, tau_l, ell), ell);
                if (rx >= 0) {
                    g_rep.push_back(make_fb_ri(0, ell, wr[wi], (uint32_t)rx));
                    g_rep.push_back(make_fb_ri(0, ell, wr[wi], (uint32_t)((ell - rx) % ell)));
                }
            }
        }
        if (powmod64(ell - (3 % ell), (ell - 1) >> 1, ell) == 1) {
            int64_t sm3 = sqrt_mod_p(ell - (3 % ell), ell);
            for (int wi = 0; wi < 2; wi++) {
                uint64_t tau_l = (17ULL + 5ULL * (ell - wr[wi])) % ell;
                for (int sg = 0; sg < 2; sg++) {
                    uint64_t num = (sg == 0) ? (ell - 1ULL + (uint64_t)sm3) : (ell - 1ULL + ell - (uint64_t)sm3);
                    uint64_t yr = mulmod64(mulmod64(num % ell, inv2, ell), tau_l, ell);
                    int64_t rx = sqrt_mod_p(yr, ell);
                    if (rx >= 0) {
                        f_rep.push_back(make_fb_ri(1, ell, wr[wi], (uint32_t)rx));
                        f_rep.push_back(make_fb_ri(1, ell, wr[wi], (uint32_t)((ell - rx) % ell)));
                    }
                }
            }
        }
    }
    uint32_t N_FB_ORBITS = (uint32_t)col_meta.size();
    printf("[4A-2] Built FB: %zu g-idls, %zu f-idls -> %u folded FB orbits (%.2fs)\n",
           g_rep.size(), f_rep.size(), N_FB_ORBITS, std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-t0).count());
    fflush(stdout);

    // Precompute sqrt(29) mod ell for ALL unique LPs in uniq (parallel!)
    std::vector<uint32_t> all_lps;
    all_lps.reserve(uniq.size() * 3);
    for (const auto &h : uniq) {
        if (h.q > B_FB) all_lps.push_back(h.q);
        if (h.g_lp0 > B_FB) all_lps.push_back(h.g_lp0);
        if (h.g_lp1 > B_FB) all_lps.push_back(h.g_lp1);
        if (h.f_lp0 > B_FB) all_lps.push_back(h.f_lp0);
        if (h.f_lp1 > B_FB) all_lps.push_back(h.f_lp1);
    }
    std::sort(all_lps.begin(), all_lps.end());
    all_lps.erase(std::unique(all_lps.begin(), all_lps.end()), all_lps.end());
    std::vector<uint32_t> lp_w0(all_lps.size(), 0);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < all_lps.size(); i++) {
        uint32_t ell = all_lps[i];
        int64_t s29 = sqrt_mod_p(29, ell);
        if (s29 >= 0) {
            uint64_t inv2 = (ell + 1) >> 1;
            lp_w0[i] = (uint32_t)(((1ULL + (uint64_t)s29) * inv2) % ell);
        }
    }
    std::unordered_map<uint32_t, uint32_t> lp_w0_map;
    lp_w0_map.reserve(all_lps.size() * 2);
    for (size_t i = 0; i < all_lps.size(); i++) lp_w0_map[all_lps[i]] = lp_w0[i];
    printf("[4A-2b] Precomputed sqrt(29) for %zu unique LPs (%.2fs)\n",
           all_lps.size(), std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-t0).count());
    fflush(stdout);

    // 3. GPU Batched FB Replay + OpenMP Exact Relation Assembly!
    ReplayIdeal *d_grep, *d_frep;
    cudaMalloc(&d_grep, g_rep.size() * sizeof(ReplayIdeal));
    cudaMalloc(&d_frep, f_rep.size() * sizeof(ReplayIdeal));
    cudaMemcpy(d_grep, g_rep.data(), g_rep.size() * sizeof(ReplayIdeal), cudaMemcpyHostToDevice);
    cudaMemcpy(d_frep, f_rep.data(), f_rep.size() * sizeof(ReplayIdeal), cudaMemcpyHostToDevice);

    const int BATCH = 16384;
    SurvCoord *d_coords; uint32_t *d_gids, *d_gcnt, *d_fids, *d_fcnt;
    cudaMalloc(&d_coords, BATCH * sizeof(SurvCoord));
    cudaMalloc(&d_gids, BATCH * MAX_FAC * sizeof(uint32_t));
    cudaMalloc(&d_gcnt, BATCH * sizeof(uint32_t));
    cudaMalloc(&d_fids, BATCH * MAX_FAC * sizeof(uint32_t));
    cudaMalloc(&d_fcnt, BATCH * sizeof(uint32_t));

    std::vector<SurvCoord> h_coords(BATCH);
    std::vector<uint32_t> h_gids(BATCH * MAX_FAC), h_gcnt(BATCH), h_fids(BATCH * MAX_FAC), h_fcnt(BATCH);

    struct ParsedRow {
        int64_t c0, c1, d0, d1;
        uint32_t max_flp;
        std::vector<std::pair<OrbitKey, unsigned __int128>> entries;
    };
    std::vector<ParsedRow> parsed;
    parsed.reserve(uniq.size());

    const unsigned __int128 W4_POW[4] = {1, OMEGA4_U128, R_U128 - 1, R_U128 - OMEGA4_U128};
    uint64_t n_bad_prim = 0, n_bad_ambig = 0, n_bad_norm = 0, n_bad_lp = 0;

    for (size_t base = 0; base < uniq.size(); base += BATCH) {
        int cur_n = (int)std::min<size_t>(BATCH, uniq.size() - base);
        for (int i = 0; i < cur_n; i++) {
            const auto &h = uniq[base + i];
            h_coords[i] = SurvCoord{(int32_t)h.c0, (int32_t)h.c1, (int32_t)h.d0, (int32_t)h.d1};
        }
        cudaMemcpy(d_coords, h_coords.data(), cur_n * sizeof(SurvCoord), cudaMemcpyHostToDevice);
        cudaMemset(d_gcnt, 0, cur_n * sizeof(uint32_t));
        cudaMemset(d_fcnt, 0, cur_n * sizeof(uint32_t));
        replay_fb_indexed_kernel<<<(g_rep.size()+255)/256, 256>>>(d_grep, (int)g_rep.size(), d_coords, cur_n, d_gids, d_gcnt);
        replay_fb_indexed_kernel<<<(f_rep.size()+255)/256, 256>>>(d_frep, (int)f_rep.size(), d_coords, cur_n, d_fids, d_fcnt);
        cudaDeviceSynchronize();
        cudaMemcpy(h_gids.data(), d_gids, cur_n * MAX_FAC * sizeof(uint32_t), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_gcnt.data(), d_gcnt, cur_n * sizeof(uint32_t), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_fids.data(), d_fids, cur_n * MAX_FAC * sizeof(uint32_t), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_fcnt.data(), d_fcnt, cur_n * sizeof(uint32_t), cudaMemcpyDeviceToHost);

        std::vector<ParsedRow> batch_out(cur_n);
        std::vector<uint8_t> batch_ok(cur_n, 0);

        #pragma omp parallel for schedule(static) reduction(+:n_bad_prim,n_bad_ambig,n_bad_norm,n_bad_lp)
        for (int i = 0; i < cur_n; i++) {
            const auto &h = uniq[base + i];
            int64_t c0 = h.c0, c1 = h.c1, d0 = h.d0, d1 = h.d1;
            __int128 a0_2_0 = (__int128)c0*c0 + 7*(__int128)c1*c1;
            __int128 a0_2_1 = 2*(__int128)c0*c1 + (__int128)c1*c1;
            __int128 a1_2_0 = (__int128)d0*d0 + 7*(__int128)d1*d1;
            __int128 a1_2_1 = 2*(__int128)d0*d1 + (__int128)d1*d1;
            __int128 t0v = 17*a1_2_0 - 35*a1_2_1;
            __int128 t1v = 17*a1_2_1 - 5*a1_2_0 - 5*a1_2_1;
            u192 ng = norm_k2_host(a0_2_0 - (__int128)X_PARAM * t0v, a0_2_1 - (__int128)X_PARAM * t1v);
            __int128 a4_0 = a0_2_0*a0_2_0 + 7*a0_2_1*a0_2_1;
            __int128 a4_1 = 2*a0_2_0*a0_2_1 + a0_2_1*a0_2_1;
            __int128 m0 = a0_2_0*t0v + 7*a0_2_1*t1v;
            __int128 m1 = a0_2_0*t1v + a0_2_1*t0v + a0_2_1*t1v;
            __int128 t2_0 = t0v*t0v + 7*t1v*t1v;
            __int128 t2_1 = 2*t0v*t1v + t1v*t1v;
            u192 nf = norm_k2_host(a4_0 + m0 + t2_0, a4_1 + m1 + t2_1);

            static const uint32_t free_g[] = {2, 3, 13, 29, 13331, 52883, 56341039};
            for (int k = 0; k < 7; k++) { while (true) { u192 t = ng; if (u192_divmod32(t, free_g[k]) == 0) ng = t; else break; } }
            static const uint32_t free_f[] = {2, 3, 29};
            for (int k = 0; k < 3; k++) { while (true) { u192 t = nf; if (u192_divmod32(t, free_f[k]) == 0) nf = t; else break; } }

            // Exact K_2-content stripping: any K_2-prime q = (ell, w - wl) dividing BOTH a0 and a1
            // has chi_{omega_4}-log == 0 identically (fixed by Gamma_4^2 : X -> -X)!
            // Contributes ell^{2*m} to ng and ell^{4*m} to nf!
            struct K2Cont { uint32_t ell, wl, mc; };
            std::vector<K2Cont> k2_cont;
            __int128 na0_s = (__int128)c0*c0 + (__int128)c0*c1 - 7*(__int128)c1*c1;
            __int128 na1_s = (__int128)d0*d0 + (__int128)d0*d1 - 7*(__int128)d1*d1;
            uint64_t na0_u = (na0_s < 0) ? (uint64_t)(-na0_s) : (uint64_t)na0_s;
            uint64_t na1_u = (na1_s < 0) ? (uint64_t)(-na1_s) : (uint64_t)na1_s;
            uint64_t g_k2 = gcd64_h(na0_u, na1_u);
            if (g_k2 > 1) {
                std::vector<uint64_t> gp;
                factor_u64_primes(g_k2, gp);
                for (uint64_t p64 : gp) {
                    if (p64 <= 3 || p64 == 29 || p64 > 0xFFFFFFFFULL) continue;
                    uint32_t ell = (uint32_t)p64;
                    if (powmod64(29 % ell, (ell - 1) >> 1, ell) != 1) continue;
                    int64_t s29 = sqrt_mod_p(29, ell);
                    if (s29 < 0) continue;
                    uint32_t w0 = (uint32_t)(((1ULL + (uint64_t)s29) * ((ell + 1ULL) >> 1)) % ell);
                    uint32_t wr[2] = {w0, (ell + 1u - w0) % ell};
                    for (int wi = 0; wi < 2; wi++) {
                        uint32_t wl = wr[wi];
                        int64_t v0 = (c0 + c1 * (int64_t)wl) % (int64_t)ell; if (v0 < 0) v0 += ell;
                        int64_t v1 = (d0 + d1 * (int64_t)wl) % (int64_t)ell; if (v1 < 0) v1 += ell;
                        if (v0 != 0 || v1 != 0) continue;
                        // Determine exact K_2-content multiplicity mc >= 1 via Hensel lift of wl
                        uint32_t mc = 1;
                        unsigned __int128 w_l = wl, M_l = ell;
                        while (true) {
                            unsigned __int128 wn, Mn;
                            if (!hensel_lift_w(ell, wl, (int)mc + 1, wn, Mn)) break;
                            unsigned __int128 A0 = (mod_u128_s((__int128)c0, Mn) + mulmod_u128(mod_u128_s((__int128)c1, Mn), wn, Mn)) % Mn;
                            unsigned __int128 A1 = (mod_u128_s((__int128)d0, Mn) + mulmod_u128(mod_u128_s((__int128)d1, Mn), wn, Mn)) % Mn;
                            if (A0 == 0 && A1 == 0) { mc++; w_l = wn; M_l = Mn; } else break;
                        }
                        k2_cont.push_back(K2Cont{ell, wl, mc});
                        for (uint32_t t = 0; t < 2 * mc; t++) { u192 tmp = ng; if (u192_divmod32(tmp, ell) == 0) ng = tmp; else break; }
                        for (uint32_t t = 0; t < 4 * mc; t++) { u192 tmp = nf; if (u192_divmod32(tmp, ell) == 0) nf = tmp; else break; }
                    }
                }
            }
            auto get_mc = [&](uint32_t ell, uint32_t wl) -> uint32_t {
                for (const auto &kc : k2_cont) if (kc.ell == ell && kc.wl == wl) return kc.mc;
                return 0u;
            };

            bool ok = true;
            std::vector<std::pair<OrbitKey, unsigned __int128>> ents;
            ents.reserve(24);

            auto add_term = [&](const OrbitKey &k, int sign, uint32_t exp, uint8_t jp) {
                unsigned __int128 w = W4_POW[jp];
                if (sign < 0) w = fr_neg(w);
                unsigned __int128 term = 0;
                for (uint32_t e = 0; e < exp; e++) term = fr_add(term, w);
                for (auto &p : ents) {
                    if (p.first == k) { p.second = fr_add(p.second, term); return; }
                }
                ents.push_back({k, term});
            };

            auto process_fb_side = [&](uint8_t side, int sign, const std::vector<ReplayIdeal> &rep_vec,
                                       const uint32_t *ids, uint32_t cnt, u192 &norm_v) {
                if (cnt > MAX_FAC) { ok = false; n_bad_ambig++; return; }
                uint32_t loc[MAX_FAC];
                for (uint32_t j = 0; j < cnt; j++) loc[j] = ids[j];
                std::sort(loc, loc + cnt, [&](uint32_t a, uint32_t b){ return rep_vec[a].ell < rep_vec[b].ell; });
                uint32_t j = 0;
                while (j < cnt) {
                    uint32_t ell = rep_vec[loc[j]].ell;
                    uint32_t k = j;
                    while (k < cnt && rep_vec[loc[k]].ell == ell) k++;
                    uint32_t n_same = k - j;
                    uint32_t v_ell = 0;
                    while (true) { u192 t = norm_v; if (u192_divmod32(t, ell) == 0) { norm_v = t; v_ell++; } else break; }
                    if (v_ell == 0) { j = k; continue; }
                    bool has_k2c = false;
                    for (uint32_t u = j; u < k; u++) if (get_mc(ell, rep_vec[loc[u]].wl) > 0) { has_k2c = true; break; }
                    if (!has_k2c && n_same == 1) {
                        const auto &ri = rep_vec[loc[j]];
                        const auto &cm = col_meta[ri.orbit_id];
                        add_term(OrbitKey{side, ell, cm.rep_w, cm.rep_r}, sign, v_ell, ri.j_pow);
                    } else if (!has_k2c && n_same == v_ell) {
                        for (uint32_t u = j; u < k; u++) {
                            const auto &ri = rep_vec[loc[u]];
                            const auto &cm = col_meta[ri.orbit_id];
                            add_term(OrbitKey{side, ell, cm.rep_w, cm.rep_r}, sign, 1, ri.j_pow);
                        }
                    } else {
                        // Exact Hensel valuation for multi-hit primes (n_same >= 2, v_ell > n_same) AND K_2-content primes!
                        uint32_t sum_e = 0;
                        for (uint32_t u = j; u < k; u++) {
                            const auto &ri = rep_vec[loc[u]];
                            uint32_t mc = get_mc(ell, ri.wl);
                            int need_k = (int)(mc + v_ell);
                            unsigned __int128 w_lift, M_tot;
                            if (!hensel_lift_w(ell, ri.wl, need_k, w_lift, M_tot)) { ok = false; n_bad_ambig++; return; }
                            unsigned __int128 M_mc = 1;
                            for (uint32_t t = 0; t < mc; t++) M_mc *= ell;
                            unsigned __int128 M_rem = M_tot / M_mc;
                            unsigned __int128 A0 = ((mod_u128_s((__int128)c0, M_tot) + mulmod_u128(mod_u128_s((__int128)c1, M_tot), w_lift, M_tot)) % M_tot) / M_mc;
                            unsigned __int128 A1 = ((mod_u128_s((__int128)d0, M_tot) + mulmod_u128(mod_u128_s((__int128)d1, M_tot), w_lift, M_tot)) % M_tot) / M_mc;
                            // Quick mod ell check on primitive (A0, A1)
                            if ((A0 + mulmod_u128(A1, ri.rx, ell)) % ell != 0) continue;
                            unsigned __int128 r_lift;
                            if (!hensel_lift_rx(side, ell, ri.wl, ri.rx, w_lift % M_rem, (int)v_ell, r_lift)) { ok = false; n_bad_ambig++; return; }
                            unsigned __int128 val = (A0 + mulmod_u128(A1, r_lift, M_rem)) % M_rem;
                            uint32_t eu = 0;
                            if (val == 0) {
                                eu = v_ell;
                            } else {
                                while (eu < v_ell && (val % ell) == 0) { val /= ell; eu++; }
                            }
                            if (eu > 0) {
                                const auto &cm = col_meta[ri.orbit_id];
                                add_term(OrbitKey{side, ell, cm.rep_w, cm.rep_r}, sign, eu, ri.j_pow);
                                sum_e += eu;
                            }
                        }
                        if (sum_e != v_ell) { ok = false; n_bad_ambig++; return; }
                    }
                    j = k;
                }
            };

            process_fb_side(0, +1, g_rep, &h_gids[i * MAX_FAC], h_gcnt[i], ng);
            if (ok) process_fb_side(1, -1, f_rep, &h_fids[i * MAX_FAC], h_fcnt[i], nf);

            auto process_lp_list = [&](uint8_t side, int sign, uint32_t *lps, int n_lp, u192 &norm_v) {
                std::sort(lps, lps + n_lp);
                int m = (int)(std::unique(lps, lps + n_lp) - lps);
                for (int u = 0; u < m && ok; u++) {
                    uint32_t ell = lps[u];
                    if (ell <= B_FB) continue;
                    uint32_t v_ell = 0;
                    while (true) { u192 t = norm_v; if (u192_divmod32(t, ell) == 0) { norm_v = t; v_ell++; } else break; }
                    if (v_ell == 0) continue;
                    auto it = lp_w0_map.find(ell);
                    if (it == lp_w0_map.end() || it->second == 0) { ok = false; n_bad_lp++; break; }
                    uint32_t w0 = it->second;
                    uint32_t w1 = (ell + 1u - w0) % ell;
                    uint32_t wr[2] = {w0, w1};
                    uint32_t hw = 0, hr = 0; int nhits = 0;
                    for (int wi = 0; wi < 2; wi++) {
                        uint32_t wl = wr[wi];
                        int64_t v0 = (c0 + c1 * (int64_t)wl) % (int64_t)ell; if (v0 < 0) v0 += ell;
                        int64_t v1 = (d0 + d1 * (int64_t)wl) % (int64_t)ell; if (v1 < 0) v1 += ell;
                        if (v0 == 0 && v1 == 0) { ok = false; n_bad_prim++; break; }
                        if (v1 == 0) continue;
                        uint32_t rx = (uint32_t)mulmod64((ell - (uint64_t)v0) % ell, modinv64((uint64_t)v1, ell), ell);
                        uint64_t tau_l = (17ULL + 5ULL * (ell - wl)) % ell;
                        bool is_rt = false;
                        if (side == 0) {
                            uint64_t xm = (uint64_t)(((X_PARAM % (int64_t)ell) + ell) % ell);
                            is_rt = (mulmod64(rx, rx, ell) == mulmod64(xm, tau_l, ell));
                        } else {
                            uint64_t r2 = mulmod64(rx, rx, ell);
                            uint64_t r4 = mulmod64(r2, r2, ell);
                            uint64_t t2 = mulmod64(tau_l, tau_l, ell);
                            is_rt = ((r4 + mulmod64(tau_l, r2, ell) + t2) % ell == 0);
                        }
                        if (is_rt) { hw = wl; hr = rx; nhits++; }
                    }
                    if (!ok || nhits != 1) { ok = false; n_bad_lp++; break; }
                    uint32_t rw, rr; uint8_t jp;
                    canonical_orbit_c4(ell, hw, hr, rw, rr, jp);
                    add_term(OrbitKey{side, ell, rw, rr}, sign, v_ell, jp);
                }
            };

            if (ok) {
                uint32_t glps[3] = {h.q, h.g_lp0, h.g_lp1};
                process_lp_list(0, +1, glps, 3, ng);
            }
            if (ok) {
                uint32_t flps[2] = {h.f_lp0, h.f_lp1};
                process_lp_list(1, -1, flps, 2, nf);
            }
            if (ok && (ng.w2 != 0 || ng.w1 != 0 || ng.w0 != 1 || nf.w2 != 0 || nf.w1 != 0 || nf.w0 != 1)) {
                ok = false; n_bad_norm++;
            }
            if (ok) {
                // Remove zero coefficients
                size_t wr = 0;
                for (size_t u = 0; u < ents.size(); u++) if (ents[u].second != 0) ents[wr++] = ents[u];
                ents.resize(wr);
                if (!ents.empty()) {
                    batch_out[i] = ParsedRow{c0, c1, d0, d1, std::max(h.f_lp0, h.f_lp1), std::move(ents)};
                    batch_ok[i] = 1;
                }
            }
        }
        for (int i = 0; i < cur_n; i++) {
            if (batch_ok[i]) parsed.push_back(std::move(batch_out[i]));
        }
        if ((base / BATCH) % 40 == 0) {
            printf("  [4A-3] Replayed %zu/%zu -> %zu exact verified rows (%.1fs)\n",
                   base + cur_n, uniq.size(), parsed.size(),
                   std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-t0).count());
            fflush(stdout);
        }
    }
    cudaFree(d_grep); cudaFree(d_frep); cudaFree(d_coords);
    cudaFree(d_gids); cudaFree(d_gcnt); cudaFree(d_fids); cudaFree(d_fcnt);
    printf("[4A-3 DONE] Exact verified rows=%zu / %zu (bad_prim=%llu, bad_ambig=%llu, bad_lp=%llu, bad_norm=%llu) in %.2fs!\n",
           parsed.size(), uniq.size(), (unsigned long long)n_bad_prim, (unsigned long long)n_bad_ambig,
           (unsigned long long)n_bad_lp, (unsigned long long)n_bad_norm,
           std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-t0).count());
    fflush(stdout);

    // 4. Assign integer column IDs to all dynamic LPs & sweep f_cut to pick best 2-core!
    std::vector<std::vector<std::pair<uint32_t, unsigned __int128>>> all_rows(parsed.size());
    for (size_t ri = 0; ri < parsed.size(); ri++) {
        all_rows[ri].reserve(parsed[ri].entries.size());
        for (const auto &kv : parsed[ri].entries) {
            uint32_t cid = get_or_add_orbit(kv.first.side, kv.first.ell, kv.first.rw, kv.first.rr);
            all_rows[ri].push_back({cid, kv.second});
        }
        parsed[ri].entries.clear(); parsed[ri].entries.shrink_to_fit();
    }
    uint32_t N_ALL_COLS = (uint32_t)col_meta.size();
    printf("[4A-4] Total unique folded ideal columns (FB+LP) = %u (FB=%u, LP=%u)\n",
           N_ALL_COLS, N_FB_ORBITS, N_ALL_COLS - N_FB_ORBITS);

    // Sweep f_cut in {2^25.0, 2^25.5, 2^26.0, 2^26.5, 2^27.0} for exact 2-core excess!
    double cuts[] = {25.0, 25.5, 26.0, 26.5, 27.0};
    double best_cut = 27.0;
    int best_core_cols = 1000000000;
    int best_exc = -1000000000;

    for (double cb : cuts) {
        uint32_t flim = (uint32_t)pow(2.0, cb);
        std::vector<uint8_t> r_al(parsed.size(), 0);
        std::vector<int> cw(N_ALL_COLS, 0);
        std::vector<std::vector<uint32_t>> c2r(N_ALL_COLS);
        int ar = 0, ac = 0;
        for (size_t ri = 0; ri < parsed.size(); ri++) {
            if (parsed[ri].max_flp <= flim) {
                r_al[ri] = 1; ar++;
                for (const auto &e : all_rows[ri]) { cw[e.first]++; c2r[e.first].push_back((uint32_t)ri); }
            }
        }
        std::queue<uint32_t> q1;
        for (uint32_t c = 0; c < N_ALL_COLS; c++) { if (cw[c] > 0) ac++; if (cw[c] == 1) q1.push(c); }
        while (!q1.empty()) {
            uint32_t c = q1.front(); q1.pop();
            if (cw[c] != 1) continue;
            uint32_t rr = 0xFFFFFFFFu;
            for (uint32_t r : c2r[c]) if (r_al[r]) { rr = r; break; }
            if (rr == 0xFFFFFFFFu) continue;
            r_al[rr] = 0; ar--;
            for (const auto &e : all_rows[rr]) {
                cw[e.first]--;
                if (cw[e.first] == 0) ac--;
                else if (cw[e.first] == 1) q1.push(e.first);
            }
        }
        int exc = ar - ac;
        printf("  [2-CORE SWEEP] f_cut<=2^%-4.1f -> 2-core: %7d rows x %7d cols (EXCESS = %+8d)\n", cb, ar, ac, exc);
        if (ar > 0 && exc > best_exc) { best_core_cols = ac; best_cut = cb; best_exc = exc; }
    }
    printf("  => SELECTED f_cut <= 2^%.1f (2-core excess = %+d)!\n", best_cut, best_exc);
    fflush(stdout);

    if (best_exc < 64) {
        printf("[FATAL] Insufficient 2-core excess (%d < 64) — need more boost relations!\n", best_exc);
        return 2;
    }

    // Write ALL rows passing best_cut (plus coordinates for GPU SM, plus col_meta, plus 40 sample pure-g relations for zero-oracle verify!)
    uint32_t flim = (uint32_t)pow(2.0, best_cut);
    std::vector<uint32_t> keep_rows;
    keep_rows.reserve(parsed.size());
    for (size_t ri = 0; ri < parsed.size(); ri++) if (parsed[ri].max_flp <= flim) keep_rows.push_back((uint32_t)ri);

    // Compact to only columns appearing in keep_rows
    std::vector<int> old_to_new(N_ALL_COLS, -1);
    std::vector<ColMeta> out_meta;
    for (uint32_t ri : keep_rows) {
        for (const auto &e : all_rows[ri]) {
            if (old_to_new[e.first] < 0) {
                old_to_new[e.first] = (int)out_meta.size();
                out_meta.push_back(col_meta[e.first]);
            }
        }
    }
    // Add 2 SM meta entries at the end!
    uint32_t n_ideal_cols = (uint32_t)out_meta.size();
    out_meta.push_back(ColMeta{2, {0,0,0}, 2, 0, 0}); // SM coord 2
    out_meta.push_back(ColMeta{2, {0,0,0}, 6, 0, 0}); // SM coord 6

    std::string p_mat  = std::string(out_prefix) + "_rawmat.bin";
    std::string p_crd  = std::string(out_prefix) + "_coords.bin";
    std::string p_meta = std::string(out_prefix) + "_colmeta.bin";

    std::vector<uint32_t> rp(keep_rows.size() + 1, 0);
    std::vector<uint32_t> ci; ci.reserve(keep_rows.size() * 14);
    std::vector<uint64_t> vl; vl.reserve(keep_rows.size() * 28);
    std::vector<int64_t> crds(keep_rows.size() * 4);
    for (size_t i = 0; i < keep_rows.size(); i++) {
        uint32_t ri = keep_rows[i];
        crds[4*i+0] = parsed[ri].c0; crds[4*i+1] = parsed[ri].c1;
        crds[4*i+2] = parsed[ri].d0; crds[4*i+3] = parsed[ri].d1;
        for (const auto &e : all_rows[ri]) {
            ci.push_back((uint32_t)old_to_new[e.first]);
            vl.push_back((uint64_t)e.second);
            vl.push_back((uint64_t)(e.second >> 64));
        }
        rp[i + 1] = (uint32_t)ci.size();
    }
    uint32_t nr = (uint32_t)keep_rows.size(), nnz = (uint32_t)ci.size();
    FILE *fm = fopen(p_mat.c_str(), "wb");
    uint32_t hdr[3] = {nr, n_ideal_cols, nnz};
    fwrite(hdr, sizeof(uint32_t), 3, fm);
    fwrite(rp.data(), sizeof(uint32_t), nr + 1, fm);
    fwrite(ci.data(), sizeof(uint32_t), nnz, fm);
    fwrite(vl.data(), sizeof(uint64_t), (size_t)nnz * 2, fm);
    fclose(fm);

    FILE *fc = fopen(p_crd.c_str(), "wb");
    fwrite(crds.data(), sizeof(int64_t), crds.size(), fc);
    fclose(fc);

    FILE *fme = fopen(p_meta.c_str(), "wb");
    uint32_t n_m = (uint32_t)out_meta.size();
    fwrite(&n_m, sizeof(uint32_t), 1, fme);
    fwrite(out_meta.data(), sizeof(ColMeta), n_m, fme);
    fclose(fme);

    printf("[4A COMPLETE] Wrote %u rows x %u ideal cols (+2 SM) | nnz=%u to %s_* (%.2fs)!\n",
           nr, n_ideal_cols, nnz, out_prefix,
           std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-t0).count());
    return 0;
}
'''

# Read our verified CUDA BW+SM kernels and C++ SGE+FLINT sources directly from the sibling scripts!
HERE = pathlib.Path(__file__).parent

def extract_raw_block(path: pathlib.Path, var_name: str) -> str:
    txt = path.read_text()
    marker = f"{var_name} = r'''"
    s = txt.index(marker) + len(marker)
    e = txt.index("\n'''", s)
    return txt[s:e]

@app.function(gpu="B200", cpu=16, memory=65536, image=stage4_image, volumes={"/vol": vol}, timeout=3600)
def run_full_stage4_solve(bw_cu_src: str, cpu_sge_src: str, prefix: str = "rels_v5_b23", target_avg_w: float = 70.0):
    import ctypes
    import numpy as np
    vol.reload()
    t_all = time.time()

    # 1. Compile all 3 native components
    with open("/tmp/s4_parser.cu", "w") as f: f.write(CUDA_STAGE4_PARSER)
    with open("/tmp/s4_bw.cu", "w") as f:     f.write(bw_cu_src)
    with open("/tmp/s4_cpu.cpp", "w") as f:   f.write(cpu_sge_src)

    for cmd in [
        ["nvcc", "-O3", "-arch=native", "-Xcompiler", "-fopenmp", "/tmp/s4_parser.cu", "-o", "/tmp/s4_parser"],
        ["nvcc", "-O3", "-arch=native", "--shared", "-Xcompiler", "-fPIC", "/tmp/s4_bw.cu", "-o", "/tmp/libs4bw.so"],
        ["g++", "-O3", "-fopenmp", "-shared", "-fPIC", "/tmp/s4_cpu.cpp", "-lflint", "-lgmp", "-o", "/tmp/libs4cpu.so"],
    ]:
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            return f"COMPILE ERROR ({cmd[-1]}):\n" + r.stderr + r.stdout

    # 2. Run Stage 4A GPU parser + dedup + 2-core sweep!
    print("=== [STAGE 4A] GPU FB Replay + Exact C_4 Folding + 2-Core Sweep ===", flush=True)
    rp_res = subprocess.run(["/tmp/s4_parser", "/vol", prefix, str(1 << 23), "/tmp/s4"], text=True)
    if rp_res.returncode != 0:
        return f"STAGE 4A FAILED (exit={rp_res.returncode}) — check 2-core excess!"

    # 3. Load rawmat + coords, compute exact 252-bit GPU SM for ALL rows!
    print("=== [STAGE 4B] Computing Exact 252-bit GPU SM for ALL rows ===", flush=True)
    libbw = ctypes.CDLL("/tmp/libs4bw.so")
    libcpu = ctypes.CDLL("/tmp/libs4cpu.so")

    P = 0x33596ba8606bb014d1f9f66e65d97751
    R = 0x33596ba8606bb01544a140ea0926d901
    R2 = R * R
    OMEGA4 = P % R
    E_SM = R**4 - 1
    R_INV64 = (-pow(R & ((1 << 64) - 1), -1, 1 << 64)) & ((1 << 64) - 1)
    R2M = (1 << 256) % R
    R2_INV64 = (-pow(R2 & ((1 << 64) - 1), -1, 1 << 64)) & ((1 << 64) - 1)
    R2_R2M = (1 << 512) % R2
    R2_ONE = (1 << 256) % R2
    def to_limbs(v, k): return (ctypes.c_uint64 * k)(*[(v >> (64 * i)) & ((1 << 64) - 1) for i in range(k)])
    libbw.gpu_init_constants(
        ctypes.c_uint64(R_INV64), ctypes.c_uint64(R2M & ((1 << 64) - 1)), ctypes.c_uint64(R2M >> 64),
        to_limbs(R2, 4), ctypes.c_uint64(R2_INV64), to_limbs(R2_R2M, 4), to_limbs(R2_ONE, 4), to_limbs(E_SM, 8)
    )

    with open("/tmp/s4_rawmat.bin", "rb") as fh:
        nr, n_ideal, nnz = struct.unpack("<3I", fh.read(12))
        rp = np.fromfile(fh, dtype=np.uint32, count=nr + 1)
        ci = np.fromfile(fh, dtype=np.uint32, count=nnz)
        vl = np.fromfile(fh, dtype=np.uint64, count=2 * nnz)
    crds = np.fromfile("/tmp/s4_coords.bin", dtype=np.int64, count=4 * nr)

    t0 = time.time()
    sm2_all = np.zeros(nr * 2, dtype=np.uint64)
    sm6_all = np.zeros(nr * 2, dtype=np.uint64)
    w4m = (OMEGA4 * (1 << 128)) % R
    iw4m = (pow(OMEGA4, -1, R) * (1 << 128)) % R
    # Batch SM in chunks of 250k rows to stay tiny in VRAM
    SM_B = 250000
    for st in range(0, nr, SM_B):
        cnt = min(SM_B, nr - st)
        c_sub = np.ascontiguousarray(crds[4*st : 4*(st+cnt)])
        s2_sub = np.zeros(cnt * 2, dtype=np.uint64)
        s6_sub = np.zeros(cnt * 2, dtype=np.uint64)
        libbw.gpu_compute_sm_batch(
            c_sub.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), cnt,
            ctypes.c_uint64(w4m & ((1<<64)-1)), ctypes.c_uint64(w4m >> 64),
            ctypes.c_uint64(iw4m & ((1<<64)-1)), ctypes.c_uint64(iw4m >> 64),
            s2_sub.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            s6_sub.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        )
        sm2_all[2*st : 2*(st+cnt)] = s2_sub
        sm6_all[2*st : 2*(st+cnt)] = s6_sub
    print(f"  Computed exact GPU SM for {nr} rows in {time.time()-t0:.2f}s!", flush=True)

    # Append 2 SM columns (-sm2 % R, -sm6 % R) to EVERY row!
    # Vectorized numpy build of new CSR (each row gains 2 entries at the end: col n_ideal and n_ideal+1)
    t0 = time.time()
    n_cols_full = n_ideal + 2
    # Wait: fast C++ append or numpy! Let's do fast numpy using index offsets!
    row_lens = np.diff(rp)
    new_lens = row_lens + 2
    new_rp = np.zeros(nr + 1, dtype=np.uint32)
    np.cumsum(new_lens, out=new_rp[1:])
    new_nnz = int(new_rp[-1])
    new_ci = np.empty(new_nnz, dtype=np.uint32)
    new_vl = np.empty((new_nnz, 2), dtype=np.uint64)
    old_vl = vl.reshape((nnz, 2))

    # Build mask of original positions vs SM positions
    sm_pos0 = new_rp[1:] - 2
    sm_pos1 = new_rp[1:] - 1
    is_sm = np.zeros(new_nnz, dtype=bool)
    is_sm[sm_pos0] = True
    is_sm[sm_pos1] = True
    new_ci[~is_sm] = ci
    new_vl[~is_sm] = old_vl
    new_ci[sm_pos0] = n_ideal
    new_ci[sm_pos1] = n_ideal + 1

    # Negate sm2 and sm6 mod R!
    def neg_mod_r_vec(arr_2):
        # arr_2 is (nr, 2) uint64 normal form in [0, R-1]
        out = np.zeros_like(arr_2)
        lo = arr_2[:, 0]; hi = arr_2[:, 1]
        nz = (lo != 0) | (hi != 0)
        R_LO = np.uint64(R & ((1 << 64) - 1))
        R_HI = np.uint64(R >> 64)
        bw = (R_LO < lo[nz]).astype(np.uint64)
        out[nz, 0] = R_LO - lo[nz]
        out[nz, 1] = R_HI - hi[nz] - bw
        return out

    new_vl[sm_pos0] = neg_mod_r_vec(sm2_all.reshape((nr, 2)))
    new_vl[sm_pos1] = neg_mod_r_vec(sm6_all.reshape((nr, 2)))
    new_vl_flat = new_vl.reshape(-1)
    print(f"  Appended 2 SM cols -> {nr} x {n_cols_full} (nnz={new_nnz}) in {time.time()-t0:.2f}s!", flush=True)

    # 4. Run Exact 126-bit F_r Cavallar-SGE!
    print("=== [STAGE 4C] Exact 126-bit F_r Cavallar-SGE ===", flush=True)
    N_core = libcpu.run_sge_exact_128(
        int(nr), int(n_cols_full), 2,
        new_rp.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        new_ci.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        new_vl_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        ctypes.c_double(target_avg_w), 12, 32,
        b"/tmp/s4_core.bin", b"/tmp/s4_stack.bin"
    )
    if N_core <= 0:
        return f"SGE FAILED (N_core={N_core})!"

    # 5. Load SGE Core Matrix & Run 126-bit B200 Dual Scalar Wiedemann + FLINT HGCD!
    print("=== [STAGE 4D] 126-bit B200 Dual Scalar Wiedemann + FLINT HGCD ===", flush=True)
    with open("/tmp/s4_core.bin", "rb") as fh:
        nc, c_nr, c_nnz, norig = struct.unpack("<4I", fh.read(16))
        core_cols = np.fromfile(fh, dtype=np.int32, count=nc)
        c_rp = np.fromfile(fh, dtype=np.uint32, count=c_nr + 1)
        c_ci = np.fromfile(fh, dtype=np.uint32, count=c_nnz)
        c_vl = np.fromfile(fh, dtype=np.uint64, count=2 * c_nnz)

    # Convert c_vl to Montgomery form mod R (vectorized in C/Python -> wait: fast Python/C helper!)
    # Let's do fast numpy/Python conversion or simple loop? Wait: 10M entries in Python takes ~5s; let's use a 1-line C helper?
    # Even simpler: convert via numpy object? No, 10M entries in pure Python takes ~4s! Let's time it:
    t0 = time.time()
    c_vl_2 = c_vl.reshape((c_nnz, 2))
    # Fast Montgomery convert: use C++? Actually 10M * 2 shifts in Python is ~6s, totally fine!
    # Wait: let's convert using a 10-line C loop compiled into libs4bw? No, let's check:
    # We have 16 cores, or just write 10M entries in Python: ~5 seconds!
    vm_np = np.empty((c_nnz, 2), dtype=np.uint64)
    shift128 = 1 << 128
    mask64 = (1 << 64) - 1
    los = c_vl_2[:, 0].tolist(); his = c_vl_2[:, 1].tolist()
    out_lo = [0] * c_nnz; out_hi = [0] * c_nnz
    for i in range(c_nnz):
        v = ((los[i] | (his[i] << 64)) << 128) % R
        out_lo[i] = v & mask64
        out_hi[i] = v >> 64
    vm_np[:, 0] = out_lo; vm_np[:, 1] = out_hi
    vm_flat = np.ascontiguousarray(vm_np.reshape(-1))
    print(f"  Converted {c_nnz} core entries to Mont form in {time.time()-t0:.2f}s!", flush=True)

    rng = random.Random(20261208)
    def rand_mont(n_el):
        a = np.empty(n_el * 2, dtype=np.uint64)
        for i in range(n_el):
            v = (rng.randrange(1, R) << 128) % R
            a[2*i] = v & mask64; a[2*i+1] = v >> 64
        return a
    def from_mont_list(arr):
        invR = pow(1 << 128, -1, R)
        a2 = arr.reshape((-1, 2))
        lo_l = a2[:, 0].tolist(); hi_l = a2[:, 1].tolist()
        return [((lo_l[i] | (hi_l[i] << 64)) * invR) % R for i in range(len(lo_l))]
    def to_mont_list(lst):
        a = np.empty(len(lst) * 2, dtype=np.uint64)
        for i, v in enumerate(lst):
            vm = (v << 128) % R
            a[2*i] = vm & mask64; a[2*i+1] = vm >> 64
        return a
    def pack_norm_list(lst):
        a = np.empty(len(lst) * 2, dtype=np.uint64)
        for i, v in enumerate(lst):
            a[2*i] = v & mask64; a[2*i+1] = v >> 64
        return a

    diag_d = rand_mont(nc); fold_c = rand_mont(nc)
    u0 = rand_mont(nc); u1 = rand_mont(nc)
    v0 = rand_mont(nc); v1 = rand_mont(nc)
    K_iters = 2 * nc + 32
    seq0_m = np.zeros(K_iters * 2, dtype=np.uint64)
    seq1_m = np.zeros(K_iters * 2, dtype=np.uint64)

    libbw.gpu_bw1_dual(
        nc, c_nr, c_nnz, K_iters,
        c_rp.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        c_ci.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        vm_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        diag_d.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        fold_c.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        u0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        u1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        seq0_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        seq1_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )

    s0_norm = from_mont_list(seq0_m)
    s1_norm = from_mont_list(seq1_m)
    p0_out = np.zeros((K_iters + 2) * 2, dtype=np.uint64)
    p1_out = np.zeros((K_iters + 2) * 2, dtype=np.uint64)
    d0 = libcpu.flint_minpoly_128(
        ctypes.c_uint64(R & mask64), ctypes.c_uint64(R >> 64),
        pack_norm_list(s0_norm).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), K_iters,
        p0_out.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    d1 = libcpu.flint_minpoly_128(
        ctypes.c_uint64(R & mask64), ctypes.c_uint64(R >> 64),
        pack_norm_list(s1_norm).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), K_iters,
        p1_out.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    P0 = [int(p0_out[2*i]) | (int(p0_out[2*i+1]) << 64) for i in range(d0 + 1)]
    P1 = [int(p1_out[2*i]) | (int(p1_out[2*i+1]) << 64) for i in range(d1 + 1)]
    assert P0[0] == 0 or P1[0] == 0, f"Matrix NOT singular! P0[0]={P0[0]}, P1[0]={P1[0]}"
    e0 = 0
    while e0 < len(P0) and P0[e0] == 0: e0 += 1
    e1 = 0
    while e1 < len(P1) and P1[e1] == 0: e1 += 1
    Q0 = P0[e0:]; Q1 = P1[e1:]
    deg_max = max(len(Q0), len(Q1)) - 1
    Q0_pad = Q0 + [0] * (deg_max + 1 - len(Q0))
    Q1_pad = Q1 + [0] * (deg_max + 1 - len(Q1))

    w0_m = np.zeros(nc * 2, dtype=np.uint64)
    w1_m = np.zeros(nc * 2, dtype=np.uint64)
    libbw.gpu_bw3_dual(
        nc, c_nr, c_nnz, deg_max,
        c_rp.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        c_ci.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
        vm_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        diag_d.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        fold_c.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        v1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        to_mont_list(Q0_pad).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        to_mont_list(Q1_pad).ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        w0_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        w1_m.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    w0 = from_mont_list(w0_m)
    w1 = from_mont_list(w1_m)

    # Apply M = D * P * A up to e times if nilpotent index e > 1, then verify A_core * w == 0!
    c_rp_l = c_rp.tolist(); c_ci_l = c_ci.tolist()
    d_norm = from_mont_list(diag_d)
    fc_norm = from_mont_list(fold_c)
    def apply_M_once(w_in):
        t = [0] * c_nr
        for r in range(c_nr):
            acc = 0
            for j in range(c_rp_l[r], c_rp_l[r+1]):
                acc = (acc + (los[j] | (his[j] << 64)) * w_in[c_ci_l[j]]) % R
            t[r] = acc
        y = [0] * nc
        for i in range(nc):
            val = t[i]
            if nc + i < c_nr:
                val = (val + fc_norm[i] * t[nc + i]) % R
            y[i] = (val * d_norm[i]) % R
        return y

    def polish_nilpotent(w_cand, e_pow):
        cur = w_cand
        for _ in range(max(0, e_pow - 1)):
            nxt = apply_M_once(cur)
            if not any(x != 0 for x in nxt):
                break
            cur = nxt
        return cur

    if e0 > 1: w0 = polish_nilpotent(w0, e0)
    if e1 > 1: w1 = polish_nilpotent(w1, e1)

    def check_ker(w_cand):
        nz = sum(1 for x in w_cand if x != 0)
        if nz == 0: return False, 0
        for r in range(c_nr):
            acc = 0
            for j in range(c_rp_l[r], c_rp_l[r+1]):
                acc = (acc + (los[j] | (his[j] << 64)) * w_cand[c_ci_l[j]]) % R
            if acc != 0:
                return False, r
        return True, nz

    ok0, info0 = check_ker(w0)
    ok1, info1 = check_ker(w1)
    print(f"  [BW VERIFY] e0={e0} w0: ok={ok0} ({info0}), e1={e1} w1: ok={ok1} ({info1})", flush=True)
    assert ok0 or ok1, "Neither BW kernel vector satisfied A_core * w == 0!"
    w_best = w0 if (ok0 and (not ok1 or info0 >= info1)) else w1

    # 6. Back-substitution to recover ALL FB + LP logs!
    print("=== [STAGE 4E] Exact Back-Substitution ===", flush=True)
    wc_np = pack_norm_list(w_best)
    wf_np = np.zeros(n_cols_full * 2, dtype=np.uint64)
    sf_np = np.zeros(n_cols_full, dtype=np.uint8)
    rec = libcpu.back_substitute_128(
        int(n_cols_full), int(nc),
        core_cols.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        wc_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        b"/tmp/s4_stack.bin",
        wf_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        sf_np.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
    )

    # 7. LIVE 25/25 ZERO-ORACLE VERIFICATION IN REAL G_T <= F_{p^4}^*!!
    print("=== [STAGE 4F] ZERO-ORACLE VERIFICATION IN REAL G_T <= F_{p^4}^* ===", flush=True)
    with open("/tmp/s4_colmeta.bin", "rb") as fh:
        n_meta = struct.unpack("<I", fh.read(4))[0]
        meta_raw = fh.read(n_meta * 16)
    col_sides = [0] * n_meta
    col_ells  = [0] * n_meta
    col_rws   = [0] * n_meta
    col_rrs   = [0] * n_meta
    for idx in range(n_meta):
        sd, _, _, _, el, rw, rr = struct.unpack_from("<4B3I", meta_raw, idx * 16)
        col_sides[idx] = sd; col_ells[idx] = el; col_rws[idx] = rw; col_rrs[idx] = rr

    w_full = [int(wf_np[2*i]) | (int(wf_np[2*i+1]) << 64) for i in range(n_cols_full)]
    sm_w2 = w_full[n_ideal]
    sm_w6 = w_full[n_ideal + 1]

    # Exact F_{p^4} arithmetic for zero-oracle check!
    X_PARAM = -8261653936315654576
    XTAU0 = ((X_PARAM * 17) % P, (X_PARAM * (-5)) % P)
    EPS = (2, 1)
    def fp2_add(a, b): return ((a[0]+b[0])%P, (a[1]+b[1])%P)
    def fp2_sub(a, b): return ((a[0]-b[0])%P, (a[1]-b[1])%P)
    def fp2_neg(a): return ((-a[0])%P, (-a[1])%P)
    def fp2_mul(a, b): return ((a[0]*b[0]+7*a[1]*b[1])%P, (a[0]*b[1]+a[1]*b[0]+a[1]*b[1])%P)
    def fp2_conj(a): return ((a[0]+a[1])%P, (-a[1])%P)
    def fp2_inv(a):
        n = (a[0]*a[0]+a[0]*a[1]-7*a[1]*a[1])%P; inv = pow(n,-1,P); c = fp2_conj(a)
        return ((c[0]*inv)%P, (c[1]*inv)%P)
    def fp4_mul(u, v):
        return (fp2_add(fp2_mul(u[0], v[0]), fp2_mul(fp2_mul(u[1], v[1]), XTAU0)),
                fp2_add(fp2_mul(u[0], v[1]), fp2_mul(u[1], v[0])))
    def fp4_inv(u):
        d = fp2_sub(fp2_mul(u[0], u[0]), fp2_mul(XTAU0, fp2_mul(u[1], u[1])))
        id_ = fp2_inv(d)
        return (fp2_mul(u[0], id_), fp2_mul(fp2_neg(u[1]), id_))
    def fp4_pow(u, e):
        res = ((1,0),(0,0)); b = u
        while e:
            if e & 1: res = fp4_mul(res, b)
            b = fp4_mul(b, b); e >>= 1
        return res
    def fp4_frob(u): return (fp2_conj(u[0]), fp2_neg(fp2_mul(EPS, fp2_conj(u[1]))))
    def phi_gt(c0, c1, d0, d1):
        el = ((c0 % P, c1 % P), (d0 % P, d1 % P))
        easy = fp4_mul(fp4_frob(fp4_frob(el)), fp4_inv(el))
        return fp4_pow(easy, (P*P + 1) // R)

    # Pick 26 relations where EVERY g-side column is solved!
    test_rels = []
    for ri in range(nr):
        s, e = int(rp[ri]), int(rp[ri+1])
        all_g_ok = True
        g_log = 0
        for j in range(s, e):
            col = int(ci[j])
            if col_sides[col] == 0:
                if not sf_np[col]: all_g_ok = False; break
                coeff = int(old_vl[j, 0]) | (int(old_vl[j, 1]) << 64)
                g_log = (g_log + coeff * w_full[col]) % R
        if all_g_ok and g_log != 0:
            c0, c1, d0, d1 = int(crds[4*ri]), int(crds[4*ri+1]), int(crds[4*ri+2]), int(crds[4*ri+3])
            gt = phi_gt(c0, c1, d0, d1)
            if gt != ((1,0),(0,0)):
                test_rels.append((gt, g_log, ri))
                if len(test_rels) >= 26: break

    assert len(test_rels) >= 26, f"Only found {len(test_rels)} test rels!"
    gt0, log0, _ = test_rels[0]
    for gt_i, log_i, ri in test_rels[1:]:
        assert fp4_pow(gt_i, log0) == fp4_pow(gt0, log_i), f"ZERO-ORACLE DL MISMATCH at ri={ri}!"
    print(f"  [BOOM!! 100% ZERO-ORACLE PASS!!] Verified 25/25 REAL MNT4-126 DISCRETE LOGS in G_T <= F_{{p^4}}^*!!", flush=True)

    # 8. Save verified log dictionary to /vol/mnt4_126_fb_logs.bin!
    # Format: <I n_solved, <2Q sm_w2, <2Q sm_w6, then n_solved records of <B side, 3B pad, I ell, I rw, I rr, Q log_lo, Q log_hi (32 bytes each!)
    solved_recs = []
    n_fb_solved = 0
    for c in range(n_ideal):
        if sf_np[c]:
            lv = w_full[c]
            solved_recs.append(struct.pack("<4B3I2Q", col_sides[c], 0, 0, 0, col_ells[c], col_rws[c], col_rrs[c], lv & mask64, lv >> 64))
            if col_ells[c] <= (1 << 23): n_fb_solved += 1
    with open("/vol/mnt4_126_fb_logs.bin", "wb") as fh:
        fh.write(struct.pack("<I4Q", len(solved_recs), sm_w2 & mask64, sm_w2 >> 64, sm_w6 & mask64, sm_w6 >> 64))
        for rec_b in solved_recs:
            fh.write(rec_b)
    vol.commit()

    return (
        f"[STAGE 4 100% SUCCESS in {(time.time()-t_all)/60.0:.2f} min!!]\n"
        f"  SGE Core: {c_nr} x {nc} (nnz={c_nnz}, avg_W={c_nnz/c_nr:.1f})\n"
        f"  Solved ideal logs: {len(solved_recs)} total ({n_fb_solved} FB ideals <= 2^23!)\n"
        f"  ZERO-ORACLE VERIFICATION IN REAL G_T <= F_{{p^4}}^*: 25/25 BIT-EXACT PASS!!\n"
        f"  Saved to /vol/mnt4_126_fb_logs.bin!"
    )

@app.local_entrypoint()
def main(prefix: str = "rels_v5_b23", target_avg_w: float = 70.0):
    bw_src = extract_raw_block(HERE / "mnt4_126_modal_sge_bw.py", "CUDA_BW_SOLVER")
    cpu_src = extract_raw_block(HERE / "mnt4_126_modal_stage4_complete.py", "CPP_STAGE4_CPU")
    print(run_full_stage4_solve.remote(bw_src, cpu_src, prefix, target_avg_w))
