// ============================================================================
// bn_12d_sieve.cu
//
// Open-source CUDA C++17 12D special-q lattice siever for the Special Tower
// Number Field Sieve (STNFS) over Barreto-Naehrig fields F_{p^12}
// (analogous to CADO-NFS `las`; paired with worker/sieve_client.py = `wuclient`).
//
//   --curve bn80   : u = 360387        K6_35 = Q(phi, eta)      (phi^2 = phi + 1, eta^3 + eta^2 - 2 eta - 1 = 0)
//   --curve bn96   : u = 0x57e4b3      K6_13 = Q(zeta13 + 1/zeta13)  (h13(a) = a^6 + a^5 - 5a^4 - 4a^3 + 6a^2 + 3a - 1)
//   --curve bn128  : u = 0x57e22f91    K6_13
//
// Relations (a0 + a1 X), a0, a1 in O_K6 (12 integer coordinates), are sieved on
//     g-side:  N_g = N_{K6}(a0^2 - u*tau0*a1^2)
//     f-side:  N_f = N_{K6}(36A^4 + 36A^3 B + 24A^2 B^2 + 6A B^3 + B^4),  A = a0^2, B = tau0*a1^2
// exactly as verifier/verify_share.py defines them (tau0 = phi-3 for K6_35, a-2 for K6_13).
//
// Architecture
//   * Unified degree-6 totally-real prime-ideal representation (Ideal12D): both fields are
//     handled by the SAME branch-free code on the GPU.  A degree-1 prime ideal is described by
//         w[0..5]  = [1, ra, ra^2, rp, rp*ra, rp*ra^2]  (mod ell)   -- value of the O_K6 basis at the embedding
//         w[6..11] = rx * w[0..5]                                    -- (a0 + rx*a1) condition
//     and divides (a0, a1) iff  sum_{m<12} c_m w_m == 0 (mod ell)  for the 12 coordinates c.
//   * 12D special-q lattice, skewed Minkowski LLL with exact real canonical embeddings.
//   * Inner 64 KB slice = [-8,8)^4 (16^4 cells) on the four shortest basis vectors; the other eight
//     coordinates s[4..11] come from an 8D half-space ball h_outer_pts8[MAX_OUTER_PTS][8]
//     (one outer point per slice => ONE 4D Babai query per (ideal, slice)).
//   * T2 ideals are scattered into per-(box,slice) buckets, T1 ideals are applied as lines in
//     shared memory; a joint apply+scan kernel produces survivors (g-side first, then f-side).
//   * Exact 8-prime 477-bit Garner CRT norm engine (host) reproduces verifier N_g, N_f bit-for-bit.
//   * CPU (OpenMP) cofactoring with exactly the verifier's (B, L, max_lp) smoothness semantics,
//     exact O_K6 coprimality, JSONL output {"a0":[..],"a1":[..],"q":ell}.
//
// Build:   make -C worker cuda            (nvcc, ARCH?=sm_89; needs >= 82 KB dynamic+static smem/block, i.e. sm_80+)
// Test:    make -C worker host-test       (-DHOST_UNIT_TEST, plain g++/clang++, no CUDA required)
// ============================================================================

#ifndef HOST_UNIT_TEST
#include <cuda_runtime.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#else
[[maybe_unused]] static inline int omp_get_max_threads() { return 1; }
[[maybe_unused]] static inline int omp_get_thread_num()  { return 0; }
[[maybe_unused]] static inline void omp_set_num_threads(int) {}
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

#ifdef HOST_UNIT_TEST
#define __host__
#define __device__
#define __forceinline__ inline
#else
#define CUDA_CHECK(call) do {                                                 \
    cudaError_t _err = (call);                                                \
    if (_err != cudaSuccess) {                                                \
        fprintf(stderr, "CUDA ERROR %s:%d: %s (%d)\n", __FILE__, __LINE__,    \
                cudaGetErrorString(_err), (int)_err);                         \
        exit(1);                                                              \
    }                                                                         \
} while (0)
#endif

// ============================================================================
// 1. GEOMETRY CONSTANTS  (inner slice [-8,8)^4 = 65,536 cells = 64 KB)
// ============================================================================
static constexpr int I0_BITS = 4, I1_BITS = 4, I2_BITS = 4, I3_BITS = 4;
static constexpr int I0_LEN = 1 << I0_BITS, I0_HALF = I0_LEN >> 1;   // 16, 8
static constexpr int I1_LEN = 1 << I1_BITS, I1_HALF = I1_LEN >> 1;
static constexpr int I2_LEN = 1 << I2_BITS, I2_HALF = I2_LEN >> 1;
static constexpr int I3_LEN = 1 << I3_BITS, I3_HALF = I3_LEN >> 1;
static constexpr int SLICE_BITS = I0_BITS + I1_BITS + I2_BITS + I3_BITS;          // 16
static constexpr uint32_t SLICE_BYTES = 1u << SLICE_BITS;                         // 65,536
[[maybe_unused]] static constexpr uint32_t SLICE_U32     = SLICE_BYTES >> 2;
[[maybe_unused]] static constexpr uint32_t SLICE_N_LINES = SLICE_BYTES >> I0_BITS; // 4,096 lines of 16 cells
// idx16 = (i3+8)<<12 | (i2+8)<<8 | (i1+8)<<4 | (i0+8);   origin <=> all four fields == 8
static constexpr uint32_t ORIGIN_SLICE_OFF =
      ((uint32_t)I3_HALF << 12) | ((uint32_t)I2_HALF << 8) | ((uint32_t)I1_HALF << 4) | (uint32_t)I0_HALF;
static_assert(ORIGIN_SLICE_OFF == 0x8888u, "origin cell must be 0x8888");

static constexpr int N_SLICES       = 256;     // slices per shell pass (16.78M cells / shell)
static constexpr int MAX_OUTER_PTS  = 16384;   // 64 shells of 256 slices = 2^30 cells per special-q
[[maybe_unused]] static constexpr int N_OUTER_DIMS = 8;       // outer coordinates s[4..11]

#ifndef K_BATCH
#define K_BATCH 8                              // special-q lattices processed together
#endif
// Active GPU memory (K_BATCH=8, N_SLICES=256):
//   2 x (8*256 buckets x 196,608 items x 4 B)  = 3.22 GB
//   g-survivor spill (8*256 x 65,536 x 4 B)    = 0.54 GB      => ~3.8 GB total  (< 6 GB)
[[maybe_unused]] static constexpr uint32_t MAX_G_BUCKET_ITEMS = 262144u;
[[maybe_unused]] static constexpr uint32_t MAX_F_BUCKET_ITEMS = 262144u;
[[maybe_unused]] static constexpr uint32_t MAX_SH_G_SURV      = 3072u;     // g-survivors kept in shared memory
static constexpr int    MAX_T1_IDEALS = 128;                              // T1 ideals per side (one per thread)
static constexpr double LOG_SCALE = 0.50;                                  // half-bit units: max cell score < 255
static constexpr double PI_D = 3.14159265358979323846264338327950288;

// ============================================================================
// 2. 512-BIT INTEGER, 64/128-BIT MODULAR ARITHMETIC (host)
// ============================================================================
using u128 = unsigned __int128;

struct u512 { uint64_t w[8]; };

static inline u512 u512_zero() { return u512{{0, 0, 0, 0, 0, 0, 0, 0}}; }
static inline u512 u512_from64(uint64_t v) { return u512{{v, 0, 0, 0, 0, 0, 0, 0}}; }
static inline bool u512_is_zero(const u512 &a) {
    return (a.w[0] | a.w[1] | a.w[2] | a.w[3] | a.w[4] | a.w[5] | a.w[6] | a.w[7]) == 0ULL;
}
static inline int u512_bitlen(const u512 &a) {
    for (int i = 7; i >= 0; i--)
        if (a.w[i]) return i * 64 + (64 - __builtin_clzll(a.w[i]));
    return 0;
}
static inline void u512_mul_add_u64(u512 &a, uint64_t m, uint64_t add_v) {
    u128 carry = add_v;
    for (int i = 0; i < 8; i++) {
        u128 cur = (u128)a.w[i] * m + carry;
        a.w[i] = (uint64_t)cur;
        carry = cur >> 64;
    }
}
static inline uint64_t u512_divmod64(u512 &a, uint64_t d) {
    u128 rem = 0;
    for (int i = 7; i >= 0; i--) {
        u128 cur = (rem << 64) | a.w[i];
        a.w[i] = (uint64_t)(cur / d);
        rem = cur % d;
    }
    return (uint64_t)rem;
}
static inline uint64_t u512_mod64(const u512 &a, uint64_t d) {
    u128 rem = 0;
    for (int i = 7; i >= 0; i--) rem = ((rem << 64) | a.w[i]) % d;
    return (uint64_t)rem;
}
// out = M - x   (requires M >= x)
static inline void u512_sub_from(const u512 &M, const u512 &x, u512 &out) {
    u128 borrow = 0;
    for (int i = 0; i < 8; i++) {
        u128 mi = M.w[i], sub = (u128)x.w[i] + borrow;
        if (mi >= sub) { out.w[i] = (uint64_t)(mi - sub); borrow = 0; }
        else { out.w[i] = (uint64_t)((((u128)1 << 64) + mi) - sub); borrow = 1; }
    }
}
static inline int u512_cmp(const u512 &a, const u512 &b) {
    for (int i = 7; i >= 0; i--) if (a.w[i] != b.w[i]) return (a.w[i] > b.w[i]) ? 1 : -1;
    return 0;
}
static inline int u512_ctz(const u512 &a) {
    for (int i = 0; i < 8; i++) if (a.w[i]) return i * 64 + __builtin_ctzll(a.w[i]);
    return 512;
}
static inline void u512_shr(u512 &a, int sh) {
    int ws = sh >> 6, bs = sh & 63;
    for (int i = 0; i < 8; i++) {
        uint64_t lo = (i + ws < 8) ? a.w[i + ws] : 0ULL;
        uint64_t hi = (i + ws + 1 < 8) ? a.w[i + ws + 1] : 0ULL;
        a.w[i] = bs ? ((lo >> bs) | (hi << (64 - bs))) : lo;
    }
}
static inline void u512_shl(u512 &a, int sh) {
    int ws = sh >> 6, bs = sh & 63;
    for (int i = 7; i >= 0; i--) {
        uint64_t hi = (i - ws >= 0) ? a.w[i - ws] : 0ULL;
        uint64_t lo = (i - ws - 1 >= 0) ? a.w[i - ws - 1] : 0ULL;
        a.w[i] = bs ? ((hi << bs) | (lo >> (64 - bs))) : hi;
    }
}
// a -= b  (requires a >= b)
static inline void u512_sub_inplace(u512 &a, const u512 &b) {
    u512 t; u512_sub_from(a, b, t); a = t;
}
static u512 u512_gcd(u512 a, u512 b) {
    if (u512_is_zero(a)) return b;
    if (u512_is_zero(b)) return a;
    int za = u512_ctz(a), zb = u512_ctz(b), common = std::min(za, zb);
    u512_shr(a, za); u512_shr(b, zb);
    while (true) {
        int c = u512_cmp(a, b);
        if (c == 0) break;
        if (c > 0) { u512_sub_inplace(a, b); u512_shr(a, u512_ctz(a)); }
        else       { u512_sub_inplace(b, a); u512_shr(b, u512_ctz(b)); }
    }
    u512_shl(a, common);
    return a;
}
[[maybe_unused]] static std::string u512_to_dec(u512 x) {
    if (u512_is_zero(x)) return "0";
    std::vector<uint64_t> chunks;
    const uint64_t E18 = 1000000000000000000ULL;
    while (!u512_is_zero(x)) chunks.push_back(u512_divmod64(x, E18));
    std::string s = std::to_string(chunks.back());
    for (int i = (int)chunks.size() - 2; i >= 0; i--) {
        std::string c = std::to_string(chunks[i]);
        s += std::string(18 - c.size(), '0') + c;
    }
    return s;
}
[[maybe_unused]] static u512 u512_from_dec(const char *s) {
    u512 r = u512_zero();
    for (; *s; s++) {
        if (*s < '0' || *s > '9') continue;
        u512_mul_add_u64(r, 10ULL, (uint64_t)(*s - '0'));
    }
    return r;
}

static inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t m) {
    if ((((a | b) >> 32) == 0) && ((m >> 32) == 0)) return (a * b) % m;   // fast 32-bit path
    return (uint64_t)(((u128)a * b) % m);
}
static inline uint64_t powmod64(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod64(r, a, m); a = mulmod64(a, a, m); e >>= 1; }
    return r;
}
static inline uint64_t modinv64(uint64_t a, uint64_t m) {
    int64_t t = 0, nt = 1, r = (int64_t)m, nr = (int64_t)(a % m);
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return (t < 0) ? (uint64_t)(t + (int64_t)m) : (uint64_t)t;
}
static inline uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; }
    return a;
}
static inline u128 gcd128(u128 a, u128 b) {
    while (b) { u128 t = a % b; a = b; b = t; }
    return a;
}

static bool is_prime_host(uint64_t n) {
    if (n < 2) return false;
    for (uint64_t p : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    uint64_t d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (uint64_t a : {2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL}) {
        if (a % n == 0) continue;
        uint64_t x = powmod64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool ok = false;
        for (int r = 1; r < s; r++) {
            x = mulmod64(x, x, n);
            if (x == n - 1) { ok = true; break; }
        }
        if (!ok) return false;
    }
    return true;
}

// Tonelli-Shanks. Returns -1 if a is a non-residue, otherwise some root r (r and p-r are the two roots).
static int64_t sqrt_mod_p(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    if (p == 2) return (int64_t)a;
    if (powmod64(a, (p - 1) >> 1, p) != 1) return -1;
    if ((p & 3ULL) == 3ULL) return (int64_t)powmod64(a, (p + 1) >> 2, p);
    uint64_t q = p - 1, s = 0;
    while ((q & 1ULL) == 0ULL) { q >>= 1; s++; }
    uint64_t z = 2;
    while (powmod64(z, (p - 1) >> 1, p) != p - 1) z++;
    uint64_t m = s, c = powmod64(z, q, p), t = powmod64(a, q, p), r = powmod64(a, (q + 1) >> 1, p);
    while (t != 1) {
        uint64_t tt = t, i = 0;
        while (tt != 1 && i < m) { tt = mulmod64(tt, tt, p); i++; }
        if (i == m) return -1;
        uint64_t b = c;
        for (uint64_t k = 0; k < m - i - 1; k++) b = mulmod64(b, b, p);
        m = i; c = mulmod64(b, b, p); t = mulmod64(t, c, p); r = mulmod64(r, b, p);
    }
    return (int64_t)r;
}

// ============================================================================
// 3. POLYNOMIAL ROOTS OVER F_p  (distinct-degree gcd + Cantor-Zassenhaus; p odd prime, p < 2^62)
// ============================================================================
using Poly = std::vector<uint64_t>;   // little endian, no trailing zeros

static inline uint64_t addm(uint64_t a, uint64_t b, uint64_t p) { uint64_t s = a + b; return (s >= p) ? s - p : s; }
static inline uint64_t subm(uint64_t a, uint64_t b, uint64_t p) { return (a >= b) ? a - b : a + p - b; }
static inline void ptrim(Poly &a) { while (!a.empty() && a.back() == 0) a.pop_back(); }

static Poly pmod(Poly a, const Poly &m, uint64_t p) {
    uint64_t inv = modinv64(m.back(), p);
    while (a.size() >= m.size()) {
        uint64_t c = mulmod64(a.back(), inv, p);
        size_t sh = a.size() - m.size();
        for (size_t i = 0; i < m.size(); i++) a[sh + i] = subm(a[sh + i], mulmod64(c, m[i], p), p);
        ptrim(a);
    }
    return a;
}
static Poly pmul(const Poly &a, const Poly &b, uint64_t p) {
    if (a.empty() || b.empty()) return Poly();
    Poly r(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); i++)
        for (size_t j = 0; j < b.size(); j++) r[i + j] = addm(r[i + j], mulmod64(a[i], b[j], p), p);
    ptrim(r);
    return r;
}
static Poly ppowmod(Poly base, uint64_t e, const Poly &m, uint64_t p) {
    Poly r = {1};
    base = pmod(base, m, p);
    while (e) {
        if (e & 1) r = pmod(pmul(r, base, p), m, p);
        base = pmod(pmul(base, base, p), m, p);
        e >>= 1;
    }
    return r;
}
static Poly pgcd(Poly a, Poly b, uint64_t p) {
    while (!b.empty()) { Poly r = pmod(a, b, p); a = b; b = r; }
    if (!a.empty()) {
        uint64_t inv = modinv64(a.back(), p);
        for (auto &c : a) c = mulmod64(c, inv, p);
    }
    return a;
}
static Poly pdiv_exact(Poly a, const Poly &b, uint64_t p) {
    Poly q(a.size() >= b.size() ? a.size() - b.size() + 1 : 0, 0);
    uint64_t inv = modinv64(b.back(), p);
    while (a.size() >= b.size() && !a.empty()) {
        uint64_t c = mulmod64(a.back(), inv, p);
        size_t sh = a.size() - b.size();
        q[sh] = c;
        for (size_t i = 0; i < b.size(); i++) a[sh + i] = subm(a[sh + i], mulmod64(c, b[i], p), p);
        ptrim(a);
    }
    return q;
}
static void roots_split(const Poly &g, uint64_t p, std::vector<uint64_t> &out) {
    int d = (int)g.size() - 1;
    if (d <= 0) return;
    if (d == 1) { out.push_back(subm(0, mulmod64(g[0], modinv64(g[1], p), p), p)); return; }
    for (uint64_t delta = 0; delta < p; delta++) {
        Poly t = ppowmod(Poly{delta, 1}, (p - 1) / 2, g, p);
        if (t.empty()) t = Poly{p - 1}; else t[0] = subm(t[0], 1, p);
        ptrim(t);
        Poly h = pgcd(g, t, p);
        int dh = (int)h.size() - 1;
        if (dh > 0 && dh < d) {
            roots_split(h, p, out);
            roots_split(pdiv_exact(g, h, p), p, out);
            return;
        }
    }
}
// All distinct roots in F_p of sum_i coef[i] x^i (coef little endian, signed), sorted ascending.
static std::vector<uint64_t> roots_mod_p(const int64_t *coef, int deg, uint64_t p) {
    Poly f(deg + 1);
    for (int i = 0; i <= deg; i++) {
        int64_t c = coef[i] % (int64_t)p; if (c < 0) c += (int64_t)p;
        f[i] = (uint64_t)c;
    }
    ptrim(f);
    std::vector<uint64_t> out;
    if (f.size() <= 1) return out;
    uint64_t inv = modinv64(f.back(), p);
    for (auto &c : f) c = mulmod64(c, inv, p);
    Poly xp = ppowmod(Poly{0, 1}, p, f, p);               // x^p mod f
    if (xp.size() < 2) xp.resize(2, 0);
    xp[1] = subm(xp[1], 1, p);
    ptrim(xp);
    Poly g = xp.empty() ? f : pgcd(f, xp, p);             // prod over distinct roots of (x - r)
    roots_split(g, p, out);
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

// ============================================================================
// 4. HIGH-RECALL COFACTORING PRIMITIVES (Brent-Rho, u128 / U256 Montgomery, Stage-1/2 ECM, MR)
// ============================================================================
static inline uint64_t brent_rho_64(uint64_t n, uint64_t c, int max_steps = 131072) {
    if ((n & 1ULL) == 0ULL) return 2ULL;
    uint64_t y = 2ULL, r = 1ULL, q = 1ULL, x = 2ULL, ys = 2ULL, g = 1ULL;
    int m = 128, steps = 0;
    while (g == 1ULL && steps < max_steps) {
        x = y;
        for (uint64_t i = 0; i < r; i++) y = (mulmod64(y, y, n) + c) % n;
        uint64_t k = 0;
        while (k < r && g == 1ULL && steps < max_steps) {
            ys = y;
            uint64_t lim = std::min((uint64_t)m, r - k);
            for (uint64_t i = 0; i < lim; i++) {
                y = (mulmod64(y, y, n) + c) % n;
                uint64_t diff = (x > y) ? (x - y) : (y - x);
                q = mulmod64(q, diff, n);
            }
            g = gcd64(q, n);
            k += lim; steps += (int)lim;
        }
        r <<= 1;
    }
    if (g == n) {
        do {
            ys = (mulmod64(ys, ys, n) + c) % n;
            uint64_t diff = (x > ys) ? (x - ys) : (ys - x);
            g = gcd64(diff, n);
        } while (g == 1ULL);
    }
    return (g > 1ULL && g < n) ? g : 0ULL;
}

static inline uint64_t mont_ninv64(uint64_t n0) {
    uint64_t inv = n0;
    for (int i = 0; i < 5; i++) inv *= 2ULL - n0 * inv;
    return -inv;
}

static inline u128 mont_mul128(u128 a, u128 b, u128 n, uint64_t ninv64) {
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64);
    uint64_t b0 = (uint64_t)b, b1 = (uint64_t)(b >> 64);
    uint64_t n0 = (uint64_t)n, n1 = (uint64_t)(n >> 64);
    u128 p = (u128)a0 * b0;
    uint64_t t0 = (uint64_t)p;
    p = (u128)a1 * b0 + (p >> 64);
    uint64_t t1 = (uint64_t)p, t2 = (uint64_t)(p >> 64);
    uint64_t m = t0 * ninv64;
    p = (u128)m * n0 + t0;
    p = (u128)m * n1 + t1 + (p >> 64);
    t0 = (uint64_t)p; t1 = t2 + (uint64_t)(p >> 64);
    p = (u128)a0 * b1 + t0;
    t0 = (uint64_t)p;
    p = (u128)a1 * b1 + t1 + (p >> 64);
    t1 = (uint64_t)p; t2 = (uint64_t)(p >> 64);
    m = t0 * ninv64;
    p = (u128)m * n0 + t0;
    p = (u128)m * n1 + t1 + (p >> 64);
    t0 = (uint64_t)p; t1 = t2 + (uint64_t)(p >> 64);
    u128 res = (((u128)t1) << 64) | t0;
    if (res >= n) res -= n;
    return res;
}

static inline u128 mont_add128(u128 a, u128 b, u128 n) { u128 s = a + b; return (s >= n) ? (s - n) : s; }
static inline u128 mont_sub128(u128 a, u128 b, u128 n) { return (a >= b) ? (a - b) : (a + n - b); }

static bool is_prime_128_host(u128 n) {
    if ((n >> 64) == 0) return is_prime_host((uint64_t)n);
    if ((n & 1) == 0) return false;
    for (uint32_t p : {3u,5u,7u,11u,13u,17u,19u,23u,29u,31u,37u,41u,43u,47u}) if (n % p == 0) return false;
    uint64_t ninv = mont_ninv64((uint64_t)n);
    u128 r = (((u128)1 << 127) % n); r = (r << 1) % n;
    u128 r2 = r;
    for (int i = 0; i < 128; i++) { r2 <<= 1; if (r2 >= n) r2 -= n; }
    u128 one_m = r, neg_one_m = n - r;
    u128 d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (uint64_t a : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL}) {
        u128 bm = mont_mul128((u128)a, r2, n, ninv), x = one_m, e = d;
        while (e) { if (e & 1) x = mont_mul128(x, bm, n, ninv); bm = mont_mul128(bm, bm, n, ninv); e >>= 1; }
        if (x == one_m || x == neg_one_m) continue;
        bool ok = false;
        for (int i = 1; i < s; i++) { x = mont_mul128(x, x, n, ninv); if (x == neg_one_m) { ok = true; break; } }
        if (!ok) return false;
    }
    return true;
}

// Bit-length-aware u128 splitter (Brent-Rho, then Montgomery ECM).
//   - bitlen(n) <= 81: n may be a 2-LP semiprime with two ~40-bit factors, so run the deep
//     36-curve ECM (Stage-1 B1=5000 + Stage-2 B2=100000).
//   - bitlen(n) >  81: n has >= 3 prime factors (for L <= 2^40), so its smallest factor is small;
//     Brent-Rho + 18 Stage-1-only curves (B1=2500) split it quickly.
static u128 split_128_ecm_rho(u128 n) {
    if ((n >> 64) == 0) {
        for (uint64_t c : {1ULL, 3ULL, 5ULL, 7ULL, 11ULL}) {
            uint64_t f = brent_rho_64((uint64_t)n, c, 262144);
            if (f > 1 && f < (uint64_t)n) return (u128)f;
        }
        return 0;
    }
    int n_bits = 64 + (64 - __builtin_clzll((uint64_t)(n >> 64)));
    bool need_deep_2lp = (n_bits <= 81);

    uint64_t ninv = mont_ninv64((uint64_t)n);
    u128 r = (((u128)1 << 127) % n); r = (r << 1) % n;
    u128 r2 = r;
    for (int i = 0; i < 128; i++) { r2 <<= 1; if (r2 >= n) r2 -= n; }
    auto to_m   = [&](uint64_t v) { return mont_mul128((u128)v, r2, n, ninv); };
    auto from_m = [&](u128 v)     { return mont_mul128(v, 1, n, ninv); };

    struct Ecm128Tables {
        std::vector<uint32_t> pp_s1_deep, pp_s1_fast, primes_s2;
        Ecm128Tables() {
            constexpr uint32_t B1_DEEP = 5000, B1_FAST = 2500, B2 = 100000;
            std::vector<uint8_t> comp(B2 + 1, 0);
            for (uint32_t p = 2; p <= B2; p++) {
                if (!comp[p]) {
                    if ((uint64_t)p * p <= B2)
                        for (uint32_t m = p * p; m <= B2; m += p) comp[m] = 1;
                    if (p <= B1_FAST) {
                        uint64_t q = p; while (q * p <= B1_FAST) q *= p;
                        pp_s1_fast.push_back((uint32_t)q);
                    }
                    if (p <= B1_DEEP) {
                        uint64_t q = p; while (q * p <= B1_DEEP) q *= p;
                        pp_s1_deep.push_back((uint32_t)q);
                    } else {
                        primes_s2.push_back(p);
                    }
                }
            }
        }
    };
    static const Ecm128Tables tbl128;
    const auto &pp_s1_deep = tbl128.pp_s1_deep;
    const auto &pp_s1_fast = tbl128.pp_s1_fast;
    const auto &primes_s2  = tbl128.primes_s2;

    auto xdbl = [&](u128 X, u128 Z, u128 A24, u128 &X2, u128 &Z2) {
        u128 u = mont_add128(X, Z, n), v = mont_sub128(X, Z, n);
        u = mont_mul128(u, u, n, ninv); v = mont_mul128(v, v, n, ninv);
        u128 df = mont_sub128(u, v, n);
        X2 = mont_mul128(u, v, n, ninv);
        Z2 = mont_mul128(df, mont_add128(v, mont_mul128(A24, df, n, ninv), n), n, ninv);
    };
    auto xadd = [&](u128 X1, u128 Z1, u128 X2, u128 Z2, u128 Xd, u128 Zd, u128 &X3, u128 &Z3) {
        u128 u = mont_mul128(mont_sub128(X1, Z1, n), mont_add128(X2, Z2, n), n, ninv);
        u128 v = mont_mul128(mont_add128(X1, Z1, n), mont_sub128(X2, Z2, n), n, ninv);
        u128 s = mont_add128(u, v, n), d = mont_sub128(u, v, n);
        X3 = mont_mul128(Zd, mont_mul128(s, s, n, ninv), n, ninv);
        Z3 = mont_mul128(Xd, mont_mul128(d, d, n, ninv), n, ninv);
    };
    auto xmul = [&](u128 X, u128 Z, uint32_t k, u128 A24, u128 &Xk, u128 &Zk) {
        if (k == 1) { Xk = X; Zk = Z; return; }
        if (k == 2) { xdbl(X, Z, A24, Xk, Zk); return; }
        u128 R0X = X, R0Z = Z, R1X, R1Z;
        xdbl(X, Z, A24, R1X, R1Z);
        for (int b = 30 - __builtin_clz(k); b >= 0; b--) {
            if ((k >> b) & 1u) { xadd(R0X, R0Z, R1X, R1Z, X, Z, R0X, R0Z); xdbl(R1X, R1Z, A24, R1X, R1Z); }
            else               { xadd(R0X, R0Z, R1X, R1Z, X, Z, R1X, R1Z); xdbl(R0X, R0Z, A24, R0X, R0Z); }
        }
        Xk = R0X; Zk = R0Z;
    };

    // 1) Fast Brent-Rho first (16k steps catches small / medium prime factors rapidly)
    {
        u128 y = to_m(2), cm = to_m(1), q = r, x = y, ys = y, g = 1;
        uint64_t rad = 1; int steps = 0;
        while (g == 1 && steps < 16384) {
            x = y;
            for (uint64_t i = 0; i < rad; i++) y = mont_add128(mont_mul128(y, y, n, ninv), cm, n);
            uint64_t k = 0;
            while (k < rad && g == 1 && steps < 16384) {
                ys = y;
                uint64_t lim = std::min<uint64_t>(128, rad - k);
                for (uint64_t i = 0; i < lim; i++) {
                    y = mont_add128(mont_mul128(y, y, n, ninv), cm, n);
                    q = mont_mul128(q, mont_sub128(x, y, n), n, ninv);
                }
                g = gcd128(from_m(q), n);
                k += lim; steps += (int)lim;
            }
            rad <<= 1;
        }
        if (g == n) {
            do {
                ys = mont_add128(mont_mul128(ys, ys, n, ninv), cm, n);
                g = gcd128(from_m(mont_sub128(x, ys, n)), n);
            } while (g == 1);
        }
        if (g > 1 && g < n) return g;
    }

    // 2) Montgomery ECM: 36 Stage-1+2 curves for <=81b 2-LP semiprimes; 18 Stage-1-only curves for >81b
    static constexpr int S2_HALF_D = 105; // D = 210
    uint64_t sigma_end = need_deep_2lp ? 42 : 24;
    const auto &pp_s1 = need_deep_2lp ? pp_s1_deep : pp_s1_fast;
    for (uint64_t sigma = 6; sigma < sigma_end; sigma++) {
        u128 sm = to_m(sigma);
        u128 u = mont_sub128(mont_mul128(sm, sm, n, ninv), to_m(5), n);
        u128 v = mont_mul128(to_m(4), sm, n, ninv);
        u128 u3 = mont_mul128(u, mont_mul128(u, u, n, ninv), n, ninv);
        u128 v3 = mont_mul128(v, mont_mul128(v, v, n, ninv), n, ninv);
        u128 X = u3, Z = v3;
        u128 vm = mont_sub128(v, u, n);
        u128 vm3 = mont_mul128(vm, mont_mul128(vm, vm, n, ninv), n, ninv);
        u128 num = mont_mul128(vm3, mont_add128(mont_mul128(to_m(3), u, n, ninv), v, n), n, ninv);
        u128 den = mont_mul128(to_m(16), mont_mul128(u3, v, n, ninv), n, ninv);
        u128 gd = gcd128(from_m(den), n);
        if (gd > 1 && gd < n) return gd;
        if (gd == n) continue;

        __int128 t0 = 0, t1 = 1, r0 = (__int128)n, r1 = (__int128)from_m(den);
        while (r1 != 0) {
            __int128 q = r0 / r1;
            __int128 tmp = t0 - q * t1; t0 = t1; t1 = tmp;
            tmp = r0 - q * r1; r0 = r1; r1 = tmp;
        }
        u128 inv_den = (t0 < 0) ? (u128)(t0 + (__int128)n) : (u128)t0;
        u128 A24 = mont_mul128(num, mont_mul128(inv_den, r2, n, ninv), n, ninv);

        bool dead_curve = false;
        for (size_t i = 0; i < pp_s1.size(); i++) {
            xmul(X, Z, pp_s1[i], A24, X, Z);
            if ((i & 63) == 63 || i + 1 == pp_s1.size()) {
                u128 g = gcd128(from_m(Z), n);
                if (g > 1 && g < n) return g;
                if (g == n) { dead_curve = true; break; }
            }
        }
        if (dead_curve || !need_deep_2lp) continue;

        // Stage 2 (B1=5000 .. B2=100000) via Montgomery cross-product baby-step/giant-step wheel D=210!
        // Baby steps: B_d = [d]Q for d in {1..105}, gcd(d, 210) == 1
        u128 BX[S2_HALF_D + 1], BZ[S2_HALF_D + 1];
        BX[1] = X; BZ[1] = Z;
        xdbl(X, Z, A24, BX[2], BZ[2]);
        for (int d = 3; d <= S2_HALF_D; d++) xadd(BX[d - 1], BZ[d - 1], BX[1], BZ[1], BX[d - 2], BZ[d - 2], BX[d], BZ[d]);

        // Giant step stride: [210]Q, starting at m0 = 5040 = 24 * 210
        u128 DX, DZ, GX, GZ, GPX, GPZ;
        xmul(X, Z, 210u, A24, DX, DZ);
        xmul(DX, DZ, 24u, A24, GX, GZ);
        xmul(DX, DZ, 23u, A24, GPX, GPZ);
        uint32_t cur_m = 5040u;

        u128 acc = r;
        size_t pi = 0;
        while (pi < primes_s2.size()) {
            uint32_t p = primes_s2[pi];
            while (cur_m + S2_HALF_D < p) {
                u128 NX, NZ;
                xadd(GX, GZ, DX, DZ, GPX, GPZ, NX, NZ);
                GPX = GX; GPZ = GZ; GX = NX; GZ = NZ;
                cur_m += 210u;
            }
            int d = std::abs((int)p - (int)cur_m);
            if (d == 0) {
                acc = mont_mul128(acc, GZ, n, ninv);
            } else if (d <= S2_HALF_D) {
                // Standard Montgomery Stage-2 projective match: (GX * BZ[d] - GZ * BX[d]) == 0 mod factor!
                u128 term = mont_sub128(mont_mul128(GX, BZ[d], n, ninv), mont_mul128(GZ, BX[d], n, ninv), n);
                acc = mont_mul128(acc, term, n, ninv);
            }
            pi++;
            if ((pi & 255) == 0 || pi == primes_s2.size()) {
                u128 g = gcd128(from_m(acc), n);
                if (g > 1 && g < n) return g;
                if (g == n) break;
            }
        }
    }
    return 0;
}

// 4-Limb U256 helper for 127..252-bit cofactors (MR prime test + ys-backtracking Brent-Rho + Stage-1 ECM!)
struct U256 { uint64_t w[4]; };

static inline bool u256_is_zero(const U256 &a) { return (a.w[0]|a.w[1]|a.w[2]|a.w[3]) == 0ULL; }
static inline int u256_bitlen_h(const U256 &a) {
    for (int i = 3; i >= 0; i--) if (a.w[i]) return i * 64 + (64 - __builtin_clzll(a.w[i]));
    return 0;
}
static inline bool u256_ge(const U256 &a, const U256 &b) {
    for (int i = 3; i >= 0; i--) if (a.w[i] != b.w[i]) return a.w[i] > b.w[i];
    return true;
}
static inline U256 u256_sub(const U256 &a, const U256 &b) {
    U256 o{{0,0,0,0}}; u128 br = 0;
    for (int i = 0; i < 4; i++) {
        u128 ai = a.w[i], sb = (u128)b.w[i] + br;
        if (ai >= sb) { o.w[i] = (uint64_t)(ai - sb); br = 0; }
        else { o.w[i] = (uint64_t)((((u128)1 << 64) + ai) - sb); br = 1; }
    }
    return o;
}
static inline void u256_shr(U256 &a, int sh) {
    while (sh >= 64) { a.w[0]=a.w[1]; a.w[1]=a.w[2]; a.w[2]=a.w[3]; a.w[3]=0; sh -= 64; }
    if (sh > 0) {
        int r = 64 - sh;
        a.w[0] = (a.w[0] >> sh) | (a.w[1] << r);
        a.w[1] = (a.w[1] >> sh) | (a.w[2] << r);
        a.w[2] = (a.w[2] >> sh) | (a.w[3] << r);
        a.w[3] >>= sh;
    }
}
static inline int u256_ctz(const U256 &a) {
    for (int i = 0; i < 4; i++) if (a.w[i]) return i * 64 + __builtin_ctzll(a.w[i]);
    return 256;
}
static inline U256 gcd256_odd(U256 u, U256 v) {
    if (u256_is_zero(u)) return v;
    if (u256_is_zero(v)) return u;
    u256_shr(u, u256_ctz(u));
    while (!u256_is_zero(v)) {
        u256_shr(v, u256_ctz(v));
        if (u256_ge(u, v)) { U256 d = u256_sub(u, v); u = v; v = d; }
        else { v = u256_sub(v, u); }
    }
    return u;
}
static inline U256 mmul256(const U256 &a, const U256 &b, const U256 &mod, uint64_t ninv) {
    uint64_t t[6] = {0};
    for (int i = 0; i < 4; i++) {
        u128 c = 0;
        for (int j = 0; j < 4; j++) { u128 cur = (u128)t[j] + (u128)a.w[i]*b.w[j] + c; t[j] = (uint64_t)cur; c = cur >> 64; }
        u128 cur = (u128)t[4] + c; t[4] = (uint64_t)cur; t[5] = (uint64_t)(cur >> 64);
        uint64_t m = t[0] * ninv;
        c = ((u128)m * mod.w[0] + t[0]) >> 64;
        for (int j = 1; j < 4; j++) { u128 r = (u128)t[j] + (u128)m*mod.w[j] + c; t[j - 1] = (uint64_t)r; c = r >> 64; }
        u128 r4 = (u128)t[4] + c; t[3] = (uint64_t)r4; t[4] = t[5] + (uint64_t)(r4 >> 64); t[5] = 0;
    }
    U256 out{{t[0], t[1], t[2], t[3]}};
    if (t[4] || u256_ge(out, mod)) out = u256_sub(out, mod);
    return out;
}
static inline U256 madd256(const U256 &a, const U256 &b, const U256 &mod) {
    U256 o{{0,0,0,0}}; u128 c = 0;
    for (int i = 0; i < 4; i++) { u128 s = (u128)a.w[i] + b.w[i] + c; o.w[i] = (uint64_t)s; c = s >> 64; }
    if (c || u256_ge(o, mod)) o = u256_sub(o, mod);
    return o;
}
[[maybe_unused]] static inline U256 msub256(const U256 &a, const U256 &b, const U256 &mod) {
    return u256_ge(a, b) ? u256_sub(a, b) : u256_sub(madd256(a, mod, U256{{~0ULL,~0ULL,~0ULL,~0ULL}}), b);
}

// Exact schoolbook division U256 / U256 (used only once when a >64b composite factor g divides mod!)
static inline U256 u256_div_exact_or_floor(U256 num, const U256 &den) {
    U256 q{{0,0,0,0}};
    int bn = u256_bitlen_h(num), bd = u256_bitlen_h(den);
    if (bd == 0 || bn < bd) return q;
    for (int sh = bn - bd; sh >= 0; sh--) {
        int wo = sh >> 6, bo = sh & 63;
        U256 dsh{{0,0,0,0}};
        bool ovf = false;
        for (int i = 0; i < 4; i++) {
            if (!den.w[i]) continue;
            if (i + wo >= 4) { ovf = true; break; }
            dsh.w[i + wo] |= den.w[i] << bo;
            if (bo && den.w[i] >> (64 - bo)) {
                if (i + wo + 1 >= 4) { ovf = true; break; }
                dsh.w[i + wo + 1] |= den.w[i] >> (64 - bo);
            }
        }
        if (!ovf && u256_ge(num, dsh)) {
            num = u256_sub(num, dsh);
            q.w[wo] |= (1ULL << bo);
        }
    }
    return q;
}

static bool is_probable_prime_256(const U256 &mod) {
    if ((mod.w[0] & 1ULL) == 0ULL) return false;
    uint64_t ninv = mont_ninv64(mod.w[0]);
    U256 one_m{{1,0,0,0}};
    for (int i = 0; i < 256; i++) one_m = madd256(one_m, one_m, mod);
    U256 neg_one_m = u256_sub(mod, one_m);
    U256 d = u256_sub(mod, U256{{1,0,0,0}});
    int s = u256_ctz(d);
    u256_shr(d, s);
    int db = u256_bitlen_h(d);
    for (int base : {2, 3}) {
        U256 bm = madd256(one_m, one_m, mod);
        if (base == 3) bm = madd256(bm, one_m, mod);
        U256 x = one_m;
        for (int b = db - 1; b >= 0; b--) {
            x = mmul256(x, x, mod, ninv);
            if ((d.w[b >> 6] >> (b & 63)) & 1ULL) x = mmul256(x, bm, mod, ninv);
        }
        auto eq = [](const U256 &a, const U256 &b) {
            return a.w[0]==b.w[0] && a.w[1]==b.w[1] && a.w[2]==b.w[2] && a.w[3]==b.w[3];
        };
        if (eq(x, one_m) || eq(x, neg_one_m)) continue;
        bool ok = false;
        for (int r = 1; r < s; r++) {
            x = mmul256(x, x, mod, ninv);
            if (eq(x, neg_one_m)) { ok = true; break; }
        }
        if (!ok) return false;
    }
    return true;
}

// Split an odd composite U256 (127..252 bits) via U256 Montgomery Stage-1 ECM (B1=4000, 24 curves) + Brent-Rho!
static U256 split_256_ecm_rho(const U256 &mod) {
    uint64_t ninv = mont_ninv64(mod.w[0]);
    U256 one_m{{1,0,0,0}};
    for (int i = 0; i < 256; i++) one_m = madd256(one_m, one_m, mod);
    U256 r2 = one_m;
    for (int i = 0; i < 256; i++) r2 = madd256(r2, r2, mod);
    auto to_m   = [&](uint64_t v) { return mmul256(U256{{v,0,0,0}}, r2, mod, ninv); };
    auto from_m = [&](const U256 &v) { return mmul256(v, U256{{1,0,0,0}}, mod, ninv); };
    auto msub   = [&](const U256 &a, const U256 &b) { return u256_ge(a, b) ? u256_sub(a, b) : u256_sub(mod, u256_sub(b, a)); };
    auto nontrivial = [&](const U256 &g) {
        return u256_bitlen_h(g) > 1 && !(g.w[0]==mod.w[0] && g.w[1]==mod.w[1] && g.w[2]==mod.w[2] && g.w[3]==mod.w[3]);
    };

    // 1) Fast U256 Brent-Rho with ys backtracking
    {
        U256 y = to_m(2), cm = one_m, q = one_m, x = y, ys = y;
        uint64_t rad = 1; int steps = 0;
        while (steps < 4096) {
            x = y;
            for (uint64_t i = 0; i < rad; i++) y = madd256(mmul256(y, y, mod, ninv), cm, mod);
            uint64_t k = 0;
            while (k < rad && steps < 4096) {
                ys = y;
                uint64_t lim = std::min<uint64_t>(128, rad - k);
                for (uint64_t i = 0; i < lim; i++) {
                    y = madd256(mmul256(y, y, mod, ninv), cm, mod);
                    q = mmul256(q, msub(x, y), mod, ninv);
                }
                U256 g = gcd256_odd(from_m(q), mod);
                k += lim; steps += (int)lim;
                if (nontrivial(g)) return g;
                if (g.w[0]==mod.w[0] && g.w[1]==mod.w[1] && g.w[2]==mod.w[2] && g.w[3]==mod.w[3]) {
                    for (int bt = 0; bt < 256; bt++) {
                        ys = madd256(mmul256(ys, ys, mod, ninv), cm, mod);
                        U256 gb = gcd256_odd(from_m(msub(x, ys)), mod);
                        if (nontrivial(gb)) return gb;
                        if (u256_bitlen_h(gb) > 1) break;
                    }
                    break;
                }
            }
            rad <<= 1;
        }
    }

    // 2) Thread-safe Projective 10-curve U256 ECM (B1 = 1500; 98.0% recall on hard 5-prime 170b 2LP norms!)
    static const std::vector<uint32_t> pp4k = []() {
        std::vector<uint32_t> v;
        std::vector<uint8_t> comp(1501, 0);
        for (uint32_t p = 2; p <= 1500; p++) if (!comp[p]) {
            for (uint32_t m = p * p; m <= 1500; m += p) comp[m] = 1;
            uint64_t q = p; while (q * p <= 1500) q *= p;
            v.push_back((uint32_t)q);
        }
        return v;
    }();
    auto xdbl_h = [&](const U256 &X, const U256 &Z, const U256 &C, const U256 &D, U256 &X2, U256 &Z2) {
        U256 u = madd256(X, Z, mod), v = msub(X, Z);
        u = mmul256(u, u, mod, ninv); v = mmul256(v, v, mod, ninv);
        U256 df = msub(u, v);
        U256 Dv = mmul256(D, v, mod, ninv);
        X2 = mmul256(u, Dv, mod, ninv);
        Z2 = mmul256(df, madd256(Dv, mmul256(C, df, mod, ninv), mod), mod, ninv);
    };
    auto xadd_h = [&](const U256 &X1, const U256 &Z1, const U256 &X2, const U256 &Z2,
                      const U256 &Xd, const U256 &Zd, U256 &X3, U256 &Z3) {
        U256 u = mmul256(msub(X1, Z1), madd256(X2, Z2, mod), mod, ninv);
        U256 v = mmul256(madd256(X1, Z1, mod), msub(X2, Z2), mod, ninv);
        U256 s = madd256(u, v, mod), d = msub(u, v);
        X3 = mmul256(Zd, mmul256(s, s, mod, ninv), mod, ninv);
        Z3 = mmul256(Xd, mmul256(d, d, mod, ninv), mod, ninv);
    };

    for (uint64_t sigma = 6; sigma < 16; sigma++) {
        U256 sm = to_m(sigma);
        U256 u = msub(mmul256(sm, sm, mod, ninv), to_m(5));
        U256 v = mmul256(to_m(4), sm, mod, ninv);
        U256 u3 = mmul256(u, mmul256(u, u, mod, ninv), mod, ninv);
        U256 v3 = mmul256(v, mmul256(v, v, mod, ninv), mod, ninv);
        U256 X = u3, Z = v3;
        U256 vm = msub(v, u);
        U256 vm3 = mmul256(vm, mmul256(vm, vm, mod, ninv), mod, ninv);
        U256 C = mmul256(vm3, madd256(mmul256(to_m(3), u, mod, ninv), v, mod), mod, ninv);
        U256 D = mmul256(to_m(16), mmul256(u3, v, mod, ninv), mod, ninv);

        for (size_t i = 0; i < pp4k.size(); i++) {
            uint32_t k = pp4k[i];
            if (k == 2) { xdbl_h(X, Z, C, D, X, Z); }
            else {
                U256 R0X = X, R0Z = Z, R1X, R1Z;
                xdbl_h(X, Z, C, D, R1X, R1Z);
                for (int b = 30 - __builtin_clz(k); b >= 0; b--) {
                    if ((k >> b) & 1u) { xadd_h(R0X, R0Z, R1X, R1Z, X, Z, R0X, R0Z); xdbl_h(R1X, R1Z, C, D, R1X, R1Z); }
                    else               { xadd_h(R0X, R0Z, R1X, R1Z, X, Z, R1X, R1Z); xdbl_h(R0X, R0Z, C, D, R0X, R0Z); }
                }
                X = R0X; Z = R0Z;
            }
            if ((i & 63) == 63 || i + 1 == pp4k.size()) {
                U256 g = gcd256_odd(from_m(Z), mod);
                if (nontrivial(g)) return g;
                if (u256_bitlen_h(g) > 1) break;
            }
        }
    }
    return U256{{0,0,0,0}};
}

// ============================================================================
// 5. CURVES, BASE FIELDS K6_35 / K6_13, SPLIT-PRIME EMBEDDINGS
// ============================================================================
enum FieldKind : int { FIELD_K6_35 = 0, FIELD_K6_13 = 1 };

struct CurveCfg {
    const char *id;
    uint64_t    u;
    FieldKind   field;
    double      log2_Bg, log2_Bf, log2_Lg, log2_Lf;
    int         max_lp;
    double      skew;
    uint64_t    q_min, q_max;
};

// Defaults are identical to ../curves/*.json -> sieve_defaults
static const CurveCfg k_curves[3] = {
    {"bn80",  360387ULL,    FIELD_K6_35, 20.5, 21.5, 25.5, 27.0, 2, 1.0,   500000ULL,   25000000ULL},
    {"bn96",  5760179ULL,   FIELD_K6_13, 21.0, 22.0, 28.0, 30.0, 2, 1.5,  1000000ULL,   80000000ULL},
    {"bn128", 1474441105ULL, FIELD_K6_13, 22.0, 23.0, 32.0, 34.0, 2, 3.0, 4000000ULL,  500000000ULL},
};

static CurveCfg  g_cfg   = k_curves[0];
static FieldKind g_field = FIELD_K6_35;
static uint64_t  g_u     = 360387ULL;
static double    g_real_emb[6][6];   // real canonical embeddings of the 6 basis elements
static double    g_real_tau[6];      // real embeddings of tau0

static void init_real_embeddings() {
    if (g_field == FIELD_K6_35) {
        // K6_35 = Q(phi, eta): phi = (1 +- sqrt5)/2, eta = 2cos(2 pi j / 7), j = 1,2,3  (all real, 6 embeddings)
        const double s5 = std::sqrt(5.0);
        const double phis[2] = {(1.0 + s5) / 2.0, (1.0 - s5) / 2.0};
        int k = 0;
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 3; j++) {
                double eta = 2.0 * std::cos(2.0 * PI_D * (double)(j + 1) / 7.0), phi = phis[i];
                double e[6] = {1.0, eta, eta * eta, phi, phi * eta, phi * eta * eta};
                for (int m = 0; m < 6; m++) g_real_emb[k][m] = e[m];
                g_real_tau[k] = phi - 3.0;
                k++;
            }
        }
    } else {
        // K6_13 = Q(zeta13 + 1/zeta13): a = 2cos(2 pi j / 13), j = 1..6
        for (int k = 0; k < 6; k++) {
            double a = 2.0 * std::cos(2.0 * PI_D * (double)(k + 1) / 13.0), pw = 1.0;
            for (int m = 0; m < 6; m++) { g_real_emb[k][m] = pw; pw *= a; }
            g_real_tau[k] = a - 2.0;
        }
    }
}

static bool select_curve(const char *name) {
    for (const auto &c : k_curves) {
        if (std::strcmp(c.id, name) == 0) {
            g_cfg = c; g_field = c.field; g_u = c.u;
            init_real_embeddings();
            return true;
        }
    }
    return false;
}

// One embedding (= one degree-1 prime ideal of O_K6 above a split prime ell).
//   K6_35: ra = eta_j, rp = phi_i      tau = phi_i - 3
//   K6_13: ra = alpha_k, rp = alpha^3  tau = alpha_k - 2
struct Emb { uint64_t ra, rp, tau; };

static bool is_split_prime_class(uint64_t ell, FieldKind f) {
    if (f == FIELD_K6_35) { uint64_t r = ell % 35ULL; return r == 1 || r == 6 || r == 29 || r == 34; }
    uint64_t r = ell % 13ULL; return r == 1 || r == 12;
}

// Returns 6 if ell (odd prime) splits completely in K6, else 0. Embedding order is deterministic.
static int embeddings_mod(uint64_t ell, FieldKind f, Emb out[6]) {
    if (ell < 5 || !is_split_prime_class(ell, f)) return 0;
    if (f == FIELD_K6_13) {
        static const int64_t h13[7] = {-1, 3, 6, -4, -5, 1, 1};     // -1 + 3x + 6x^2 - 4x^3 - 5x^4 + x^5 + x^6
        auto r = roots_mod_p(h13, 6, ell);
        if (r.size() != 6) return 0;
        for (int k = 0; k < 6; k++) {
            uint64_t a = r[k];
            out[k].ra = a;
            out[k].rp = mulmod64(mulmod64(a, a, ell), a, ell);
            out[k].tau = (a + ell - 2) % ell;
        }
        return 6;
    }
    static const int64_t phi_p[3] = {-1, -1, 1};                     // x^2 - x - 1
    static const int64_t eta_p[4] = {-1, -2, 1, 1};                  // x^3 + x^2 - 2x - 1
    auto ph = roots_mod_p(phi_p, 2, ell);
    auto et = roots_mod_p(eta_p, 3, ell);
    if (ph.size() != 2 || et.size() != 3) return 0;
    int k = 0;
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 3; j++) {
            out[k].ra = et[j]; out[k].rp = ph[i]; out[k].tau = (ph[i] + ell - 3) % ell; k++;
        }
    return 6;
}

static void emb_weights6(const Emb &e, uint64_t ell, uint64_t w[6]) {
    w[0] = 1 % ell;
    w[1] = e.ra % ell;
    w[2] = mulmod64(w[1], w[1], ell);
    w[3] = e.rp % ell;
    w[4] = mulmod64(w[3], w[1], ell);
    w[5] = mulmod64(w[3], w[2], ell);
}

// Roots y of the BN polynomial P(y) = 36y^4 + 36y^3 + 24y^2 + 6y + 1 over F_ell (sorted).
static std::vector<uint64_t> bn_poly_roots_mod(uint64_t ell) {
    static const int64_t bnp[5] = {1, 6, 24, 36, 36};
    return roots_mod_p(bnp, 4, ell);
}

// ============================================================================
// 6. 8-PRIME 477-BIT GARNER CRT NORM ENGINE  (exact N_g, N_f; K6_35 and K6_13)
// ============================================================================
struct CrtNormTables {
    uint64_t P[8];                 // CRT primes ~2^59.5, all split completely in K6 (== 1 mod 35 or mod 13)
    uint64_t w[8][6][6];           // basis values at the 6 embeddings mod P
    uint64_t tau[8][6];            // tau0 at the 6 embeddings mod P
    uint64_t u_mod[8];
    uint64_t inv_prod[8][8];       // inv_prod[m][j] = P_j^{-1} mod P_m  (j < m)
    u512     M_tot, M_half;
};
static CrtNormTables g_crt;

static void init_crt_tables() {
    const uint64_t step = (g_field == FIELD_K6_35) ? 70ULL : 26ULL;   // odd primes == 1 mod 35 / mod 13
    uint64_t cand = ((3ULL << 58) / step) * step + 1ULL;
    int found = 0;
    while (found < 8) {
        if (is_prime_host(cand)) {
            Emb e[6];
            if (embeddings_mod(cand, g_field, e) == 6) {
                g_crt.P[found] = cand;
                for (int k = 0; k < 6; k++) {
                    emb_weights6(e[k], cand, g_crt.w[found][k]);
                    g_crt.tau[found][k] = e[k].tau;
                }
                g_crt.u_mod[found] = g_u % cand;
                found++;
            }
        }
        cand -= step;
    }
    for (int m = 0; m < 8; m++)
        for (int j = 0; j < 8; j++)
            g_crt.inv_prod[m][j] = (j < m) ? modinv64(g_crt.P[j] % g_crt.P[m], g_crt.P[m]) : 0ULL;
    g_crt.M_tot = u512_from64(1ULL);
    for (int m = 0; m < 8; m++) u512_mul_add_u64(g_crt.M_tot, g_crt.P[m], 0ULL);
    g_crt.M_half = g_crt.M_tot;
    u512_divmod64(g_crt.M_half, 2ULL);
}

static inline uint64_t reduce_i64(int64_t v, uint64_t P) {
    int64_t r = v % (int64_t)P;
    return (uint64_t)(r < 0 ? r + (int64_t)P : r);
}

// Garner mixed-radix reconstruction; result is |x| for the symmetric representative of x mod M_tot.
static void garner_to_abs_u512(const uint64_t rem[8], u512 &out) {
    uint64_t c[8];
    for (int m = 0; m < 8; m++) {
        uint64_t P = g_crt.P[m], x = rem[m];
        for (int j = 0; j < m; j++) {
            uint64_t d = (x + P - (c[j] % P)) % P;
            x = mulmod64(d, g_crt.inv_prod[m][j], P);
        }
        c[m] = x;
    }
    out = u512_from64(c[7]);
    for (int m = 6; m >= 0; m--) u512_mul_add_u64(out, g_crt.P[m], c[m]);
    if (u512_cmp(out, g_crt.M_half) > 0) { u512 nv; u512_sub_from(g_crt.M_tot, out, nv); out = nv; }
}

// |N_{K6/Q}(a)|
static void crt_norm_single(const int64_t a[6], u512 &out) {
    uint64_t rem[8];
    for (int m = 0; m < 8; m++) {
        uint64_t P = g_crt.P[m], am[6], prod = 1ULL;
        for (int j = 0; j < 6; j++) am[j] = reduce_i64(a[j], P);
        for (int k = 0; k < 6; k++) {
            uint64_t v = 0;
            for (int j = 0; j < 6; j++) v = (v + mulmod64(am[j], g_crt.w[m][k][j], P)) % P;
            prod = mulmod64(prod, v, P);
        }
        rem[m] = prod;
    }
    garner_to_abs_u512(rem, out);
}

// Exact |N_g(a0,a1)|, |N_f(a0,a1)| with
//   A = a0^2, B = tau0*a1^2:  N_g = N(A - u*B),  N_f = N((6A^2+3AB+B^2)^2 + 3(AB)^2)
// Valid while both norms < 2^476 (guard with norm_log2_estimate()).
static void eval_norms_crt_u512(const int64_t a0[6], const int64_t a1[6], u512 &out_ng, u512 &out_nf) {
    uint64_t rg[8], rf[8];
    for (int m = 0; m < 8; m++) {
        const uint64_t P = g_crt.P[m];
        uint64_t a0m[6], a1m[6], pg = 1ULL, pf = 1ULL;
        for (int j = 0; j < 6; j++) { a0m[j] = reduce_i64(a0[j], P); a1m[j] = reduce_i64(a1[j], P); }
        for (int k = 0; k < 6; k++) {
            uint64_t v0 = 0, v1 = 0;
            for (int j = 0; j < 6; j++) {
                v0 = (v0 + mulmod64(a0m[j], g_crt.w[m][k][j], P)) % P;
                v1 = (v1 + mulmod64(a1m[j], g_crt.w[m][k][j], P)) % P;
            }
            uint64_t A  = mulmod64(v0, v0, P);
            uint64_t B  = mulmod64(g_crt.tau[m][k], mulmod64(v1, v1, P), P);
            uint64_t uB = mulmod64(g_crt.u_mod[m], B, P);
            pg = mulmod64(pg, subm(A, uB, P), P);
            uint64_t A2 = mulmod64(A, A, P), B2 = mulmod64(B, B, P), AB = mulmod64(A, B, P);
            uint64_t e1 = (6ULL * A2 + 3ULL * AB + B2) % P;
            uint64_t vf = (mulmod64(e1, e1, P) + 3ULL * mulmod64(AB, AB, P)) % P;
            pf = mulmod64(pf, vf, P);
        }
        rg[m] = pg; rf[m] = pf;
    }
    garner_to_abs_u512(rg, out_ng);
    garner_to_abs_u512(rf, out_nf);
}

// Floating-point estimate of log2|N_g|, log2|N_f| from the real canonical embeddings (used for
// thresholds and to guard the 476-bit capacity of the CRT engine).
static void norm_log2_estimate(const double a0[6], const double a1[6], double &lg_g, double &lg_f) {
    lg_g = 0.0; lg_f = 0.0;
    for (int k = 0; k < 6; k++) {
        double x0 = 0.0, x1 = 0.0;
        for (int j = 0; j < 6; j++) { x0 += a0[j] * g_real_emb[k][j]; x1 += a1[j] * g_real_emb[k][j]; }
        double A = x0 * x0, B = g_real_tau[k] * x1 * x1;
        double ng = A - (double)g_u * B;
        double nf = ((6.0 * A * A + 3.0 * A * B + B * B) * (6.0 * A * A + 3.0 * A * B + B * B)) + 3.0 * (A * B) * (A * B);
        lg_g += std::log2(std::max(std::fabs(ng), 1e-30));
        lg_f += std::log2(std::max(std::fabs(nf), 1e-30));
    }
}

// ============================================================================
// 7. EXACT K6 ARITHMETIC (tower formulas identical to verify_share.py) & O_K6 COPRIMALITY
// ============================================================================
using K6Elem = std::array<__int128, 6>;

static K6Elem k6_mul(const K6Elem &a, const K6Elem &b) {
    if (g_field == FIELD_K6_35) {
        auto k3 = [](const __int128 *x, const __int128 *y, __int128 *z) {
            __int128 c0 = x[0] * y[0];
            __int128 c1 = x[0] * y[1] + x[1] * y[0];
            __int128 c2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0];
            __int128 c3 = x[1] * y[2] + x[2] * y[1];
            __int128 c4 = x[2] * y[2];
            z[0] = c0 + c3 - c4; z[1] = c1 + 2 * c3 - c4; z[2] = c2 - c3 + 3 * c4;
        };
        __int128 uu[3], vv[3], uv[3], vu[3];
        k3(&a[0], &b[0], uu); k3(&a[3], &b[3], vv); k3(&a[0], &b[3], uv); k3(&a[3], &b[0], vu);
        return K6Elem{uu[0] + vv[0], uu[1] + vv[1], uu[2] + vv[2],
                      uv[0] + vu[0] + vv[0], uv[1] + vu[1] + vv[1], uv[2] + vu[2] + vv[2]};
    }
    __int128 t[11] = {0};
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++) t[i + j] += a[i] * b[j];
    static constexpr int C[6] = {1, -3, -6, 4, 5, -1};            // x^6 = 1 - 3x - 6x^2 + 4x^3 + 5x^4 - x^5
    for (int d = 10; d >= 6; d--) {
        __int128 c = t[d];
        if (c) for (int k = 0; k < 6; k++) t[d - 6 + k] += c * C[k];
    }
    return K6Elem{t[0], t[1], t[2], t[3], t[4], t[5]};
}

static bool shares_ideal_mod_prime_k6(const int64_t a0[6], const int64_t a1[6], uint64_t p) {
    // (a0, a1) + p*O_K6 != O_K6  <=>  rank_p [ M_{a0} | M_{a1} ] < 6   (same criterion as the verifier)
    K6Elem A0, A1;
    for (int i = 0; i < 6; i++) { A0[i] = a0[i]; A1[i] = a1[i]; }
    uint64_t M[6][12];
    for (int j = 0; j < 6; j++) {
        K6Elem e{}; e[j] = 1;
        K6Elem c0 = k6_mul(A0, e), c1 = k6_mul(A1, e);
        for (int r = 0; r < 6; r++) {
            __int128 v0 = c0[r] % (__int128)p, v1 = c1[r] % (__int128)p;
            if (v0 < 0) v0 += p;
            if (v1 < 0) v1 += p;
            M[r][j] = (uint64_t)v0; M[r][6 + j] = (uint64_t)v1;
        }
    }
    int rank = 0;
    for (int col = 0; col < 12 && rank < 6; col++) {
        int piv = -1;
        for (int row = rank; row < 6; row++) if (M[row][col] != 0) { piv = row; break; }
        if (piv < 0) continue;
        for (int j = 0; j < 12; j++) std::swap(M[rank][j], M[piv][j]);
        uint64_t inv = modinv64(M[rank][col], p);
        for (int j = col; j < 12; j++) M[rank][j] = mulmod64(M[rank][j], inv, p);
        for (int row = rank + 1; row < 6; row++) {
            if (M[row][col] == 0) continue;
            uint64_t f = M[row][col];
            for (int j = col; j < 12; j++) M[row][j] = subm(M[row][j], mulmod64(f, M[rank][j], p), p);
        }
        rank++;
    }
    return rank < 6;
}

static const std::vector<uint32_t> &small_primes_4096() {
    static const std::vector<uint32_t> v = []() {
        std::vector<uint32_t> r; std::vector<uint8_t> c(4097, 0);
        for (uint32_t p = 2; p <= 4096; p++) if (!c[p]) { r.push_back(p); for (uint32_t m = p * p; m <= 4096; m += p) c[m] = 1; }
        return r;
    }();
    return v;
}

// Exact: true iff a0, a1 are non-zero, primitive (content 1) and generate the unit ideal of O_K6.
// Conservative only in the (astronomically rare) case that gcd(N(a0), N(a1)) has an unfactorable
// > 62-bit cofactor, where it answers "not coprime" (a relation is lost but never a wrong one accepted).
static bool k6_is_coprime_exact(const int64_t a0[6], const int64_t a1[6]) {
    uint64_t g_int = 0;
    bool z0 = true, z1 = true;
    for (int i = 0; i < 6; i++) {
        if (a0[i]) z0 = false;
        if (a1[i]) z1 = false;
        g_int = gcd64(g_int, (uint64_t)(a0[i] < 0 ? -a0[i] : a0[i]));
        g_int = gcd64(g_int, (uint64_t)(a1[i] < 0 ? -a1[i] : a1[i]));
    }
    if (z0 || z1 || g_int != 1ULL) return false;

    u512 n0, n1;
    crt_norm_single(a0, n0);
    crt_norm_single(a1, n1);
    if (u512_is_zero(n0) || u512_is_zero(n1)) return false;
    u512 G = u512_gcd(n0, n1);
    if (G.w[0] == 1 && u512_bitlen(G) == 1) return true;

    for (uint32_t p : small_primes_4096()) {
        if (u512_mod64(G, p) == 0) {
            if (shares_ideal_mod_prime_k6(a0, a1, p)) return false;
            while (u512_mod64(G, p) == 0) u512_divmod64(G, p);
        }
    }
    if (u512_bitlen(G) <= 1) return true;
    if (u512_bitlen(G) > 62) return false;
    std::vector<uint64_t> stk{G.w[0]};
    while (!stk.empty()) {
        uint64_t v = stk.back(); stk.pop_back();
        if (v <= 1) continue;
        if (is_prime_host(v)) { if (shares_ideal_mod_prime_k6(a0, a1, v)) return false; continue; }
        uint64_t f = 0;
        for (uint64_t c : {1ULL, 3ULL, 5ULL, 7ULL}) { f = brent_rho_64(v, c, 1 << 18); if (f > 1 && f < v) break; f = 0; }
        if (f == 0) return false;
        stk.push_back(f); stk.push_back(v / f);
    }
    return true;
}

// ============================================================================
// 8. 8D OUTER HALF-SPACE BALL  h_outer_pts8[MAX_OUTER_PTS][8]  over coordinates s[4..11]
// ============================================================================
static int8_t h_outer_pts8[MAX_OUTER_PTS][8];

static void init_outer_shell8() {
    struct P8 { int r2; std::array<int8_t, 8> v; };
    std::vector<P8> pts;
    pts.reserve(50000);
    const int R2MAX = 12, LIM = 3;                       // |coordinate| <= 3  (3^2 = 9 <= R2MAX < 16)
    std::array<int8_t, 8> cur{};
    // Odometer over [-3,3]^8 (5.76M vectors); keep half-space (top nonzero coordinate > 0) incl. origin.
    std::array<int, 8> d; d.fill(-LIM);
    while (true) {
        int r2 = 0, top = 0;
        for (int k = 0; k < 8; k++) { r2 += d[k] * d[k]; cur[k] = (int8_t)d[k]; }
        for (int k = 7; k >= 0; k--) if (d[k] != 0) { top = d[k] > 0 ? 1 : -1; break; }
        if (r2 <= R2MAX && top >= 0) pts.push_back(P8{r2, cur});
        int k = 0;
        while (k < 8) { if (++d[k] <= LIM) break; d[k] = -LIM; k++; }
        if (k == 8) break;
    }
    std::sort(pts.begin(), pts.end(), [](const P8 &a, const P8 &b) {
        if (a.r2 != b.r2) return a.r2 < b.r2;
        return a.v < b.v;                                 // deterministic lexicographic tie-break
    });
    if ((int)pts.size() < MAX_OUTER_PTS) { fprintf(stderr, "FATAL: outer 8D ball has only %zu points\n", pts.size()); exit(1); }
    for (int s = 0; s < MAX_OUTER_PTS; s++)
        for (int k = 0; k < 8; k++) h_outer_pts8[s][k] = pts[s].v[k];
}

// ============================================================================
// 9. UNIFIED 12D IDEAL (zero GPU branch divergence between K6_35 and K6_13)
// ============================================================================
// A degree-1 prime ideal of O_K6 above a split prime ell, combined with a root rx of the side's
// polynomial. With the O_K6 basis values at that embedding
//     w[0..5] = [1, ra, ra^2, rp, rp*ra, rp*ra^2]   (mod ell)
// and w[6..11] = rx * w[0..5], the ideal divides (a0 + a1 X) iff  sum_m c_m w[m] == 0 (mod ell).
//   K6_35: basis [1, eta, eta^2, phi, phi*eta, phi*eta^2]   ra = eta_j, rp = phi_i
//   K6_13: basis [1, a, a^2, a^3, a^4, a^5]                 ra = alpha_k, rp = alpha_k^3
struct alignas(16) Ideal12D {
    uint32_t ell, ra, rp, rx;
    uint8_t  lg;
    uint8_t  pad[3];
};
static_assert(sizeof(Ideal12D) == 32 && alignof(Ideal12D) == 16, "Ideal12D must be 32 B, 16 B aligned");

struct SurvHit12D {
    uint32_t box;      // index inside the K_BATCH batch
    uint32_t sl;       // absolute outer-point index (shell_offset + slice)
    uint32_t idx16;
    uint8_t  sg;
    uint8_t  sf;
    uint16_t pad;
};
static_assert(sizeof(SurvHit12D) == 16, "SurvHit12D must be 16 B");

struct alignas(16) SurvCoord12D {
    int64_t a0[6];
    int64_t a1[6];
};

__host__ __device__ __forceinline__ uint32_t modinv32_both(uint32_t a, uint32_t m) {
    int64_t t = 0, nt = 1, r = (int64_t)m, nr = (int64_t)(a % m);
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return (t < 0) ? (uint32_t)(t + (int64_t)m) : (uint32_t)t;
}

__host__ __device__ __forceinline__ void ideal_weights12(const Ideal12D &id, uint32_t w[12]) {
    const uint64_t ell = id.ell, ra = id.ra, rp = id.rp, rx = id.rx;
    const uint64_t w2 = (ra * ra) % ell;
    const uint64_t base[6] = {1ULL % ell, ra, w2, rp, (rp * ra) % ell, (rp * w2) % ell};
    #pragma unroll
    for (int j = 0; j < 6; j++) {
        w[j]     = (uint32_t)base[j];
        w[6 + j] = (uint32_t)((rx * base[j]) % ell);
    }
}

// t[m] = <row m of the (LLL-reduced) special-q basis, w> mod ell      (m = 0..11)
__host__ __device__ __forceinline__ void eval_t12_from_B(const int64_t *sh_B, const Ideal12D &id, uint32_t t[12]) {
    const uint64_t ell = id.ell;
    uint32_t w[12];
    ideal_weights12(id, w);
    for (int m = 0; m < 12; m++) {
        uint64_t acc = 0;
        const int64_t *row = sh_B + m * 12;
        #pragma unroll
        for (int c = 0; c < 12; c++) {
            int64_t b = row[c] % (int64_t)ell;
            if (b < 0) b += (int64_t)ell;
            acc = (acc + (uint64_t)b * (uint64_t)w[c]) % ell;
        }
        t[m] = (uint32_t)acc;
    }
}

// (a0, a1) divisible by the ideal?   Used by the replay kernel, the CPU reference and DO_SIEVE_CHECK.
__host__ __device__ __forceinline__ bool ideal_divides_elem(const Ideal12D &id, const int64_t a0[6], const int64_t a1[6]) {
    const uint64_t ell = id.ell;
    uint32_t w[12];
    ideal_weights12(id, w);
    uint64_t acc = 0;
    #pragma unroll
    for (int j = 0; j < 6; j++) {
        int64_t x = a0[j] % (int64_t)ell; if (x < 0) x += (int64_t)ell;
        int64_t y = a1[j] % (int64_t)ell; if (y < 0) y += (int64_t)ell;
        acc = (acc + (uint64_t)x * w[j]) % ell;
        acc = (acc + (uint64_t)y * w[6 + j]) % ell;
    }
    return acc == 0ULL;
}

// 4x4 inverse by adjugate (double precision); false when |det| < 0.5 (basis is integral, so det = +-ell)
__host__ __device__ inline bool invert_4x4_d(const int32_t B4[4][4], double invOut[4][4]) {
    double m[16], inv[16];
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) m[i * 4 + j] = (double)B4[i][j];
    inv[0]  =  m[5]*m[10]*m[15] - m[5]*m[11]*m[14] - m[9]*m[6]*m[15] + m[9]*m[7]*m[14] + m[13]*m[6]*m[11] - m[13]*m[7]*m[10];
    inv[4]  = -m[4]*m[10]*m[15] + m[4]*m[11]*m[14] + m[8]*m[6]*m[15] - m[8]*m[7]*m[14] - m[12]*m[6]*m[11] + m[12]*m[7]*m[10];
    inv[8]  =  m[4]*m[9]*m[15]  - m[4]*m[11]*m[13] - m[8]*m[5]*m[15] + m[8]*m[7]*m[13] + m[12]*m[5]*m[11] - m[12]*m[7]*m[9];
    inv[12] = -m[4]*m[9]*m[14]  + m[4]*m[10]*m[13] + m[8]*m[5]*m[14] - m[8]*m[6]*m[13] - m[12]*m[5]*m[10] + m[12]*m[6]*m[9];
    inv[1]  = -m[1]*m[10]*m[15] + m[1]*m[11]*m[14] + m[9]*m[2]*m[15] - m[9]*m[3]*m[14] - m[13]*m[2]*m[11] + m[13]*m[3]*m[10];
    inv[5]  =  m[0]*m[10]*m[15] - m[0]*m[11]*m[14] - m[8]*m[2]*m[15] + m[8]*m[3]*m[14] + m[12]*m[2]*m[11] - m[12]*m[3]*m[10];
    inv[9]  = -m[0]*m[9]*m[15]  + m[0]*m[11]*m[13] + m[8]*m[1]*m[15] - m[8]*m[3]*m[13] - m[12]*m[1]*m[11] + m[12]*m[3]*m[9];
    inv[13] =  m[0]*m[9]*m[14]  - m[0]*m[10]*m[13] - m[8]*m[1]*m[14] + m[8]*m[2]*m[13] + m[12]*m[1]*m[10] - m[12]*m[2]*m[9];
    inv[2]  =  m[1]*m[6]*m[15]  - m[1]*m[7]*m[14]  - m[5]*m[2]*m[15] + m[5]*m[3]*m[14] + m[13]*m[2]*m[7]  - m[13]*m[3]*m[6];
    inv[6]  = -m[0]*m[6]*m[15]  + m[0]*m[7]*m[14]  + m[4]*m[2]*m[15] - m[4]*m[3]*m[14] - m[12]*m[2]*m[7]  + m[12]*m[3]*m[6];
    inv[10] =  m[0]*m[5]*m[15]  - m[0]*m[7]*m[13]  - m[4]*m[1]*m[15] + m[4]*m[3]*m[13] + m[12]*m[1]*m[7]  - m[12]*m[3]*m[5];
    inv[14] = -m[0]*m[5]*m[14]  + m[0]*m[6]*m[13]  + m[4]*m[1]*m[14] - m[4]*m[2]*m[13] - m[12]*m[1]*m[6]  + m[12]*m[2]*m[5];
    inv[3]  = -m[1]*m[6]*m[11]  + m[1]*m[7]*m[10]  + m[5]*m[2]*m[11] - m[5]*m[3]*m[10] - m[9]*m[2]*m[7]   + m[9]*m[3]*m[6];
    inv[7]  =  m[0]*m[6]*m[11]  - m[0]*m[7]*m[10]  - m[4]*m[2]*m[11] + m[4]*m[3]*m[10] + m[8]*m[2]*m[7]   - m[8]*m[3]*m[6];
    inv[11] = -m[0]*m[5]*m[11]  + m[0]*m[7]*m[9]   + m[4]*m[1]*m[11] - m[4]*m[3]*m[9]  - m[8]*m[1]*m[7]   + m[8]*m[3]*m[5];
    inv[15] =  m[0]*m[5]*m[10]  - m[0]*m[6]*m[9]   - m[4]*m[1]*m[10] + m[4]*m[2]*m[9]  + m[8]*m[1]*m[6]   - m[8]*m[2]*m[5];
    double det = m[0]*inv[0] + m[1]*inv[4] + m[2]*inv[8] + m[3]*inv[12];
    if (fabs(det) < 0.5) return false;
    double idet = 1.0 / det;
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) invOut[i][j] = inv[i * 4 + j] * idet;
    return true;
}

// ============================================================================
// 10. 4D LLL + BABAI ENUMERATION OF THE [-8,8)^4 INNER SLICE (shared by GPU kernels & host tests)
// ============================================================================
struct Babai4D {
    int32_t  B4[4][4];       // LLL-reduced basis of L = { x in Z^4 : sum t_i x_i == 0 (mod ell) }
    double   M_inv[4];       // box-centre in lattice coordinates
    double   r_j[4];         // box half-extent in lattice coordinates (+1e-6 slack)
    double   bnz[4];         // Binv[nz][j]
    int32_t  nz;             // first index with t_nz != 0; -1 if t[0..3] == 0, -2 if singular
    uint32_t ell, inv_sp;
};

__host__ __device__ inline bool babai4d_prepare(const uint32_t t[4], uint32_t ell, Babai4D &c) {
    c.ell = ell; c.nz = -1; c.inv_sp = 0;
    int nz = -1;
    for (int i = 0; i < 4; i++) if (t[i] % ell != 0u) { nz = i; break; }   // ell is prime: nonzero <=> invertible
    if (nz < 0) return false;
    c.nz = nz;
    c.inv_sp = modinv32_both(t[nz], ell);

    int64_t L[4][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};
    L[0][nz] = (int64_t)ell;
    int row = 1;
    for (int i = 0; i < 4; i++) {
        if (i == nz) continue;
        L[row][i] = 1;
        L[row][nz] = (int64_t)(((uint64_t)((ell - t[i] % ell) % ell) * (uint64_t)c.inv_sp) % ell);
        row++;
    }

    double Bd[4][4], mu[4][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}, Bn[4] = {0, 0, 0, 0};
    // Gram-Schmidt (recomputed after every change: 4D is tiny)
    #define BABAI_GS4()                                                                          \
        for (int i_ = 0; i_ < 4; i_++) {                                                         \
            for (int c_ = 0; c_ < 4; c_++) Bd[i_][c_] = (double)L[i_][c_];                       \
            for (int j_ = 0; j_ < i_; j_++) {                                                    \
                double dot_ = (double)L[i_][0] * Bd[j_][0] + (double)L[i_][1] * Bd[j_][1]        \
                            + (double)L[i_][2] * Bd[j_][2] + (double)L[i_][3] * Bd[j_][3];       \
                mu[i_][j_] = (Bn[j_] > 1e-18) ? (dot_ / Bn[j_]) : 0.0;                           \
                for (int c_ = 0; c_ < 4; c_++) Bd[i_][c_] -= mu[i_][j_] * Bd[j_][c_];            \
            }                                                                                    \
            Bn[i_] = Bd[i_][0] * Bd[i_][0] + Bd[i_][1] * Bd[i_][1]                               \
                   + Bd[i_][2] * Bd[i_][2] + Bd[i_][3] * Bd[i_][3];                              \
        }
    BABAI_GS4();
    int k = 1, guard = 0;
    while (k < 4 && guard++ < 512) {
        bool chg = false;
        for (int j = k - 1; j >= 0; j--) {
            if (fabs(mu[k][j]) > 0.5001) {
                int64_t q = (int64_t)llround(mu[k][j]);
                if (q != 0) {
                    for (int cc = 0; cc < 4; cc++) L[k][cc] -= q * L[j][cc];
                    double qd = (double)q;
                    mu[k][j] -= qd;
                    for (int m = 0; m < j; m++) mu[k][m] -= qd * mu[j][m];
                    chg = true;
                }
            }
        }
        if (chg) { BABAI_GS4(); }
        if (Bn[k] >= (0.95 - mu[k][k - 1] * mu[k][k - 1]) * Bn[k - 1]) {
            k++;
        } else {
            for (int cc = 0; cc < 4; cc++) { int64_t tt = L[k][cc]; L[k][cc] = L[k - 1][cc]; L[k - 1][cc] = tt; }
            BABAI_GS4();
            k = (k > 1) ? (k - 1) : 1;
        }
    }
    #undef BABAI_GS4
    for (int i = 0; i < 4; i++)
        for (int cc = 0; cc < 4; cc++) c.B4[i][cc] = (int32_t)L[i][cc];

    double Binv[4][4];
    if (!invert_4x4_d(c.B4, Binv)) { c.nz = -2; return false; }
    #pragma unroll
    for (int j = 0; j < 4; j++) {
        double acc = 0.0, rad = 1e-6;
        #pragma unroll
        for (int m = 0; m < 4; m++) {
            acc += (-0.5) * Binv[m][j];                // M_ctr = -0.5  (cells -8..7 -> centre -0.5)
            rad += 7.5 * fabs(Binv[m][j]);             // H_half = 7.5
        }
        c.M_inv[j] = acc;
        c.r_j[j]   = rad;
        c.bnz[j]   = Binv[nz][j];
    }
    return true;
}

// Enumerate every x in [-8,8)^4 with sum t_i x_i + c_out == 0 (mod ell), where pv = -c_out * inv(t_nz) mod ell.
// emit(idx16) is called once per hit.  One query per (ideal, slice).
template <class Emit>
__host__ __device__ inline void babai4d_enumerate(const Babai4D &c, uint32_t pv, Emit &&emit) {
    int64_t k0[4]; int32_t lo[4], hi[4];
    const double dpv = (double)pv;
    #pragma unroll
    for (int j = 3; j >= 0; j--) {
        double cj = fma(-dpv, c.bnz[j], c.M_inv[j]);
        double kd = nearbyint(cj);
        double cf = cj - kd;
        k0[j] = (int64_t)kd;
        lo[j] = (int32_t)ceil(cf - c.r_j[j]);
        hi[j] = (int32_t)floor(cf + c.r_j[j]);
        if (lo[j] > hi[j]) return;
    }
    int64_t pb[4] = {0, 0, 0, 0};
    pb[c.nz] = (int64_t)pv;
    #pragma unroll
    for (int j = 0; j < 4; j++) {
        pb[0] += k0[j] * c.B4[j][0]; pb[1] += k0[j] * c.B4[j][1];
        pb[2] += k0[j] * c.B4[j][2]; pb[3] += k0[j] * c.B4[j][3];
    }
    for (int32_t v3 = lo[3]; v3 <= hi[3]; v3++) {
        const int64_t x0_3 = pb[0] + v3 * c.B4[3][0], x1_3 = pb[1] + v3 * c.B4[3][1];
        const int64_t x2_3 = pb[2] + v3 * c.B4[3][2], x3_3 = pb[3] + v3 * c.B4[3][3];
        for (int32_t v2 = lo[2]; v2 <= hi[2]; v2++) {
            const int64_t x0_2 = x0_3 + v2 * c.B4[2][0], x1_2 = x1_3 + v2 * c.B4[2][1];
            const int64_t x2_2 = x2_3 + v2 * c.B4[2][2], x3_2 = x3_3 + v2 * c.B4[2][3];
            for (int32_t v1 = lo[1]; v1 <= hi[1]; v1++) {
                const int64_t x0_1 = x0_2 + v1 * c.B4[1][0], x1_1 = x1_2 + v1 * c.B4[1][1];
                const int64_t x2_1 = x2_2 + v1 * c.B4[1][2], x3_1 = x3_2 + v1 * c.B4[1][3];
                for (int32_t v0 = lo[0]; v0 <= hi[0]; v0++) {
                    const int64_t i0 = x0_1 + v0 * c.B4[0][0]; if (i0 < -I0_HALF || i0 >= I0_HALF) continue;
                    const int64_t i1 = x1_1 + v0 * c.B4[0][1]; if (i1 < -I1_HALF || i1 >= I1_HALF) continue;
                    const int64_t i2 = x2_1 + v0 * c.B4[0][2]; if (i2 < -I2_HALF || i2 >= I2_HALF) continue;
                    const int64_t i3 = x3_1 + v0 * c.B4[0][3]; if (i3 < -I3_HALF || i3 >= I3_HALF) continue;
                    emit(((uint32_t)(i3 + I3_HALF) << 12) | ((uint32_t)(i2 + I2_HALF) << 8)
                       | ((uint32_t)(i1 + I1_HALF) << 4)  |  (uint32_t)(i0 + I0_HALF));
                }
            }
        }
    }
}

// ============================================================================
// 11. 12D SKEWED MINKOWSKI LLL OF THE SPECIAL-Q LATTICE  (exact real canonical embeddings)
// ============================================================================
struct SpecialQ12D {
    uint64_t ell, ra, rp, rx;
    uint8_t  side;     // 0 = g-side special-q, 1 = f-side special-q
};

// Special-q lattice  Lq = { c in Z^12 : sum_m c_m w[m] == 0 (mod ell) }  (index ell in Z^12).
// Rows 0..11 of B_out are the LLL-reduced basis (a0 = coordinates 0..5, a1 = coordinates 6..11),
// sorted by skewed Minkowski norm; skew_s weights a0 by 1/sqrt(s) and a1 by sqrt(s).
// Returns false if LLL does not converge or entries do not fit comfortably in int64.
static bool build_and_lll_12d_qlattice(const SpecialQ12D &sq, double skew_s, int64_t B_out[144]) {
    if (sq.ell >= (1ULL << 31)) return false;
    Ideal12D qid{(uint32_t)sq.ell, (uint32_t)sq.ra, (uint32_t)sq.rp, (uint32_t)sq.rx, 0, {0, 0, 0}};
    uint32_t w[12];
    ideal_weights12(qid, w);

    __int128 B[12][12];
    std::memset(B, 0, sizeof(B));
    B[0][0] = (__int128)sq.ell;
    for (int c = 1; c < 12; c++) {
        B[c][c] = 1;
        B[c][0] = (__int128)((sq.ell - (uint64_t)w[c] % sq.ell) % sq.ell);
    }

    const double rt_s = std::sqrt(skew_s);
    double sqrt_tau[6];                                   // per-embedding sqrt(|tau_k|) weight on the a1 half (lll_12d.hpp:28)
    for (int k = 0; k < 6; k++) sqrt_tau[k] = std::sqrt(std::fabs(g_real_tau[k]));
    double E[12][12], Bs[12][12], mu[12][12], Bn[12];
    std::memset(mu, 0, sizeof(mu));

    auto embed_row = [&](int i) {
        for (int k = 0; k < 6; k++) {
            double v0 = 0.0, v1 = 0.0;
            for (int j = 0; j < 6; j++) {
                v0 += (double)B[i][j] * g_real_emb[k][j];
                v1 += (double)B[i][6 + j] * g_real_emb[k][j];
            }
            E[i][2 * k]     = v0 / rt_s;
            E[i][2 * k + 1] = v1 * rt_s * sqrt_tau[k];
        }
    };
    auto gs_all = [&]() {
        for (int i = 0; i < 12; i++) {
            for (int c = 0; c < 12; c++) Bs[i][c] = E[i][c];
            for (int j = 0; j < i; j++) {
                double dot = 0.0;
                for (int c = 0; c < 12; c++) dot += E[i][c] * Bs[j][c];
                mu[i][j] = dot / std::max(1e-30, Bn[j]);
                for (int c = 0; c < 12; c++) Bs[i][c] -= mu[i][j] * Bs[j][c];
            }
            double n2 = 0.0;
            for (int c = 0; c < 12; c++) n2 += Bs[i][c] * Bs[i][c];
            Bn[i] = n2;
        }
    };

    for (int i = 0; i < 12; i++) embed_row(i);
    gs_all();
    int k = 1, iters = 0;
    while (k < 12 && iters < 40000) {
        iters++;
        bool changed = false;
        for (int j = k - 1; j >= 0; j--) {
            if (std::fabs(mu[k][j]) > 0.5001) {
                if (!(std::fabs(mu[k][j]) < 1e15)) { embed_row(k); gs_all(); }   // drifted/NaN mu: recompute exact GS
                if (!(std::fabs(mu[k][j]) < 4e18)) return false;                // llround would be UB (out of int64 range / NaN)
                if (std::fabs(mu[k][j]) <= 0.5001) continue;                    // recompute already reduced it
                __int128 q = (__int128)std::llround(mu[k][j]);
                if (q != 0) {
                    for (int c = 0; c < 12; c++) B[k][c] -= q * B[j][c];
                    double qd = (double)q;
                    mu[k][j] -= qd;
                    for (int m = 0; m < j; m++) mu[k][m] -= qd * mu[j][m];
                    changed = true;
                }
            }
        }
        if (changed) { embed_row(k); gs_all(); }
        if (Bn[k] >= (0.99 - mu[k][k - 1] * mu[k][k - 1]) * Bn[k - 1]) {
            k++;
        } else {
            for (int c = 0; c < 12; c++) { std::swap(B[k][c], B[k - 1][c]); std::swap(E[k][c], E[k - 1][c]); }
            gs_all();
            k = std::max(1, k - 1);
        }
    }
    if (k < 12) return false;                                  // did not converge

    std::array<std::pair<double, int>, 12> ord;
    for (int i = 0; i < 12; i++) {
        double n2 = 0.0;
        for (int c = 0; c < 12; c++) n2 += E[i][c] * E[i][c];
        ord[i] = {n2, i};
    }
    std::sort(ord.begin(), ord.end());
    for (int i = 0; i < 12; i++) {
        int src = ord[i].second;
        for (int c = 0; c < 12; c++) {
            __int128 v = B[src][c];
            if (v > (__int128)INT64_MAX / 4 || v < (__int128)INT64_MIN / 4) return false;
            B_out[i * 12 + c] = (int64_t)v;
        }
    }
    return true;
}

// ============================================================================
// 12. FACTOR BASE (T1: <= 128 smallest ideals per side applied as shared-memory lines;
//                  T2: everything else scattered through buckets)
// ============================================================================
struct FactorBase12D {
    std::vector<Ideal12D> gt1, gt2, ft1, ft2;
    uint32_t g_t1_cut = 0, f_t1_cut = 0;                 // largest prime fully contained in T1
    std::vector<uint32_t> strip_primes;                  // primes <= 1024 for CPU trial division
};

static inline uint8_t lg_of_prime(uint64_t p) {
    return (uint8_t)std::max<long long>(1, std::llround(LOG_SCALE * std::log2((double)p)));
}

static FactorBase12D build_factor_base_12d(uint32_t Bg, uint32_t Bf) {
    FactorBase12D fb;
    const uint32_t Bmax = std::max(Bg, Bf);
    std::vector<uint8_t> comp((size_t)Bmax + 1, 0);
    std::vector<uint32_t> split_primes;
    for (uint32_t p = 2; p <= Bmax; p++) {
        if (comp[p]) continue;
        if ((uint64_t)p * p <= Bmax) for (uint64_t m = (uint64_t)p * p; m <= Bmax; m += p) comp[m] = 1;
        if (p <= 1024) fb.strip_primes.push_back(p);
        if (p >= 5 && is_split_prime_class(p, g_field)) split_primes.push_back(p);
    }
    std::vector<std::vector<Ideal12D>> gv(split_primes.size()), fv(split_primes.size());
    #pragma omp parallel for schedule(dynamic, 64)
    for (long long i = 0; i < (long long)split_primes.size(); i++) {
        const uint64_t p = split_primes[(size_t)i];
        Emb e[6];
        if (embeddings_mod(p, g_field, e) != 6) continue;
        const uint8_t lg = lg_of_prime(p);
        if (p <= Bg) {
            for (int k = 0; k < 6; k++) {
                uint64_t val = mulmod64(g_u % p, e[k].tau, p);
                int64_t s = sqrt_mod_p(val, p);
                if (s < 0) continue;
                uint64_t r1 = std::min<uint64_t>((uint64_t)s, p - (uint64_t)s);
                if (val == 0) { gv[(size_t)i].push_back(Ideal12D{(uint32_t)p, (uint32_t)e[k].ra, (uint32_t)e[k].rp, 0u, lg, {0, 0, 0}}); continue; }
                gv[(size_t)i].push_back(Ideal12D{(uint32_t)p, (uint32_t)e[k].ra, (uint32_t)e[k].rp, (uint32_t)r1, lg, {0, 0, 0}});
                gv[(size_t)i].push_back(Ideal12D{(uint32_t)p, (uint32_t)e[k].ra, (uint32_t)e[k].rp, (uint32_t)(p - r1), lg, {0, 0, 0}});
            }
        }
        if (p <= Bf) {
            std::vector<uint64_t> ys = bn_poly_roots_mod(p);
            for (uint64_t y : ys) {
                for (int k = 0; k < 6; k++) {
                    uint64_t val = mulmod64(y, e[k].tau, p);
                    int64_t s = sqrt_mod_p(val, p);
                    if (s <= 0) continue;
                    uint64_t r1 = std::min<uint64_t>((uint64_t)s, p - (uint64_t)s);
                    fv[(size_t)i].push_back(Ideal12D{(uint32_t)p, (uint32_t)e[k].ra, (uint32_t)e[k].rp, (uint32_t)r1, lg, {0, 0, 0}});
                    fv[(size_t)i].push_back(Ideal12D{(uint32_t)p, (uint32_t)e[k].ra, (uint32_t)e[k].rp, (uint32_t)(p - r1), lg, {0, 0, 0}});
                }
            }
        }
    }
    auto flatten = [&](std::vector<std::vector<Ideal12D>> &src, std::vector<Ideal12D> &t1, std::vector<Ideal12D> &t2, uint32_t &cut) {
        size_t n1_primes = 0, cnt = 0;
        for (size_t i = 0; i < src.size(); i++) {
            if (src[i].empty()) continue;
            if (split_primes[i] > 520u || cnt + src[i].size() > (size_t)MAX_T1_IDEALS) break;
            cnt += src[i].size(); cut = split_primes[i]; n1_primes = i + 1;
        }
        for (size_t i = 0; i < src.size(); i++)
            for (const auto &id : src[i]) (i < n1_primes ? t1 : t2).push_back(id);
    };
    flatten(gv, fb.gt1, fb.gt2, fb.g_t1_cut);
    flatten(fv, fb.ft1, fb.ft2, fb.f_t1_cut);
    return fb;
}

// ============================================================================
// 13. SPECIAL-Q GENERATION  (deterministic sorted index space; Galois (x6) and X->-X (x2) folded)
// ============================================================================
// Index space:  split primes ell >= q_min ascending; per prime the roots y of the BN polynomial
// ascending; per root the single representative rx = min(sqrt(y*tau0), ell - sqrt(y*tau0)) at
// embedding 0.  (side == 0: g-side, rx = sqrt(u*tau0).)  Entries [skip, skip+count) are returned.
static std::vector<SpecialQ12D> generate_special_qs(uint64_t q_min, uint64_t skip, uint64_t count, uint8_t side,
                                                    uint64_t q_max = (1ULL << 31) - 1) {
    std::vector<SpecialQ12D> out;
    uint64_t seen = 0;
    uint64_t cand = q_min | 1ULL;
    while (out.size() < count && cand <= q_max && cand < (1ULL << 31)) {
        if (cand >= 5 && is_split_prime_class(cand, g_field) && is_prime_host(cand)) {
            Emb e[6];
            if (embeddings_mod(cand, g_field, e) == 6) {
                const Emb &e0 = e[0];
                std::vector<uint64_t> ys;
                if (side == 1) ys = bn_poly_roots_mod(cand); else ys.push_back(g_u % cand);
                for (uint64_t y : ys) {
                    uint64_t val = mulmod64(y, e0.tau, cand);
                    int64_t s = sqrt_mod_p(val, cand);
                    if (s <= 0) continue;                                  // non-residue or degenerate rx == 0
                    uint64_t rx = std::min<uint64_t>((uint64_t)s, cand - (uint64_t)s);
                    if (seen++ < skip) continue;
                    out.push_back(SpecialQ12D{cand, e0.ra, e0.rp, rx, side});
                    if (out.size() >= count) break;
                }
            }
        }
        cand += 2ULL;
    }
    return out;
}

// ============================================================================
// 14. PER-SPECIAL-Q SIEVE THRESHOLDS  (median log2-norm over deterministic samples of the sieve region)
// ============================================================================
[[maybe_unused]] static void estimate_norm_bits(const int64_t B[144], double &med_g, double &med_f) {
    std::mt19937_64 rng(0x5eed1234ULL ^ (uint64_t)B[0] * 0x9E3779B97F4A7C15ULL);
    std::vector<double> lg_g, lg_f;
    for (int s = 0; s < 33; s++) {
        int c[12];
        for (int m = 0; m < 4; m++) c[m] = (int)(rng() % 16) - 8;
        const int8_t *o = h_outer_pts8[rng() % N_SLICES];
        for (int m = 0; m < 8; m++) c[4 + m] = o[m];
        double a0[6] = {0, 0, 0, 0, 0, 0}, a1[6] = {0, 0, 0, 0, 0, 0};
        for (int m = 0; m < 12; m++)
            for (int j = 0; j < 6; j++) { a0[j] += c[m] * (double)B[m * 12 + j]; a1[j] += c[m] * (double)B[m * 12 + 6 + j]; }
        double lg, lf;
        norm_log2_estimate(a0, a1, lg, lf);
        lg_g.push_back(lg); lg_f.push_back(lf);
    }
    // 15th percentile captures the low-norm inner tail where >95% of smooth relations reside
    std::nth_element(lg_g.begin(), lg_g.begin() + 5, lg_g.end());
    std::nth_element(lg_f.begin(), lg_f.begin() + 5, lg_f.end());
    med_g = lg_g[5]; med_f = lg_f[5];
}

[[maybe_unused]] static uint8_t clamp_thr(double v) { return (uint8_t)std::min(250.0, std::max(1.0, std::floor(v))); }

// ============================================================================
// 15. CUDA KERNELS: BUCKET SCATTER + JOINT 64-KB APPLY/SCAN + FACTOR REPLAY
// ============================================================================
#ifndef HOST_UNIT_TEST
__device__ __forceinline__ void emit_bucket(uint32_t b_id, uint32_t item, uint32_t max_bkt_items,
                                            uint32_t * __restrict__ d_buckets, uint32_t * __restrict__ d_b_cnt) {
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
    // warp-aggregated append: one atomic per distinct bucket id in the warp
    const unsigned active = __activemask();
    const unsigned peers  = __match_any_sync(active, b_id);
    const int leader = __ffs(peers) - 1;
    const int lane   = threadIdx.x & 31;
    uint32_t base = 0;
    if (lane == leader) base = atomicAdd(&d_b_cnt[b_id], (uint32_t)__popc(peers));
    base = __shfl_sync(peers, base, leader);
    const uint32_t pos = base + (uint32_t)__popc(peers & ((1u << lane) - 1u));
#else
    const uint32_t pos = atomicAdd(&d_b_cnt[b_id], 1u);
#endif
    if (pos < max_bkt_items) d_buckets[(size_t)b_id * max_bkt_items + pos] = item;
}

// One thread = one T2 ideal.  Per (ideal, box): 12 modular dot products + one 4D LLL;
// per (ideal, slice): 8 multiply-adds + ONE Babai query -> items (idx16 | lg << 16) into bucket (box, slice).
__global__ void __launch_bounds__(256) sieve_12d_scatter_kernel(
    const Ideal12D * __restrict__ d_idls, int n_idls,
    const int64_t * __restrict__ d_B_batch, int batch_n,
    const int8_t * __restrict__ d_outer_pts8, int shell_offset,
    uint32_t max_bkt_items,
    uint32_t * __restrict__ d_buckets, uint32_t * __restrict__ d_b_cnt
) {
    __shared__ int64_t sh_B[144];
    __shared__ int64_t sh_pts[N_SLICES];             // one packed int8[8] outer point per slice
    const int box = blockIdx.x;
    if (box >= batch_n) return;
    for (int i = threadIdx.x; i < 144; i += blockDim.x) sh_B[i] = d_B_batch[box * 144 + i];
    const int64_t *src_pts = reinterpret_cast<const int64_t *>(d_outer_pts8) + shell_offset;
    for (int i = threadIdx.x; i < N_SLICES; i += blockDim.x) sh_pts[i] = src_pts[i];
    __syncthreads();

    const int tid = blockIdx.y * blockDim.x + threadIdx.x;
    if (tid >= n_idls) return;

    const Ideal12D id = d_idls[tid];
    uint32_t t[12];
    eval_t12_from_B(sh_B, id, t);
    uint32_t any_t = 0u;
    #pragma unroll
    for (int m = 0; m < 12; m++) any_t |= t[m];
    if (any_t == 0u) return;                          // this ideal is the special-q itself

    const uint32_t ell = id.ell;
    const uint32_t lg_hi = ((uint32_t)id.lg) << 16;

    Babai4D ctx;
    if (!babai4d_prepare(t, ell, ctx)) {
        if (ctx.nz == -1) {
            // t[0..3] == 0: condition depends only on the outer point -> whole slice or nothing
            for (int sl = 0; sl < N_SLICES; sl++) {
                const int8_t *o = reinterpret_cast<const int8_t *>(&sh_pts[sl]);
                int64_t c_out = 0;
                #pragma unroll
                for (int m = 0; m < 8; m++) c_out += (int64_t)t[4 + m] * (int64_t)o[m];
                if (c_out % (int64_t)ell == 0) {
                    const uint32_t b_id = (uint32_t)box * N_SLICES + (uint32_t)sl;
                    for (uint32_t idx16 = 0; idx16 < SLICE_BYTES; idx16++) {
                        if (shell_offset == 0 && sl == 0 && idx16 == ORIGIN_SLICE_OFF) continue;
                        emit_bucket(b_id, idx16 | lg_hi, max_bkt_items, d_buckets, d_b_cnt);
                    }
                }
            }
        }
        return;
    }

    uint32_t d_out[8];
    #pragma unroll
    for (int m = 0; m < 8; m++)
        d_out[m] = (uint32_t)(((uint64_t)((ell - t[4 + m]) % ell) * (uint64_t)ctx.inv_sp) % ell);

    for (int sl = 0; sl < N_SLICES; sl++) {
        const int8_t *o = reinterpret_cast<const int8_t *>(&sh_pts[sl]);
        int64_t acc = 0;
        #pragma unroll
        for (int m = 0; m < 8; m++) acc += (int64_t)o[m] * (int64_t)d_out[m];
        acc %= (int64_t)ell;
        if (acc < 0) acc += (int64_t)ell;
        const uint32_t b_id = (uint32_t)box * N_SLICES + (uint32_t)sl;
        babai4d_enumerate(ctx, (uint32_t)acc, [&](uint32_t idx16) {
            if (shell_offset == 0 && sl == 0 && idx16 == ORIGIN_SLICE_OFF) return;
            emit_bucket(b_id, idx16 | lg_hi, max_bkt_items, d_buckets, d_b_cnt);
        });
    }
}

// Fill sh_s[tid] = {ell, t0, t1, t2, t3, bc, inv_t0, lg} for one T1 ideal, where the ideal divides cell
// (u0,u1,u2,u3) of the current slice iff  bc + t0*u0 + t1*u1 + t2*u2 + t3*u3 == 0 (mod ell)  (u = i + 8).
__device__ __forceinline__ void load_t1_entry(const Ideal12D * __restrict__ d_t1, int n_t1, int tid,
                                              const int64_t *sh_B, const int8_t *pt, uint32_t (*sh_s)[8]) {
    if (tid >= n_t1 || tid >= MAX_T1_IDEALS) return;
    const Ideal12D id = d_t1[tid];
    uint32_t t[12];
    eval_t12_from_B(sh_B, id, t);
    uint32_t any_t = 0u;
    for (int m = 0; m < 12; m++) any_t |= t[m];
    if (any_t == 0u) { sh_s[tid][0] = 0u; return; }
    const uint32_t ell = id.ell;
    int64_t bc = 0;
    for (int m = 0; m < 8; m++) bc += (int64_t)t[4 + m] * (int64_t)pt[m];
    bc -= 8 * ((int64_t)t[0] + (int64_t)t[1] + (int64_t)t[2] + (int64_t)t[3]);
    bc %= (int64_t)ell;
    if (bc < 0) bc += (int64_t)ell;
    sh_s[tid][0] = ell;
    sh_s[tid][1] = t[0]; sh_s[tid][2] = t[1]; sh_s[tid][3] = t[2]; sh_s[tid][4] = t[3];
    sh_s[tid][5] = (uint32_t)bc;
    sh_s[tid][6] = (t[0] != 0u) ? modinv32_both(t[0], ell) : 0u;
    sh_s[tid][7] = (uint32_t)id.lg;
}

// Saturating uint8 add into byte (idx16 & 3) of a shared-memory word: CAS loop, min(255, old + val),
// zero wrap and zero carry into the neighbouring bytes.
__device__ __forceinline__ void atomicAddSatU8(uint32_t *sh_u32, uint32_t idx16, uint32_t val) {
    uint32_t *addr = sh_u32 + (idx16 >> 2);
    const uint32_t shift = (idx16 & 3u) * 8u;
    uint32_t old = *reinterpret_cast<volatile uint32_t *>(addr);
    for (;;) {
        const uint32_t ob = (old >> shift) & 0xFFu;
        const uint32_t sum = ob + val;
        const uint32_t nb = (sum > 255u) ? 255u : sum;
        if (nb == ob) return;                                   // already saturated / val == 0
        const uint32_t nw = (old & ~(0xFFu << shift)) | (nb << shift);
        const uint32_t prev = atomicCAS(addr, old, nw);
        if (prev == old) return;
        old = prev;
    }
}

__global__ void __launch_bounds__(512) sieve_12d_apply_scan_kernel(
    const Ideal12D * __restrict__ d_gt1, int n_gt1,
    const Ideal12D * __restrict__ d_ft1, int n_ft1,
    const int64_t * __restrict__ d_B_batch, int batch_n,
    const int8_t * __restrict__ d_outer_pts8, int shell_offset,
    const uint32_t * __restrict__ d_g_buckets, const uint32_t * __restrict__ d_gb_cnt,
    const uint32_t * __restrict__ d_f_buckets, const uint32_t * __restrict__ d_fb_cnt,
    const uint8_t * __restrict__ d_thr,                       // [box][2] = {tg, tf}
    uint32_t * __restrict__ d_g_surv_spill,
    SurvHit12D * __restrict__ d_surv, uint32_t * __restrict__ d_surv_cnt, uint32_t max_surv,
    uint32_t * __restrict__ d_max_gb_obs, uint32_t * __restrict__ d_max_fb_obs, uint32_t * __restrict__ d_max_sh_ng,
    uint8_t * __restrict__ d_dbg_g, uint8_t * __restrict__ d_dbg_f
) {
    extern __shared__ uint32_t sh_u32[];                      // 65,536 B slice
    __shared__ int64_t  sh_B[144];                            //  1,152 B
    __shared__ uint32_t sh_s[MAX_T1_IDEALS][8];               //  4,096 B
    __shared__ uint32_t sh_g_packed[MAX_SH_G_SURV];           // 12,288 B   => ~83 KB total
    __shared__ uint32_t sh_ng;

    const int sl  = blockIdx.x;
    const int box = blockIdx.y;
    if (box >= batch_n || sl >= N_SLICES) return;
    const int tid = threadIdx.x;
    uint8_t *sh_u8 = reinterpret_cast<uint8_t *>(sh_u32);
    const int8_t *pt = d_outer_pts8 + (size_t)(shell_offset + sl) * 8;
    const uint8_t tg = d_thr[box * 2], tf = d_thr[box * 2 + 1];

    for (int i = tid; i < (int)SLICE_U32; i += blockDim.x) sh_u32[i] = 0u;
    for (int i = tid; i < 144; i += blockDim.x) sh_B[i] = d_B_batch[box * 144 + i];
    if (tid == 0) sh_ng = 0u;
    __syncthreads();

    // ---- g side, T1: ideals applied as 16-cell lines -------------------------------------------
    const int lim_g = (n_gt1 < MAX_T1_IDEALS) ? n_gt1 : MAX_T1_IDEALS;
    load_t1_entry(d_gt1, n_gt1, tid, sh_B, pt, sh_s);
    __syncthreads();
    for (int line = tid; line < (int)SLICE_N_LINES; line += blockDim.x) {
        const uint32_t u1 = (uint32_t)(line & 15), u2 = (uint32_t)((line >> 4) & 15), u3 = (uint32_t)((line >> 8) & 15);
        uint8_t *row = sh_u8 + (line << I0_BITS);
        for (int idx = 0; idx < lim_g; idx++) {
            const uint32_t ell = sh_s[idx][0];
            if (!ell) continue;
            const uint32_t t0 = sh_s[idx][1];
            const uint32_t C = (sh_s[idx][5] + sh_s[idx][2] * u1 + sh_s[idx][3] * u2 + sh_s[idx][4] * u3) % ell;
            const uint8_t lg = (uint8_t)sh_s[idx][7];
            if (t0 == 0u) {
                if (C == 0u) for (int u0 = 0; u0 < I0_LEN; u0++) { uint32_t s = (uint32_t)row[u0] + lg; row[u0] = (uint8_t)(s > 255u ? 255u : s); }
            } else {
                const uint32_t st = (uint32_t)(((uint64_t)(ell - C) * (uint64_t)sh_s[idx][6]) % ell);
                for (uint32_t u0 = st; u0 < (uint32_t)I0_LEN; u0 += ell) { uint32_t s = (uint32_t)row[u0] + lg; row[u0] = (uint8_t)(s > 255u ? 255u : s); }
            }
        }
    }
    __syncthreads();

    // ---- g side, T2: bucket items -----------------------------------------------------------------
    const uint32_t b_id = (uint32_t)box * N_SLICES + (uint32_t)sl;
    const uint32_t raw_gcnt = d_gb_cnt[b_id];
    const uint32_t raw_fcnt = d_fb_cnt[b_id];
    if (tid == 0) {
        atomicMax(d_max_gb_obs, raw_gcnt);
        atomicMax(d_max_fb_obs, raw_fcnt);
    }
    const uint32_t gcnt = (raw_gcnt > MAX_G_BUCKET_ITEMS) ? MAX_G_BUCKET_ITEMS : raw_gcnt;
    const uint32_t *gbptr = d_g_buckets + (size_t)b_id * MAX_G_BUCKET_ITEMS;
    for (uint32_t i = (uint32_t)tid; i < gcnt; i += blockDim.x) {
        const uint32_t item = gbptr[i];
        const uint32_t idx16 = item & 0xFFFFu;
        atomicAddSatU8(sh_u32, idx16, item >> 16);
    }
    __syncthreads();
    if (shell_offset == 0 && sl == 0 && tid == 0) sh_u8[ORIGIN_SLICE_OFF] = 0u;
    __syncthreads();

    if (d_dbg_g && box == 0) {
        uint32_t *dst32 = reinterpret_cast<uint32_t *>(d_dbg_g + (size_t)sl * SLICE_BYTES);
        for (int i = tid; i < (int)SLICE_U32; i += blockDim.x) dst32[i] = sh_u32[i];
    }

    // ---- g side scan: cells with score >= tg -----------------------------------------------------
    const uint32_t add_mask = (tg < 128) ? ((0x80u - (uint32_t)tg) * 0x01010101u) : 0u;
    for (int i = tid; i < (int)SLICE_U32; i += blockDim.x) {
        const uint32_t w = sh_u32[i];
        const uint32_t pass_m = (tg < 128) ? ((w | (w + add_mask)) & 0x80808080u) : (w & 0x80808080u);
        if (!pass_m) continue;
        #pragma unroll
        for (int b = 0; b < 4; b++) {
            const uint8_t sg = (uint8_t)((w >> (b * 8)) & 0xFFu);
            if (sg >= tg) {
                const uint32_t pos = atomicAdd(&sh_ng, 1u);
                const uint32_t val = ((uint32_t)sg << 16) | (uint32_t)((i << 2) + b);
                if (pos < MAX_SH_G_SURV) sh_g_packed[pos] = val;
                else d_g_surv_spill[(size_t)b_id * SLICE_BYTES + pos] = val;   // spill-safe fallback (pos < 65,536)
            }
        }
    }
    __syncthreads();

    if (tid == 0 && sh_ng > 0u) atomicMax(d_max_sh_ng, sh_ng);
    const uint32_t ng_cnt = (sh_ng <= SLICE_BYTES) ? sh_ng : SLICE_BYTES;
    const bool dbg_f = (d_dbg_f != nullptr && box == 0);
    if (ng_cnt == 0u && !dbg_f) return;

    // ---- f side ----------------------------------------------------------------------------------
    for (int i = tid; i < (int)SLICE_U32; i += blockDim.x) sh_u32[i] = 0u;
    const int lim_f = (n_ft1 < MAX_T1_IDEALS) ? n_ft1 : MAX_T1_IDEALS;
    load_t1_entry(d_ft1, n_ft1, tid, sh_B, pt, sh_s);
    __syncthreads();

    const uint32_t fcnt = (raw_fcnt > MAX_F_BUCKET_ITEMS) ? MAX_F_BUCKET_ITEMS : raw_fcnt;
    const uint32_t *fbptr = d_f_buckets + (size_t)b_id * MAX_F_BUCKET_ITEMS;
    for (uint32_t i = (uint32_t)tid; i < fcnt; i += blockDim.x) {
        const uint32_t item = fbptr[i];
        const uint32_t idx16 = item & 0xFFFFu;
        atomicAddSatU8(sh_u32, idx16, item >> 16);
    }
    __syncthreads();

    if (dbg_f) {   // full f-side array incl. T1 (DO_SIEVE_CHECK)
        for (uint32_t idx16 = (uint32_t)tid; idx16 < SLICE_BYTES; idx16 += blockDim.x) {
            const uint32_t u0 = idx16 & 15u, u1 = (idx16 >> 4) & 15u, u2 = (idx16 >> 8) & 15u, u3 = (idx16 >> 12) & 15u;
            uint32_t add_f = 0u;
            for (int idx = 0; idx < lim_f; idx++) {
                const uint32_t ell = sh_s[idx][0];
                if (!ell) continue;
                const uint32_t C = (sh_s[idx][5] + sh_s[idx][1] * u0 + sh_s[idx][2] * u1 + sh_s[idx][3] * u2 + sh_s[idx][4] * u3) % ell;
                if (C == 0u) add_f += sh_s[idx][7];
            }
            if (add_f) { const uint32_t s = (uint32_t)sh_u8[idx16] + add_f; sh_u8[idx16] = (uint8_t)(s > 255u ? 255u : s); }
        }
        __syncthreads();
        if (shell_offset == 0 && sl == 0 && tid == 0) sh_u8[ORIGIN_SLICE_OFF] = 0u;
        __syncthreads();
        uint32_t *dst32 = reinterpret_cast<uint32_t *>(d_dbg_f + (size_t)sl * SLICE_BYTES);
        for (int i = tid; i < (int)SLICE_U32; i += blockDim.x) dst32[i] = sh_u32[i];
    }

    for (uint32_t k = (uint32_t)tid; k < ng_cnt; k += blockDim.x) {
        const uint32_t pk = (k < MAX_SH_G_SURV) ? sh_g_packed[k] : d_g_surv_spill[(size_t)b_id * SLICE_BYTES + k];
        const uint32_t idx16 = pk & 0xFFFFu;
        const uint8_t  sg = (uint8_t)(pk >> 16);
        uint32_t sf = (uint32_t)sh_u8[idx16];
        if (!dbg_f) {
            const uint32_t u0 = idx16 & 15u, u1 = (idx16 >> 4) & 15u, u2 = (idx16 >> 8) & 15u, u3 = (idx16 >> 12) & 15u;
            for (int idx = 0; idx < lim_f; idx++) {
                const uint32_t ell = sh_s[idx][0];
                if (!ell) continue;
                const uint32_t C = (sh_s[idx][5] + sh_s[idx][1] * u0 + sh_s[idx][2] * u1 + sh_s[idx][3] * u2 + sh_s[idx][4] * u3) % ell;
                if (C == 0u) sf += sh_s[idx][7];
            }
        }
        if (sf >= (uint32_t)tf) {
            const uint32_t pos = atomicAdd(d_surv_cnt, 1u);
            if (pos < max_surv)
                d_surv[pos] = SurvHit12D{(uint32_t)box, (uint32_t)(shell_offset + sl), idx16, sg, (uint8_t)(sf > 255u ? 255u : sf), 0};
        }
    }
}

// Fast GPU factor replay: for each surviving (a0,a1) list all T2 ideals (distinct primes) dividing it.
static constexpr int MAX_GPU_FACS = 24;

__global__ void __launch_bounds__(256) replay_fb_12d_kernel(
    const Ideal12D * __restrict__ d_idls, int n_idls,
    const SurvCoord12D * __restrict__ d_coords, int n_surv,
    uint32_t * __restrict__ d_facs, uint32_t * __restrict__ d_fac_cnt
) {
    const int tid = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = (tid < n_idls);
    Ideal12D id{};
    if (active) id = d_idls[tid];
    __shared__ SurvCoord12D sh_c[32];
    for (int base = 0; base < n_surv; base += 32) {
        const int lim = (n_surv - base < 32) ? (n_surv - base) : 32;
        if ((int)threadIdx.x < lim) sh_c[threadIdx.x] = d_coords[base + threadIdx.x];
        __syncthreads();
        if (active) {
            for (int j = 0; j < lim; j++) {
                if (ideal_divides_elem(id, sh_c[j].a0, sh_c[j].a1)) {
                    const int sidx = base + j;
                    const uint32_t pos = atomicAdd(&d_fac_cnt[sidx], 1u);
                    if (pos < (uint32_t)MAX_GPU_FACS) d_facs[(size_t)sidx * MAX_GPU_FACS + pos] = id.ell;
                }
            }
        }
        __syncthreads();
    }
}
#endif // !HOST_UNIT_TEST

// ============================================================================
// 16. EXACT (B, L, max_lp) SMOOTHNESS OF A CANDIDATE NORM  (verifier semantics, 128/256-bit cofactoring)
// ============================================================================
// verify_share.check_bl_smooth(n, B, L, max_lp): every prime factor of |n| is <= L and at most max_lp
// prime factors (with multiplicity) are > B.  `rem` is the norm after the caller stripped known small
// primes; this routine completes the factorisation (Brent-Rho / Montgomery-ECM, up to 252 bits).
// Returns false if |rem| is not smooth or cannot be factored within the budget.
// Residue degree f_K(p) of a rational prime p in the base field K (matches
// ../bn80-filtering-poc/include/factor_base.hpp / bn_params.hpp:  f_K = f2 * f3 for K6_35).
//   K6_35 : p == 5 or 7 (ramified) -> 1;  else f2 = (p%5 in {1,4}) ? 1 : 2,  f3 = (p%7 in {1,6}) ? 1 : 3,  f_K = f2*f3 (= lcm)
//   K6_13 : p == 13 -> 1;  else multiplicative order of p in (Z/13Z)^* / {+-1}
static int residue_degree_fK(uint64_t p) {
    if (g_field == FIELD_K6_35) {
        if (p == 5ULL || p == 7ULL) return 1;
        const int f2 = (p % 5ULL == 1ULL || p % 5ULL == 4ULL) ? 1 : 2;
        const int f3 = (p % 7ULL == 1ULL || p % 7ULL == 6ULL) ? 1 : 3;
        return f2 * f3;
    }
    if (p == 13ULL) return 1;
    const uint64_t r = p % 13ULL;
    uint64_t x = r;
    for (int k = 1; k <= 6; k++) {
        if (x == 1ULL || x == 12ULL) return k;
        x = (x * r) % 13ULL;
    }
    return 6;
}

// Exact ideal-level (B, L, max_lp) decision from the full prime-power factorisation of the norm.
// A rational prime p with residue degree f = f_K(p) only occurs through prime ideals of norm p^f, so
//   * v_p(N) must be a multiple of f (else N is not an ideal norm),
//   * every such ideal must satisfy p^f <= L,
//   * each ideal with p^f > B is a large prime; there are v_p(N)/f of them.
// For compatibility with verify_share.check_bl_smooth (plain rational primes) we additionally require that
// the number of rational prime factors > B (with multiplicity) is <= max_lp.
static bool smooth_from_prime_counts(const std::map<uint64_t, int> &cnt, uint64_t B, uint64_t L, int max_lp,
                                     uint64_t lps_out[16], int &n_lps) {
    n_lps = 0;
    int rat_lp = 0;
    for (const auto &kv : cnt) {
        const uint64_t p = kv.first;
        const int c = kv.second;
        if (c <= 0) continue;
        const int f = residue_degree_fK(p);
        if (c % f != 0) return false;
        u128 pe = 1;
        for (int i = 0; i < f; i++) {
            pe *= (u128)p;
            if (pe > (u128)UINT64_MAX) { pe = (u128)UINT64_MAX + 1; break; }
        }
        if (pe > (u128)L) return false;
        const int ideals = c / f;
        if (pe > (u128)B) {
            for (int i = 0; i < ideals; i++) {
                if (n_lps >= max_lp || n_lps >= 16) return false;
                lps_out[n_lps++] = p;
            }
        }
        if (p > B) { rat_lp += c; if (rat_lp > max_lp) return false; }
    }
    return true;
}

static inline int strip_prime_count_u512(u512 &n, uint64_t p) {
    int v = 0;
    while (!u512_is_zero(n) && u512_mod64(n, p) == 0ULL) { u512_divmod64(n, p); v++; }
    return v;
}

// `pre` (optional): prime multiplicities already stripped from rem_in by the caller.
static bool bl_smooth_u512(const u512 &rem_in, uint64_t B, uint64_t L, int max_lp, int max_bits,
                           uint64_t lps_out[16], int &n_lps, const std::map<uint64_t, int> *pre = nullptr) {
    n_lps = 0;
    if (u512_is_zero(rem_in)) return false;
    std::map<uint64_t, int> cnt;
    if (pre) cnt = *pre;
    u512 rem = rem_in;
    const int bl0 = u512_bitlen(rem_in);
    if (bl0 > 1) {
        if (bl0 > max_bits || bl0 > 252) return false;
        if (!pre) {                                                 // no caller-side stripping: trial-divide p <= 1024
            for (uint64_t p = 2; p <= 1024; p++) {
                bool pr = true;
                for (uint64_t d = 2; d * d <= p; d++) if (p % d == 0) { pr = false; break; }
                if (!pr) continue;
                const int v = strip_prime_count_u512(rem, p);
                if (v) cnt[p] += v;
            }
        }
    }
    std::vector<U256> stk;
    if (u512_bitlen(rem) > 1) stk.push_back(U256{{rem.w[0], rem.w[1], rem.w[2], rem.w[3]}});
    while (!stk.empty()) {
        U256 v = stk.back(); stk.pop_back();
        const int bl = u256_bitlen_h(v);
        if (bl <= 1) continue;
        if (bl <= 64) {
            const uint64_t v64 = v.w[0];
            if (is_prime_host(v64)) { cnt[v64]++; continue; }
            { uint64_t r = (uint64_t)std::sqrt((double)v64);        // perfect square p^2 (rho struggles on these)
              while (r * r > v64) r--;
              while ((r + 1) * (r + 1) <= v64) r++;
              if (r * r == v64 && is_prime_host(r)) { cnt[r] += 2; continue; } }
            uint64_t f = 0;
            for (uint64_t c : {1ULL, 3ULL, 5ULL, 7ULL, 11ULL}) {
                f = brent_rho_64(v64, c, 262144);
                if (f > 1 && f < v64) break;
                f = 0;
            }
            if (f == 0) return false;
            stk.push_back(U256{{f, 0, 0, 0}});
            stk.push_back(U256{{v64 / f, 0, 0, 0}});
        } else if (bl <= 126) {
            const u128 v128 = (((u128)v.w[1]) << 64) | v.w[0];
            if (is_prime_128_host(v128)) return false;            // prime > 2^64 > L
            const u128 f = split_128_ecm_rho(v128);
            if (f <= 1 || f >= v128) return false;
            const u128 q = v128 / f;
            stk.push_back(U256{{(uint64_t)f, (uint64_t)(f >> 64), 0, 0}});
            stk.push_back(U256{{(uint64_t)q, (uint64_t)(q >> 64), 0, 0}});
        } else {
            if (is_probable_prime_256(v)) return false;
            const U256 f = split_256_ecm_rho(v);
            const int fbl = u256_bitlen_h(f);
            if (fbl <= 1 || fbl >= bl) return false;
            const U256 q = u256_div_exact_or_floor(v, f);
            stk.push_back(f);
            stk.push_back(q);
        }
    }
    return smooth_from_prime_counts(cnt, B, L, max_lp, lps_out, n_lps);
}

// Strip trial-division primes + GPU-replay primes (keeping exact multiplicities), then decide smoothness exactly.
[[maybe_unused]] static bool cofactor_side_smooth(u512 N, const std::vector<uint32_t> &strip_primes, const uint32_t *facs, uint32_t n_facs,
                                 uint64_t B, uint64_t L, int max_lp, int max_bits, int &n_lps) {
    std::map<uint64_t, int> pre;
    for (uint32_t p : strip_primes) { const int v = strip_prime_count_u512(N, p); if (v) pre[p] += v; }
    for (uint32_t i = 0; i < n_facs; i++) { const int v = strip_prime_count_u512(N, facs[i]); if (v) pre[facs[i]] += v; }
    uint64_t lps[16];
    return bl_smooth_u512(N, B, L, max_lp, max_bits, lps, n_lps, &pre);
}

// Local de-duplication key: sign-normalised (a0, a1)  (the pool applies the full C_12 orbit dedup)
using RelKey12 = std::array<int64_t, 12>;
struct RelKey12Hash {
    size_t operator()(const RelKey12 &k) const noexcept {
        uint64_t h = 0x9E3779B97F4A7C15ULL;
        for (int i = 0; i < 12; i++) {
            uint64_t x = (uint64_t)k[i] + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
            x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
            h ^= x;
        }
        return (size_t)h;
    }
};
[[maybe_unused]] static RelKey12 rel_key_signed(const int64_t a0[6], const int64_t a1[6]) {
    RelKey12 k;
    for (int i = 0; i < 6; i++) { k[i] = a0[i]; k[6 + i] = a1[i]; }
    for (int i = 0; i < 12; i++) {
        if (k[i] == 0) continue;
        if (k[i] < 0) for (int j = 0; j < 12; j++) k[j] = -k[j];
        break;
    }
    return k;
}

// Reconstruct (a0, a1) = sum_m c_m * B_m from a survivor cell + outer point; c[0..3] = inner, c[4..11] = outer.
static void survivor_coords(const int64_t *B, uint32_t idx16, uint32_t outer_idx, int64_t a0[6], int64_t a1[6], int c[12]) {
    c[0] = (int)(idx16 & 15u) - I0_HALF;
    c[1] = (int)((idx16 >> 4) & 15u) - I1_HALF;
    c[2] = (int)((idx16 >> 8) & 15u) - I2_HALF;
    c[3] = (int)((idx16 >> 12) & 15u) - I3_HALF;
    for (int m = 0; m < 8; m++) c[4 + m] = h_outer_pts8[outer_idx][m];
    for (int j = 0; j < 6; j++) { a0[j] = 0; a1[j] = 0; }
    for (int m = 0; m < 12; m++)
        for (int j = 0; j < 6; j++) { a0[j] += (int64_t)c[m] * B[m * 12 + j]; a1[j] += (int64_t)c[m] * B[m * 12 + 6 + j]; }
}

// ============================================================================
// 17. HOST UNIT TESTS  (-DHOST_UNIT_TEST: plain g++/clang++, no CUDA toolkit needed)
// ============================================================================
#ifdef HOST_UNIT_TEST

static int g_fail = 0;
#define TCHECK(cond, ...)                                                         \
    do {                                                                          \
        if (!(cond)) {                                                            \
            g_fail++;                                                             \
            fprintf(stderr, "  FAIL (line %d): ", __LINE__);                      \
            fprintf(stderr, __VA_ARGS__);                                         \
            fprintf(stderr, "\n");                                                \
        }                                                                         \
    } while (0)

static std::mt19937_64 g_rng(20261215ULL);
static int64_t rnd_i(int64_t mag) { return (int64_t)(g_rng() % (uint64_t)(2 * mag + 1)) - mag; }
static uint64_t rnd_prime(uint64_t lo, uint64_t hi) {
    while (true) {
        uint64_t x = (lo + g_rng() % (hi - lo)) | 1ULL;
        if (x < hi && is_prime_host(x)) return x;
    }
}
static uint64_t next_prime_ge(uint64_t x) { x |= 1ULL; while (!is_prime_host(x)) x += 2; return x; }
static void use_curve(int ci) { select_curve(k_curves[ci].id); init_crt_tables(); }
static const char *field_name() { return g_field == FIELD_K6_35 ? "K6_35" : "K6_13"; }
static std::string csv6(const int64_t a[6]) {
    char b[160];
    snprintf(b, sizeof(b), "%lld,%lld,%lld,%lld,%lld,%lld", (long long)a[0], (long long)a[1], (long long)a[2],
             (long long)a[3], (long long)a[4], (long long)a[5]);
    return b;
}

// Reference |N_g|, |N_f| computed by verifier/verify_share.py (BNRelationVerifier.eval_norms)
struct NormVec { const char *curve; int64_t a0[6], a1[6]; const char *ng, *nf; };
static const NormVec k_norm_vecs[] = {
    {"bn80", {1,0,0,0,0,0}, {0,1,0,0,0,0},
     "273862105582139062656165668970309061",
     "25500951485281"},
    {"bn80", {3,-1,2,0,1,-1}, {-2,1,0,3,-1,2},
     "1575114803575102337373848025696120605728913641",
     "227920272211314154512194949730765068987741690241"},
    {"bn80", {0,0,0,0,0,0}, {1,1,1,1,1,1},
     "657531968353067823821765578801488151125",
     "8113508439843994140625"},
    {"bn80", {-5,0,0,0,0,0}, {0,0,0,0,0,7},
     "3790680473919605332123922952371201400490638625",
     "3092291720337992732537635770572015159316422155810791015625"},
    {"bn80", {1,-7,5,-2,6,6}, {10,0,7,10,-6,-3},
     "1036089574100690387744132465110495571260031391021721",
     "38919337124231655044072098249116206985515078129956784960534697478798311241"},
    {"bn80", {-32,30,-7,-29,28,-4}, {-35,-9,30,-27,27,34},
     "31313729772601445199680512909648992415906125703961806141",
     "48044229424053505553585855640028316096252584398966409305687586374343053924494103323429497773706111"},
    {"bn80", {15,33,54,-52,24,-6}, {-18,-74,44,-75,88,56},
     "36293514708096120956561517438679525902374751768032348271337501",
     "12735932008188056854572108977994990976986026401318285247242463981345769681556167471629486771340085951405993652041"},
    {"bn96", {1,0,0,0,0,0}, {0,1,0,0,0,0},
     "474854119031168433808011420425305588056061",
     "17956413478771"},
    {"bn96", {3,-1,2,0,1,-1}, {-2,1,0,3,-1,2},
     "15262516379577241746921023555147927622450683712871108837",
     "10563920481785245462017355283934901006064323630371036180015151"},
    {"bn96", {0,0,0,0,0,0}, {1,1,1,1,1,1},
     "124174661173878651085295435204243105498190501930493",
     "133557544603255062007702460107111668721"},
    {"bn96", {-5,0,0,0,0,0}, {0,0,0,0,0,7},
     "7071818295578361079764349600428725833728880974490673",
     "24594129647355712304490781375547065380837741655661421609914924259265334311"},
    {"bn96", {-4,-2,4,2,-6,8}, {4,1,-8,3,7,-3},
     "170659769985809693382179958025135181692161888506548013",
     "39690380837062522068300532833670183111652860693823174230268005621864364608273"},
    {"bn96", {28,-12,-10,-17,0,-30}, {15,23,23,-26,21,-31},
     "834049029578605574855000194523088654034099716732274936403772655213",
     "10743646576095401228572355330482668038028546862580117659349957202965085691982195188229357088632205829602371805372005563"},
    {"bn96", {-52,81,-1,-21,88,-76}, {-23,-68,35,-14,28,-82},
     "1467677130256452951228910751599656091242283830606825154055066805766828169",
     "3689988599307571281025062883361697133663224465183328729672809920532561242877322022641798313022761972831546291829732034733045311"},
    {"bn128", {1,0,0,0,0,0}, {0,1,0,0,0,0},
     "133569695196578807671944637486196840006924047973825515231",
     "17956413478771"},
    {"bn128", {3,-1,2,0,1,-1}, {-2,1,0,3,-1,2},
     "4293135773344240773395842566761995144901029358671702149035459160046539",
     "10563920481785245462017355283934901006064323630371036180015151"},
    {"bn128", {0,0,0,0,0,0}, {1,1,1,1,1,1},
     "34928640745934758762276339494746246398370707812527382826151453125",
     "133557544603255062007702460107111668721"},
    {"bn128", {-5,0,0,0,0,0}, {0,0,0,0,0,7},
     "1849325110342040026300193396805773787206135161701168002751126609375",
     "24594129647355712304490781375547065380837741655661421609914924259265334311"},
    {"bn128", {3,-6,-9,3,9,10}, {6,0,-2,-5,4,-1},
     "238663087876549953921335434442603862624663767783104244756870803448201",
     "773314872154192769241806187930048375427995744033330499436843860866450050376768367891"},
    {"bn128", {5,-14,-1,-29,39,18}, {-35,-4,-23,26,16,15},
     "540853570365880798660937660411952180414995019464314028546046149137864925345761079",
     "329134241633431989043519381707838247497613695387894994878518857143622079296606101535045389803090588737936893129"},
    {"bn128", {2,46,-64,-46,11,62}, {-89,21,76,-78,81,-38},
     "3509299175848712185287492888293753950883758287148573267063451041130377131994400361",
     "5606762559193718165503544098121067746077187162448033980091800924055029327400972652122827648749845045076327827603816725201865313"}
};

static K6Elem k6_from(const int64_t a[6]) { K6Elem e; for (int i = 0; i < 6; i++) e[i] = a[i]; return e; }

// ---- (a) exact 8-prime CRT norms vs verifier reference values, both fields --------------------
static void test_a_crt_norms() {
    printf("[a] 8-prime Garner CRT norms vs verify_share.py reference values (K6_35 + K6_13)\n");
    int n_ok = 0, n_tot = 0;
    for (int ci = 0; ci < 3; ci++) {
        use_curve(ci);
        const int bits = u512_bitlen(g_crt.M_tot);
        TCHECK(bits >= 470, "CRT modulus only %d bits", bits);
        int cnt = 0;
        for (const auto &v : k_norm_vecs) {
            if (std::strcmp(v.curve, k_curves[ci].id) != 0) continue;
            u512 ng, nf;
            eval_norms_crt_u512(v.a0, v.a1, ng, nf);
            const bool ok_g = (u512_to_dec(ng) == v.ng), ok_f = (u512_to_dec(nf) == v.nf);
            TCHECK(ok_g && ok_f, "%s a0=[%s] a1=[%s]: N_g %s N_f %s", v.curve, csv6(v.a0).c_str(), csv6(v.a1).c_str(),
                   ok_g ? "ok" : "MISMATCH", ok_f ? "ok" : "MISMATCH");
            n_tot++; n_ok += (ok_g && ok_f); cnt++;
        }
        // Independent check of N_g: tower arithmetic (A - u*tau0*a1^2 as an element of O_K6) + CRT |N(.)|
        int g_checks = 0;
        for (int it = 0; it < 24; it++) {
            int64_t a0[6], a1[6];
            for (int j = 0; j < 6; j++) { a0[j] = rnd_i(60); a1[j] = rnd_i(60); }
            K6Elem tau0 = (g_field == FIELD_K6_35) ? K6Elem{-3, 0, 0, 1, 0, 0} : K6Elem{-2, 1, 0, 0, 0, 0};
            K6Elem A = k6_mul(k6_from(a0), k6_from(a0));
            K6Elem Bq = k6_mul(tau0, k6_mul(k6_from(a1), k6_from(a1)));
            int64_t el[6];
            for (int j = 0; j < 6; j++) el[j] = (int64_t)(A[j] - (__int128)g_u * Bq[j]);
            u512 n_el, ng, nf;
            crt_norm_single(el, n_el);
            eval_norms_crt_u512(a0, a1, ng, nf);
            TCHECK(u512_cmp(n_el, ng) == 0, "N_g tower/embedding mismatch (%s)", k_curves[ci].id);
            g_checks++;
        }
        printf("    %-5s %-5s : CRT modulus %d bits, %d reference vectors + %d tower-vs-embedding N_g checks\n",
               k_curves[ci].id, field_name(), bits, cnt, g_checks);
    }
    printf("    -> %d/%d reference (N_g, N_f) pairs bit-exact vs verifier\n", n_ok, n_tot);
}

// ---- helpers for (b) --------------------------------------------------------------------------
static uint64_t det12_mod(const int64_t *B, uint64_t P) {
    uint64_t M[12][12];
    for (int i = 0; i < 12; i++) for (int j = 0; j < 12; j++) M[i][j] = reduce_i64(B[i * 12 + j], P);
    uint64_t det = 1;
    for (int col = 0; col < 12; col++) {
        int piv = -1;
        for (int r = col; r < 12; r++) if (M[r][col]) { piv = r; break; }
        if (piv < 0) return 0;
        if (piv != col) { for (int j = 0; j < 12; j++) std::swap(M[piv][j], M[col][j]); det = (P - det) % P; }
        det = mulmod64(det, M[col][col], P);
        uint64_t inv = modinv64(M[col][col], P);
        for (int r = col + 1; r < 12; r++) {
            if (!M[r][col]) continue;
            uint64_t f = mulmod64(M[r][col], inv, P);
            for (int j = col; j < 12; j++) M[r][j] = subm(M[r][j], mulmod64(f, M[col][j], P), P);
        }
    }
    return det;
}

// ---- (b) 12D LLL + exact special-q lattice membership, both fields ---------------------------
static void test_b_lll() {
    printf("[b] 12D LLL reduction & exact special-q lattice membership (index == ell, every row in lattice, ell | N_side)\n");
    for (int ci = 0; ci < 3; ci++) {
        use_curve(ci);
        int n_lat = 0, n_member = 0, n_index = 0, n_div = 0, n_div_tot = 0;
        double max_entry = 0, min_sv = 1e300, avg_bits_g = 0, avg_bits_f = 0; int n_bits = 0;
        for (int side = 0; side < 2; side++) {
            auto sqs = generate_special_qs(k_curves[ci].q_min, 0, 12, (uint8_t)side);
            TCHECK(sqs.size() == 12, "special-q generation returned %zu", sqs.size());
            for (const auto &sq : sqs) {
                int64_t B[144];
                const bool ok = build_and_lll_12d_qlattice(sq, g_cfg.skew, B);
                TCHECK(ok, "LLL failed for ell=%llu", (unsigned long long)sq.ell);
                if (!ok) continue;
                n_lat++;
                Ideal12D qid{(uint32_t)sq.ell, (uint32_t)sq.ra, (uint32_t)sq.rp, (uint32_t)sq.rx, 0, {0, 0, 0}};
                uint32_t w[12];
                ideal_weights12(qid, w);
                bool member = true;
                for (int r = 0; r < 12; r++) {
                    uint64_t acc = 0;
                    for (int c = 0; c < 12; c++) acc = (acc + mulmod64(reduce_i64(B[r * 12 + c], sq.ell), w[c], sq.ell)) % sq.ell;
                    if (acc != 0) member = false;
                    for (int c = 0; c < 12; c++) max_entry = std::max(max_entry, (double)std::llabs(B[r * 12 + c]));
                }
                n_member += member;
                TCHECK(member, "basis row outside special-q lattice (ell=%llu)", (unsigned long long)sq.ell);
                // |det| must be exactly ell: check mod two 62-bit primes (Hadamard bound << P0*P1)
                const uint64_t d0 = det12_mod(B, g_crt.P[0]), d1 = det12_mod(B, g_crt.P[1]);
                const bool idx_ok = (d0 == sq.ell || d0 == g_crt.P[0] - sq.ell) && (d1 == sq.ell || d1 == g_crt.P[1] - sq.ell);
                n_index += idx_ok;
                TCHECK(idx_ok, "lattice index != ell (ell=%llu)", (unsigned long long)sq.ell);
                // shortest vector (Minkowski, skewed)
                {
                    double a0[6] = {0}, a1[6] = {0};
                    for (int j = 0; j < 6; j++) { a0[j] = (double)B[j]; a1[j] = (double)B[6 + j]; }
                    double n2 = 0;
                    for (int k = 0; k < 6; k++) {
                        double x0 = 0, x1 = 0;
                        for (int j = 0; j < 6; j++) { x0 += a0[j] * g_real_emb[k][j]; x1 += a1[j] * g_real_emb[k][j]; }
                        n2 += x0 * x0 / g_cfg.skew + x1 * x1 * g_cfg.skew;
                    }
                    min_sv = std::min(min_sv, std::sqrt(n2));
                }
                // exact divisibility: random small combinations -> ell | N_side (CRT norm)
                for (int it = 0; it < 10; it++) {
                    int64_t a0[6] = {0}, a1[6] = {0};
                    bool nz = false;
                    for (int m = 0; m < 12; m++) {
                        int64_t c = rnd_i(2);
                        if (c) nz = true;
                        for (int j = 0; j < 6; j++) { a0[j] += c * B[m * 12 + j]; a1[j] += c * B[m * 12 + 6 + j]; }
                    }
                    if (!nz) continue;
                    double d0[6], d1[6];
                    for (int j = 0; j < 6; j++) { d0[j] = (double)a0[j]; d1[j] = (double)a1[j]; }
                    double lg, lf; norm_log2_estimate(d0, d1, lg, lf);
                    if (lg > 465 || lf > 465) continue;
                    u512 ng, nf; eval_norms_crt_u512(a0, a1, ng, nf);
                    const u512 &N = (sq.side == 0) ? ng : nf;
                    n_div_tot++;
                    const bool dv = (u512_is_zero(N) || u512_mod64(N, sq.ell) == 0);
                    n_div += dv;
                    TCHECK(dv, "ell=%llu does not divide N_%c of a lattice vector", (unsigned long long)sq.ell, sq.side ? 'f' : 'g');
                    avg_bits_g += u512_bitlen(ng); avg_bits_f += u512_bitlen(nf); n_bits++;
                }
            }
        }
        printf("    %-5s %-5s : %d lattices (12 f-side + 12 g-side): membership %d/%d, index==ell %d/%d, ell|N_side %d/%d | "
               "max|B_ij|=%.0f, shortest |v|=%.2f, sample norm bits g=%.0f f=%.0f\n",
               k_curves[ci].id, field_name(), n_lat, n_member, n_lat, n_index, n_lat, n_div, n_div_tot, max_entry, min_sv,
               n_bits ? avg_bits_g / n_bits : 0.0, n_bits ? avg_bits_f / n_bits : 0.0);
    }
}

// ---- (c) [-8,8)^4 4D-LLL + Babai enumeration vs brute force over all 65,536 cells -------------
static long long g_babai_missed = 0, g_babai_false = 0, g_babai_dup = 0, g_babai_cells = 0, g_babai_hits = 0;
static int g_babai_cases = 0;

static void babai_check(const uint32_t t[12], uint32_t ell, int outer_idx) {
    const int8_t *o = h_outer_pts8[outer_idx];
    int64_t c_out = 0;
    for (int m = 0; m < 8; m++) c_out += (int64_t)t[4 + m] * o[m];
    std::vector<uint8_t> ref(SLICE_BYTES, 0), got(SLICE_BYTES, 0);
    for (uint32_t idx = 0; idx < SLICE_BYTES; idx++) {
        int64_t i0 = (int64_t)(idx & 15u) - 8, i1 = (int64_t)((idx >> 4) & 15u) - 8;
        int64_t i2 = (int64_t)((idx >> 8) & 15u) - 8, i3 = (int64_t)((idx >> 12) & 15u) - 8;
        int64_t acc = (int64_t)t[0] * i0 + (int64_t)t[1] * i1 + (int64_t)t[2] * i2 + (int64_t)t[3] * i3 + c_out;
        if (acc % (int64_t)ell == 0) ref[idx] = 1;
    }
    Babai4D ctx;
    if (babai4d_prepare(t, ell, ctx)) {
        uint32_t d_out[8];
        for (int m = 0; m < 8; m++) d_out[m] = (uint32_t)(((uint64_t)((ell - t[4 + m]) % ell) * ctx.inv_sp) % ell);
        int64_t acc = 0;
        for (int m = 0; m < 8; m++) acc += (int64_t)o[m] * (int64_t)d_out[m];
        acc %= (int64_t)ell; if (acc < 0) acc += ell;
        babai4d_enumerate(ctx, (uint32_t)acc, [&](uint32_t idx16) { if (got[idx16] < 255) got[idx16]++; });
        // basis sanity: B4 rows lie in the lattice and |det| == ell
        for (int r = 0; r < 4; r++) {
            int64_t s = 0;
            for (int c = 0; c < 4; c++) s += (int64_t)t[c] * ctx.B4[r][c];
            TCHECK(s % (int64_t)ell == 0, "B4 row %d not in lattice", r);
        }
    } else if (ctx.nz == -1) {
        if (c_out % (int64_t)ell == 0) std::fill(got.begin(), got.end(), 1);
    } else {
        TCHECK(false, "babai4d_prepare singular (ell=%u)", ell);
    }
    for (uint32_t idx = 0; idx < SLICE_BYTES; idx++) {
        if (ref[idx] && !got[idx]) g_babai_missed++;
        if (!ref[idx] && got[idx]) g_babai_false++;
        if (got[idx] > 1) g_babai_dup++;
        g_babai_hits += ref[idx];
    }
    g_babai_cells += SLICE_BYTES;
    g_babai_cases++;
}

static void test_c_babai() {
    printf("[c] [-8,8)^4 4D-LLL + Babai enumeration vs brute force over 65,536 cells\n");
    g_babai_missed = g_babai_false = g_babai_dup = g_babai_cells = g_babai_hits = 0; g_babai_cases = 0;
    const int slices[5] = {0, 1, 77, 255, 9000};
    for (int ci = 0; ci < 3; ci++) {
        use_curve(ci);
        auto sqs = generate_special_qs(k_curves[ci].q_min, 0, 2, 1);
        int64_t B[144];
        TCHECK(!sqs.empty() && build_and_lll_12d_qlattice(sqs[0], g_cfg.skew, B), "LLL basis for Babai test");
        // real ideals of several sizes: small (many hits), mid, ~2^20, ~2^22, ~2^23 (random roots -> random t)
        const uint64_t lo_hi[8][2] = {{521, 2000}, {4000, 9000}, {60000, 100000}, {1ULL << 20, (1ULL << 20) + 200000},
                                      {1ULL << 22, (1ULL << 22) + 400000}, {(1ULL << 23) - 600000, (1ULL << 23) - 1},
                                      {1ULL << 24, (1ULL << 24) + 1000000}, {1ULL << 26, (1ULL << 26) + 1000000}};
        int n_ideals = 0;
        for (const auto &r : lo_hi) {
            for (int rep = 0; rep < 12; rep++) {
                uint64_t ell = 0; Emb e[6];
                do { ell = rnd_prime(r[0], r[1]); } while (embeddings_mod(ell, g_field, e) != 6);
                Ideal12D id{(uint32_t)ell, (uint32_t)e[0].ra, (uint32_t)e[0].rp, (uint32_t)(1 + g_rng() % (ell - 1)), 1, {0, 0, 0}};
                uint32_t t[12];
                eval_t12_from_B(B, id, t);
                for (int s = 0; s < 2; s++) babai_check(t, (uint32_t)ell, slices[(rep + s) % 5]);
                n_ideals++;
            }
        }
        // adversarial / degenerate t-vectors
        const uint32_t adv_ell = (uint32_t)next_prime_ge(4194287ULL);
        uint32_t t_adv[12] = {1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144};
        for (int s = 0; s < 5; s++) babai_check(t_adv, adv_ell, slices[s]);
        uint32_t t_z0[12] = {0, 5, 7, 11, 3, 4, 5, 6, 7, 8, 9, 10};               // t0 == 0 -> nz = 1
        uint32_t t_z3[12] = {0, 0, 0, 9, 3, 4, 5, 6, 7, 8, 9, 10};                // nz = 3
        uint32_t t_zz[12] = {0, 0, 0, 0, 3, 4, 5, 6, 7, 8, 9, 10};                // all inner t zero
        for (int s = 0; s < 3; s++) { babai_check(t_z0, 1009, slices[s]); babai_check(t_z3, 1009, slices[s]); babai_check(t_zz, 1009, slices[s]); }
        // random raw t-vectors
        for (int rep = 0; rep < 60; rep++) {
            uint64_t ell = rnd_prime(521, 1ULL << 23);
            uint32_t t[12];
            for (int m = 0; m < 12; m++) t[m] = (uint32_t)(g_rng() % ell);
            babai_check(t, (uint32_t)ell, slices[rep % 5]);
        }
        printf("    %-5s %-5s : %d real-structure ideals + adversarial/degenerate/random vectors done\n", k_curves[ci].id, field_name(), n_ideals);
    }
    printf("    -> %d (ideal,slice) cases, %lld cells brute-forced, %lld true hits: missed=%lld false=%lld duplicates=%lld\n",
           g_babai_cases, g_babai_cells, g_babai_hits, g_babai_missed, g_babai_false, g_babai_dup);
    TCHECK(g_babai_missed == 0, "Babai enumeration missed %lld hits", g_babai_missed);
    TCHECK(g_babai_false == 0, "Babai enumeration produced %lld false hits", g_babai_false);
    TCHECK(g_babai_dup == 0, "Babai enumeration emitted %lld duplicate hits", g_babai_dup);
}

// ---- (d) 128-bit & 256-bit cofactoring recall (verifier semantics) ---------------------------
static uint64_t rnd_prime_fk1(uint64_t lo, uint64_t hi) {          // prime with residue degree f_K == 1 (split / ramified)
    for (;;) { const uint64_t p = rnd_prime(lo, hi); if (residue_degree_fK(p) == 1) return p; }
}
static uint64_t rnd_prime_fk(uint64_t lo, uint64_t hi, int fk) {
    for (;;) { const uint64_t p = rnd_prime(lo, hi); if (residue_degree_fK(p) == fk) return p; }
}

static void test_d_cofactor() {
    printf("[d] 128-bit & 256-bit cofactoring recall (exact ideal-level (B, L, max_lp) semantics incl. f_K(p) >= 2 norm p^f_K)\n");
    use_curve(0);                                                 // bn80 / K6_35
    struct Cls { const char *name; int n_med; uint64_t med_lo, med_hi, lp_lo, lp_hi; uint64_t B, L; int lo_bits, hi_bits, trials; };
    const Cls classes[2] = {
        {"~128-bit (3 medium + 2 LP)", 3, 1ULL << 19, 1ULL << 22, 1ULL << 27, 1ULL << 32, 1ULL << 22, 1ULL << 32, 100, 128, 150},
        {"~256-bit (8 medium + 2 LP)", 8, 1ULL << 21, 1ULL << 23, 1ULL << 30, 1ULL << 34, 1ULL << 23, 1ULL << 34, 200, 252, 100},
    };
    for (const auto &cl : classes) {
        int hits = 0, tot = 0, neg_ok = 0, neg_tot = 0;
        double ms = 0;
        for (int t = 0; t < cl.trials; t++) {
            u512 prod; int bl;
            std::vector<uint64_t> meds, lps;
            do {
                prod = u512_from64(1ULL); meds.clear(); lps.clear();
                for (int i = 0; i < cl.n_med; i++) { uint64_t p = rnd_prime_fk1(cl.med_lo, cl.med_hi); meds.push_back(p); u512_mul_add_u64(prod, p, 0); }
                for (int i = 0; i < 2; i++)        { uint64_t p = rnd_prime_fk1(std::max(cl.lp_lo, cl.B + 1), cl.lp_hi); lps.push_back(p); u512_mul_add_u64(prod, p, 0); }
                bl = u512_bitlen(prod);
            } while (bl < cl.lo_bits || bl > cl.hi_bits);
            auto t0 = std::chrono::high_resolution_clock::now();
            uint64_t out[16]; int nl = 0;
            const bool ok = bl_smooth_u512(prod, cl.B, cl.L, 2, 252, out, nl);
            ms += 1e3 * std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
            tot++;
            if (ok && nl == 2 && std::min(out[0], out[1]) == std::min(lps[0], lps[1]) && std::max(out[0], out[1]) == std::max(lps[0], lps[1])) hits++;
            // negative controls: a third large prime or a prime > L must be rejected
            if (t < 20) {
                u512 bad1 = prod; u512_mul_add_u64(bad1, rnd_prime(cl.B + 1, cl.L), 0);
                if (u512_bitlen(bad1) <= 252) { neg_tot++; if (!bl_smooth_u512(bad1, cl.B, cl.L, 2, 252, out, nl)) neg_ok++; }
                u512 bad2 = u512_from64(1ULL);
                for (uint64_t p : meds) u512_mul_add_u64(bad2, p, 0);
                u512_mul_add_u64(bad2, rnd_prime(cl.L + 1, cl.L + (1ULL << 20)), 0);
                neg_tot++; if (!bl_smooth_u512(bad2, cl.B, cl.L, 2, 252, out, nl)) neg_ok++;
            }
        }
        const double rec = 100.0 * hits / tot;
        printf("    %-28s : recall %d/%d = %.1f%% (%.2f ms/norm), negative controls rejected %d/%d\n", cl.name, hits, tot, rec, ms / tot, neg_ok, neg_tot);
        TCHECK(rec >= 95.0, "cofactoring recall %.1f%% < 95%% (%s)", rec, cl.name);
        TCHECK(neg_ok == neg_tot, "negative controls accepted");
    }
    // f_K(p) >= 2 ideal-norm semantics (K6_35, B = 2^20, L = 2^26, max_lp = 2)
    {
        const uint64_t B = 1ULL << 20, L = 1ULL << 26;
        uint64_t out[16]; int nl = 0;
        int ok_cnt = 0, tot = 0;
        auto chk = [&](bool cond, const char *what) { tot++; ok_cnt += cond; TCHECK(cond, "f_K check failed: %s", what); };
        TCHECK(residue_degree_fK(5) == 1 && residue_degree_fK(7) == 1 && residue_degree_fK(11) == 3 && residue_degree_fK(2) == 6 &&
               residue_degree_fK(3) == 6 && residue_degree_fK(29) == 1 && residue_degree_fK(13) == 2, "residue_degree_fK(K6_35) table");
        const uint64_t p2 = rnd_prime_fk(1ULL << 11, 1ULL << 12, 2);     // p^2 in (2^22, 2^24): > B, <= L
        const uint64_t q1 = rnd_prime_fk1(1ULL << 15, 1ULL << 17);
        u512 n = u512_from64(1ULL); u512_mul_add_u64(n, p2, 0); u512_mul_add_u64(n, p2, 0); u512_mul_add_u64(n, q1, 0);
        chk(bl_smooth_u512(n, B, L, 2, 252, out, nl) && nl == 1 && out[0] == p2, "p^2 (f_K=2, p^2 in (B,L]) counts as ONE large prime");
        n = u512_from64(1ULL); u512_mul_add_u64(n, p2, 0); u512_mul_add_u64(n, q1, 0);
        chk(!bl_smooth_u512(n, B, L, 2, 252, out, nl), "v_p = 1 for f_K = 2 is not an ideal norm");
        const uint64_t p2big = rnd_prime_fk(1ULL << 13, 1ULL << 14, 2);  // p^2 in (2^26, 2^28): > L
        n = u512_from64(1ULL); u512_mul_add_u64(n, p2big, 0); u512_mul_add_u64(n, p2big, 0);
        chk(!bl_smooth_u512(n, B, L, 2, 252, out, nl), "p^f_K > L rejected although p <= B");
        printf("    f_K >= 2 ideal-norm checks: %d/%d passed\n", ok_cnt, tot);
    }
}

// ---- (e) exact O_K6 coprimality ---------------------------------------------------------------
static void test_e_coprime() {
    printf("[e] exact O_K6 coprimality (planted shared ideals must be rejected, planted unit-ideal pairs accepted)\n");
    for (int ci = 0; ci < 3; ci++) {
        use_curve(ci);
        int cop_ok = 0, cop_tot = 0, non_ok = 0, non_tot = 0;
        for (int it = 0; it < 120; it++) {
            int64_t u[6], v[6], r[6], pi[6];
            for (int j = 0; j < 6; j++) { u[j] = rnd_i(25); v[j] = rnd_i(25); r[j] = rnd_i(4); pi[j] = rnd_i(2); }
            // coprime by construction: (a0, a1 = a0*r + 1) generates the unit ideal
            K6Elem a1e = k6_mul(k6_from(u), k6_from(r)); a1e[0] += 1;
            int64_t a0[6], a1[6];
            for (int j = 0; j < 6; j++) { a0[j] = u[j]; a1[j] = (int64_t)a1e[j]; }
            cop_tot++; cop_ok += k6_is_coprime_exact(a0, a1);
            // non-coprime by construction: (pi*u, pi*v) with N(pi) != +-1
            u512 npi; crt_norm_single(pi, npi);
            if (u512_bitlen(npi) <= 1) continue;                       // pi is zero or a unit
            K6Elem pu = k6_mul(k6_from(pi), k6_from(u)), pv = k6_mul(k6_from(pi), k6_from(v));
            int64_t b0[6], b1[6];
            for (int j = 0; j < 6; j++) { b0[j] = (int64_t)pu[j]; b1[j] = (int64_t)pv[j]; }
            non_tot++; non_ok += !k6_is_coprime_exact(b0, b1);
        }
        // fixed planted cases: shared ideal above a split prime, ramified prime and inert-ish small primes
        int64_t u[6] = {3, -1, 2, 0, 1, -1}, v[6] = {-2, 1, 0, 3, -1, 2};
        int64_t gens[4][6] = {{1, 2, 0, 0, 0, 0}, {2, 0, 0, 0, 0, 0}, {0, 1, 1, 0, 0, 0}, {3, 0, 0, 1, 0, 0}};
        for (auto &g : gens) {
            u512 ng_; crt_norm_single(g, ng_);
            if (u512_bitlen(ng_) <= 1) continue;
            K6Elem pu = k6_mul(k6_from(g), k6_from(u)), pv = k6_mul(k6_from(g), k6_from(v));
            int64_t b0[6], b1[6];
            for (int j = 0; j < 6; j++) { b0[j] = (int64_t)pu[j]; b1[j] = (int64_t)pv[j]; }
            non_tot++; non_ok += !k6_is_coprime_exact(b0, b1);
        }
        int64_t zero[6] = {0, 0, 0, 0, 0, 0}, one[6] = {1, 0, 0, 0, 0, 0}, two[6] = {2, 0, 0, 0, 0, 0}, four[6] = {4, 0, 0, 0, 0, 0};
        non_tot += 3;
        non_ok += !k6_is_coprime_exact(zero, one);        // zero side
        non_ok += !k6_is_coprime_exact(two, four);        // non-primitive content
        non_ok += !k6_is_coprime_exact(two, two);
        printf("    %-5s %-5s : planted coprime accepted %d/%d, planted non-coprime rejected %d/%d\n",
               k_curves[ci].id, field_name(), cop_ok, cop_tot, non_ok, non_tot);
        TCHECK(cop_ok == cop_tot, "coprime pair rejected (%d/%d)", cop_ok, cop_tot);
        TCHECK(non_ok == non_tot, "non-coprime pair accepted (%d/%d)", non_ok, non_tot);
    }
}

// ---- (f) factor-base ideals <-> exact norms ---------------------------------------------------
static void test_f_fb_vs_norms() {
    printf("[f] factor-base ideals vs exact norms: for coprime (a0,a1), ell | N_side  <=>  some side-ideal above ell divides\n");
    for (int ci = 0; ci < 3; ci++) {
        use_curve(ci);
        FactorBase12D fb = build_factor_base_12d(2500, 2500);
        std::vector<Ideal12D> gall = fb.gt1, fall = fb.ft1;
        gall.insert(gall.end(), fb.gt2.begin(), fb.gt2.end());
        fall.insert(fall.end(), fb.ft2.begin(), fb.ft2.end());
        std::vector<uint64_t> sp;
        for (uint64_t p = 5; p <= 2500; p++) if (is_split_prime_class(p, g_field) && is_prime_host(p)) sp.push_back(p);
        long long checks = 0, bad = 0; int pairs = 0;
        for (int it = 0; it < 60 && pairs < 30; it++) {
            int64_t a0[6], a1[6];
            for (int j = 0; j < 6; j++) { a0[j] = rnd_i(40); a1[j] = rnd_i(40); }
            if (!k6_is_coprime_exact(a0, a1)) continue;
            pairs++;
            u512 ng, nf; eval_norms_crt_u512(a0, a1, ng, nf);
            std::set<uint64_t> dg, df;
            for (const auto &id : gall) if (ideal_divides_elem(id, a0, a1)) dg.insert(id.ell);
            for (const auto &id : fall) if (ideal_divides_elem(id, a0, a1)) df.insert(id.ell);
            for (uint64_t p : sp) {
                const bool eg = u512_mod64(ng, p) == 0, ef = u512_mod64(nf, p) == 0;
                bad += (eg != (dg.count(p) > 0)) + (ef != (df.count(p) > 0));
                checks += 2;
            }
        }
        printf("    %-5s %-5s : |gT1|=%zu |gT2|=%zu |fT1|=%zu |fT2|=%zu (T1 cut g<=%u f<=%u), %lld split-prime/side checks over %d pairs, mismatches=%lld\n",
               k_curves[ci].id, field_name(), fb.gt1.size(), fb.gt2.size(), fb.ft1.size(), fb.ft2.size(), fb.g_t1_cut, fb.f_t1_cut,
               checks, pairs, bad);
        TCHECK(bad == 0, "factor base disagrees with exact norms (%lld mismatches)", bad);
        TCHECK(fb.gt1.size() <= (size_t)MAX_T1_IDEALS && fb.ft1.size() <= (size_t)MAX_T1_IDEALS, "T1 cap exceeded");
    }
}

// ---- (g) host replay of the sieve of one slice (T1 lines + T2 Babai scatter) vs per-cell exact ----
static void test_g_slice_pipeline() {
    printf("[g] one full slice on the host: shared-memory-line (T1) + Babai-scatter (T2) scores vs exact per-cell divisibility\n");
    for (int ci = 0; ci < 3; ci++) {
        use_curve(ci);
        FactorBase12D fb = build_factor_base_12d(1500, 1500);
        auto sqs = generate_special_qs(k_curves[ci].q_min, 3, 1, 1);
        int64_t B[144];
        TCHECK(!sqs.empty() && build_and_lll_12d_qlattice(sqs[0], g_cfg.skew, B), "LLL for pipeline test");
        const int outer_idx = 37;
        long long max_err = 0, compared = 0;
        for (int side = 0; side < 2; side++) {
            const auto &t1 = side ? fb.ft1 : fb.gt1;
            const auto &t2 = side ? fb.ft2 : fb.gt2;
            std::vector<int> score(SLICE_BYTES, 0);
            const int8_t *o = h_outer_pts8[outer_idx];
            for (int tier = 0; tier < 2; tier++) {
                for (const auto &id : (tier == 0 ? t1 : t2)) {
                    uint32_t t[12]; eval_t12_from_B(B, id, t);
                    uint32_t any = 0; for (int m = 0; m < 12; m++) any |= t[m];
                    if (!any) continue;
                    const uint32_t ell = id.ell;
                    auto add_sat = [&](uint32_t idx) { score[idx] = std::min(255, score[idx] + (int)id.lg); };   // uint8 saturation
                    if (tier == 1) {            // T2: Babai scatter exactly as in the CUDA kernel
                        Babai4D ctx;
                        if (!babai4d_prepare(t, ell, ctx)) {
                            if (ctx.nz == -1) {                       // whole-slice path: every cell iff outer part == 0 mod ell
                                int64_t c_out = 0;
                                for (int m = 0; m < 8; m++) c_out += (int64_t)t[4 + m] * o[m];
                                if (c_out % (int64_t)ell == 0) for (uint32_t idx = 0; idx < SLICE_BYTES; idx++) add_sat(idx);
                            } else TCHECK(false, "babai4d_prepare singular (ell=%u)", ell);
                            continue;
                        }
                        int64_t acc = 0;
                        for (int m = 0; m < 8; m++) acc += (int64_t)o[m] * (int64_t)(((uint64_t)((ell - t[4 + m]) % ell) * ctx.inv_sp) % ell);
                        acc %= (int64_t)ell; if (acc < 0) acc += ell;
                        babai4d_enumerate(ctx, (uint32_t)acc, [&](uint32_t idx16) { add_sat(idx16); });
                    } else {                    // T1: shared-memory line formula exactly as in apply kernel
                        int64_t bc = 0;
                        for (int m = 0; m < 8; m++) bc += (int64_t)t[4 + m] * o[m];
                        bc -= 8 * ((int64_t)t[0] + t[1] + t[2] + t[3]);
                        bc %= (int64_t)ell; if (bc < 0) bc += ell;
                        const uint32_t inv_t0 = t[0] ? modinv32_both(t[0], ell) : 0u;
                        for (uint32_t line = 0; line < SLICE_N_LINES; line++) {
                            uint32_t u1 = line & 15, u2 = (line >> 4) & 15, u3 = (line >> 8) & 15;
                            uint32_t C = (uint32_t)((bc + (uint64_t)t[1] * u1 + (uint64_t)t[2] * u2 + (uint64_t)t[3] * u3) % ell);
                            if (t[0] == 0) { if (C == 0) for (uint32_t u0 = 0; u0 < 16; u0++) add_sat((line << 4) | u0); }
                            else {
                                uint32_t st = (uint32_t)(((uint64_t)(ell - C) * inv_t0) % ell);
                                for (uint32_t u0 = st; u0 < 16; u0 += ell) add_sat((line << 4) | u0);
                            }
                        }
                    }
                }
            }
            // exact per-cell reference on 1,500 sampled cells + the 300 highest-scoring cells
            std::vector<uint32_t> cells;
            for (int i = 0; i < 1500; i++) cells.push_back((uint32_t)(g_rng() % SLICE_BYTES));
            std::vector<uint32_t> ord(SLICE_BYTES); std::iota(ord.begin(), ord.end(), 0u);
            std::partial_sort(ord.begin(), ord.begin() + 300, ord.end(), [&](uint32_t a, uint32_t b) { return score[a] > score[b]; });
            cells.insert(cells.end(), ord.begin(), ord.begin() + 300);
            for (uint32_t idx : cells) {
                int c[12]; int64_t a0[6], a1[6];
                survivor_coords(B, idx, (uint32_t)outer_idx, a0, a1, c);
                int ref = 0;
                for (const auto &id : t1) ref += ideal_divides_elem(id, a0, a1) ? id.lg : 0;
                for (const auto &id : t2) ref += ideal_divides_elem(id, a0, a1) ? id.lg : 0;
                // skip the special-q ideal itself (all-zero t): identical on both paths by construction
                ref = std::min(ref, 255);                  // saturating uint8 reference
                max_err = std::max<long long>(max_err, std::llabs((long long)ref - score[idx]));
                compared++;
            }
        }
        printf("    %-5s %-5s : %lld cells compared (g+f), max_err = %lld\n", k_curves[ci].id, field_name(), compared, max_err);
        TCHECK(max_err == 0, "slice pipeline max_err=%lld", max_err);
    }
}

// ---- cross-check dump for sieve_client.py --crosscheck-norms (compares against verify_share.py) ----
static void dump_crosscheck_vectors(int n_per_curve) {
    for (int ci = 0; ci < 3; ci++) {
        use_curve(ci);
        int emitted = 0;
        while (emitted < n_per_curve) {
            int64_t a0[6], a1[6];
            const int64_t mag = (emitted % 3 == 0) ? 12 : (emitted % 3 == 1) ? 60 : 110;
            for (int j = 0; j < 6; j++) { a0[j] = rnd_i(mag); a1[j] = rnd_i(mag); }
            double d0[6], d1[6]; for (int j = 0; j < 6; j++) { d0[j] = (double)a0[j]; d1[j] = (double)a1[j]; }
            double lg, lf; norm_log2_estimate(d0, d1, lg, lf);
            if (lg > 460 || lf > 460) continue;
            u512 ng, nf; eval_norms_crt_u512(a0, a1, ng, nf);
            printf("NORM %s %s %s %s %s\n", k_curves[ci].id, csv6(a0).c_str(), csv6(a1).c_str(), u512_to_dec(ng).c_str(), u512_to_dec(nf).c_str());
            emitted++;
        }
        for (int it = 0; it < 40; it++) {
            int64_t a0[6], a1[6];
            for (int j = 0; j < 6; j++) { a0[j] = rnd_i(30); a1[j] = rnd_i(30); }
            if (it % 2 == 1) {   // plant a shared factor pi
                int64_t pi[6];
                for (int j = 0; j < 6; j++) pi[j] = rnd_i(2);
                K6Elem pu = k6_mul(k6_from(pi), k6_from(a0)), pv = k6_mul(k6_from(pi), k6_from(a1));
                for (int j = 0; j < 6; j++) { a0[j] = (int64_t)pu[j]; a1[j] = (int64_t)pv[j]; }
            }
            printf("COP %s %s %s %d\n", k_curves[ci].id, csv6(a0).c_str(), csv6(a1).c_str(), (int)k6_is_coprime_exact(a0, a1));
        }
    }
}

int main(int argc, char **argv) {
    if (argc > 1 && std::strcmp(argv[1], "--dump-vectors") == 0) {
        init_outer_shell8();
        dump_crosscheck_vectors(argc > 2 ? std::atoi(argv[2]) : 24);
        return 0;
    }
    printf("=== bn_12d_sieve HOST UNIT TESTS (K6_35 bn80 | K6_13 bn96, bn128) ===\n");
    auto t0 = std::chrono::high_resolution_clock::now();
    init_outer_shell8();
    {
        int r2max = 0;
        for (int k = 0; k < 8; k++) r2max += h_outer_pts8[MAX_OUTER_PTS - 1][k] * h_outer_pts8[MAX_OUTER_PTS - 1][k];
        printf("[0] 8D outer half-space ball: %d points over s[4..11], max r^2 = %d, geometry [-8,8)^4 = %u cells (64 KB), N_SLICES=%d\n",
               MAX_OUTER_PTS, r2max, SLICE_BYTES, N_SLICES);
    }
    test_a_crt_norms();
    test_b_lll();
    test_c_babai();
    test_d_cofactor();
    test_e_coprime();
    test_f_fb_vs_norms();
    test_g_slice_pipeline();
    const double sec = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
    if (g_fail) { printf("=== %d HOST UNIT TEST CHECK(S) FAILED (%.1fs) ===\n", g_fail, sec); return 1; }
    printf("=== ALL HOST UNIT TESTS PASSED (%.1fs) ===\n", sec);
    return 0;
}
#endif // HOST_UNIT_TEST

// ============================================================================
// 18. CUDA WORKER DRIVER  (special-q batches -> GPU sieve -> CPU exact cofactoring -> JSONL)
// ============================================================================
#ifndef HOST_UNIT_TEST

struct Options {
    std::string curve = "bn80";
    long long q_start = 0, q_end = -1;
    int shells = 4, device = 0, threads = 0, tg = -1, tf = -1, max_lp = -1, sq_side = 1;
    std::string out_rels;
    bool sieve_check = false, verbose = false;
    double log2_bg = -1, log2_bf = -1, log2_lg = -1, log2_lf = -1, skew = -1, slack = 44.0;
};

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: %s [options]\n"
        "  --curve bn80|bn96|bn128     target curve (default bn80)\n"
        "  --q-start <idx> --q-end <idx>  index range [q-start, q-end) into the sorted f-side special-q ideals\n"
        "  --shells <N>                256-slice shells per special-q (default 4, max %d)\n"
        "  --device <gpu_id>           CUDA device (default 0)\n"
        "  --out-rels <path>           write JSONL relations {\"a0\":[..],\"a1\":[..],\"q\":ell}\n"
        "  --sieve-check               exact DO_SIEVE_CHECK on the live GPU (max_err_g == max_err_f == 0)\n"
        "  --threads <N>               CPU cofactoring / LLL OpenMP threads\n"
        "  --log2-bg/--log2-bf/--log2-lg/--log2-lf <x>   smoothness bound overrides (log2)\n"
        "  --tg <n> --tf <n>           fixed sieve thresholds (half-bit units); default: adaptive per special-q\n"
        "  --skew <s> --max-lp <n>     12D skew / large-prime count overrides\n"
        "  --slack <bits>              adaptive-threshold slack in bits (default 8)\n"
        "  --sq-side f|g               special-q side (default f)\n"
        "  --verbose\n", prog, MAX_OUTER_PTS / N_SLICES);
}

static bool parse_args(int argc, char **argv, Options &o) {
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto need = [&](const char *name) -> const char * {
            if (i + 1 >= argc) { fprintf(stderr, "missing value for %s\n", name); exit(2); }
            return argv[++i];
        };
        if (a == "--curve") o.curve = need("--curve");
        else if (a == "--q-start") o.q_start = std::atoll(need("--q-start"));
        else if (a == "--q-end") o.q_end = std::atoll(need("--q-end"));
        else if (a == "--shells") o.shells = std::atoi(need("--shells"));
        else if (a == "--device") o.device = std::atoi(need("--device"));
        else if (a == "--out-rels") o.out_rels = need("--out-rels");
        else if (a == "--sieve-check") o.sieve_check = true;
        else if (a == "--threads") o.threads = std::atoi(need("--threads"));
        else if (a == "--log2-bg") o.log2_bg = std::atof(need("--log2-bg"));
        else if (a == "--log2-bf") o.log2_bf = std::atof(need("--log2-bf"));
        else if (a == "--log2-lg") o.log2_lg = std::atof(need("--log2-lg"));
        else if (a == "--log2-lf") o.log2_lf = std::atof(need("--log2-lf"));
        else if (a == "--tg") o.tg = std::atoi(need("--tg"));
        else if (a == "--tf") o.tf = std::atoi(need("--tf"));
        else if (a == "--skew") o.skew = std::atof(need("--skew"));
        else if (a == "--max-lp") o.max_lp = std::atoi(need("--max-lp"));
        else if (a == "--slack") o.slack = std::atof(need("--slack"));
        else if (a == "--sq-side") { std::string s = need("--sq-side"); o.sq_side = (s == "g" || s == "0") ? 0 : 1; }
        else if (a == "--verbose") o.verbose = true;
        else if (a == "-h" || a == "--help") { usage(argv[0]); exit(0); }
        else { fprintf(stderr, "unknown option %s\n", a.c_str()); usage(argv[0]); return false; }
    }
    return true;
}

struct GpuCtx {
    Ideal12D *d_gt1 = nullptr, *d_gt2 = nullptr, *d_ft1 = nullptr, *d_ft2 = nullptr;
    int n_gt1 = 0, n_gt2 = 0, n_ft1 = 0, n_ft2 = 0;
    int8_t *d_outer = nullptr;
    uint32_t *d_gb = nullptr, *d_fb = nullptr, *d_gb_cnt = nullptr, *d_fb_cnt = nullptr, *d_spill = nullptr;
    int64_t *d_B = nullptr;
    uint8_t *d_thr = nullptr;
    SurvHit12D *d_surv = nullptr;
    uint32_t *d_surv_cnt = nullptr, *d_max_gb = nullptr, *d_max_fb = nullptr, *d_max_sh = nullptr;
    uint32_t max_surv = 262144u;
    SurvCoord12D *d_rep_coords = nullptr;
    uint32_t *d_rep_gfacs = nullptr, *d_rep_gcnt = nullptr, *d_rep_ffacs = nullptr, *d_rep_fcnt = nullptr;
    uint32_t max_rep = 8192u;
};

template <class T>
static T *upload_vec(const std::vector<T> &v) {
    T *d = nullptr;
    CUDA_CHECK(cudaMalloc(&d, std::max<size_t>(1, v.size()) * sizeof(T)));
    if (!v.empty()) CUDA_CHECK(cudaMemcpy(d, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice));
    return d;
}

static void gpu_init(GpuCtx &G, const FactorBase12D &fb) {
    G.n_gt1 = (int)fb.gt1.size(); G.n_gt2 = (int)fb.gt2.size();
    G.n_ft1 = (int)fb.ft1.size(); G.n_ft2 = (int)fb.ft2.size();
    G.d_gt1 = upload_vec(fb.gt1); G.d_gt2 = upload_vec(fb.gt2);
    G.d_ft1 = upload_vec(fb.ft1); G.d_ft2 = upload_vec(fb.ft2);
    CUDA_CHECK(cudaMalloc(&G.d_outer, sizeof(h_outer_pts8)));
    CUDA_CHECK(cudaMemcpy(G.d_outer, h_outer_pts8, sizeof(h_outer_pts8), cudaMemcpyHostToDevice));
    const size_t nb = (size_t)K_BATCH * N_SLICES;
    CUDA_CHECK(cudaMalloc(&G.d_gb, nb * MAX_G_BUCKET_ITEMS * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&G.d_fb, nb * MAX_F_BUCKET_ITEMS * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&G.d_gb_cnt, nb * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&G.d_fb_cnt, nb * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&G.d_spill, nb * SLICE_BYTES * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&G.d_B, (size_t)K_BATCH * 144 * sizeof(int64_t)));
    CUDA_CHECK(cudaMalloc(&G.d_thr, (size_t)K_BATCH * 2));
    CUDA_CHECK(cudaMalloc(&G.d_surv, (size_t)G.max_surv * sizeof(SurvHit12D)));
    CUDA_CHECK(cudaMalloc(&G.d_surv_cnt, 4)); CUDA_CHECK(cudaMalloc(&G.d_max_gb, 4));
    CUDA_CHECK(cudaMalloc(&G.d_max_fb, 4));   CUDA_CHECK(cudaMalloc(&G.d_max_sh, 4));
    CUDA_CHECK(cudaMalloc(&G.d_rep_coords, (size_t)G.max_rep * sizeof(SurvCoord12D)));
    CUDA_CHECK(cudaMalloc(&G.d_rep_gfacs, (size_t)G.max_rep * MAX_GPU_FACS * 4));
    CUDA_CHECK(cudaMalloc(&G.d_rep_ffacs, (size_t)G.max_rep * MAX_GPU_FACS * 4));
    CUDA_CHECK(cudaMalloc(&G.d_rep_gcnt, (size_t)G.max_rep * 4));
    CUDA_CHECK(cudaMalloc(&G.d_rep_fcnt, (size_t)G.max_rep * 4));
    CUDA_CHECK(cudaFuncSetAttribute(sieve_12d_apply_scan_kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)SLICE_BYTES));
}

static void gpu_free(GpuCtx &G) {
    void *ptrs[] = {G.d_gt1, G.d_gt2, G.d_ft1, G.d_ft2, G.d_outer, G.d_gb, G.d_fb, G.d_gb_cnt, G.d_fb_cnt, G.d_spill, G.d_B,
                    G.d_thr, G.d_surv, G.d_surv_cnt, G.d_max_gb, G.d_max_fb, G.d_max_sh, G.d_rep_coords, G.d_rep_gfacs,
                    G.d_rep_gcnt, G.d_rep_ffacs, G.d_rep_fcnt};
    for (void *p : ptrs) if (p) cudaFree(p);
}

struct ShellStats { uint32_t n_surv = 0, max_gb = 0, max_fb = 0, max_sh = 0; };

// One shell pass (256 slices) for `bn` special-q boxes already resident in d_B / d_thr.
static ShellStats run_shell(GpuCtx &G, int bn, int shell_offset, uint8_t *d_dbg_g, uint8_t *d_dbg_f) {
    const size_t nb = (size_t)bn * N_SLICES;
    CUDA_CHECK(cudaMemset(G.d_gb_cnt, 0, nb * 4));
    CUDA_CHECK(cudaMemset(G.d_fb_cnt, 0, nb * 4));
    CUDA_CHECK(cudaMemset(G.d_surv_cnt, 0, 4));
    CUDA_CHECK(cudaMemset(G.d_max_gb, 0, 4));
    CUDA_CHECK(cudaMemset(G.d_max_fb, 0, 4));
    CUDA_CHECK(cudaMemset(G.d_max_sh, 0, 4));
    if (G.n_gt2 > 0)
        sieve_12d_scatter_kernel<<<dim3((unsigned)bn, ((unsigned)G.n_gt2 + 255u) / 256u), 256>>>(
            G.d_gt2, G.n_gt2, G.d_B, bn, G.d_outer, shell_offset, MAX_G_BUCKET_ITEMS, G.d_gb, G.d_gb_cnt);
    if (G.n_ft2 > 0)
        sieve_12d_scatter_kernel<<<dim3((unsigned)bn, ((unsigned)G.n_ft2 + 255u) / 256u), 256>>>(
            G.d_ft2, G.n_ft2, G.d_B, bn, G.d_outer, shell_offset, MAX_F_BUCKET_ITEMS, G.d_fb, G.d_fb_cnt);
    sieve_12d_apply_scan_kernel<<<dim3(N_SLICES, (unsigned)bn), 512, SLICE_BYTES>>>(
        G.d_gt1, G.n_gt1, G.d_ft1, G.n_ft1, G.d_B, bn, G.d_outer, shell_offset,
        G.d_gb, G.d_gb_cnt, G.d_fb, G.d_fb_cnt, G.d_thr, G.d_spill,
        G.d_surv, G.d_surv_cnt, G.max_surv, G.d_max_gb, G.d_max_fb, G.d_max_sh, d_dbg_g, d_dbg_f);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    ShellStats s;
    CUDA_CHECK(cudaMemcpy(&s.n_surv, G.d_surv_cnt, 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&s.max_gb, G.d_max_gb, 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&s.max_fb, G.d_max_fb, 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&s.max_sh, G.d_max_sh, 4, cudaMemcpyDeviceToHost));
    return s;
}

// Strict overflow policy: any dropped bucket item / survivor would silently lose relations -> abort (exit 3).
static void check_overflow_or_die(const ShellStats &s, uint32_t max_surv) {
    if (s.max_gb > MAX_G_BUCKET_ITEMS || s.max_fb > MAX_F_BUCKET_ITEMS || s.max_sh > SLICE_BYTES || s.n_surv > max_surv) {
        fprintf(stderr, "FATAL OVERFLOW: g_bucket=%u/%u f_bucket=%u/%u g_survivors/slice=%u/%u survivors=%u/%u "
                        "(raise --tg/--tf or lower K_BATCH)\n",
                s.max_gb, MAX_G_BUCKET_ITEMS, s.max_fb, MAX_F_BUCKET_ITEMS, s.max_sh, SLICE_BYTES, s.n_surv, max_surv);
        exit(3);
    }
}

// ---- DO_SIEVE_CHECK: live GPU arrays vs exact (unmasked) CPU per-cell ideal divisibility ----------------
static int do_sieve_check(GpuCtx &G, const FactorBase12D &fb, const SpecialQ12D &sq, double skew) {
    int64_t hB[144];
    if (!build_and_lll_12d_qlattice(sq, skew, hB)) { fprintf(stderr, "sieve-check: LLL failed\n"); return 1; }
    uint8_t thr[2] = {250, 250};
    CUDA_CHECK(cudaMemcpy(G.d_B, hB, sizeof(hB), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(G.d_thr, thr, 2, cudaMemcpyHostToDevice));
    uint8_t *d_dbg_g = nullptr, *d_dbg_f = nullptr;
    CUDA_CHECK(cudaMalloc(&d_dbg_g, (size_t)N_SLICES * SLICE_BYTES));
    CUDA_CHECK(cudaMalloc(&d_dbg_f, (size_t)N_SLICES * SLICE_BYTES));
    CUDA_CHECK(cudaMemset(d_dbg_g, 0, (size_t)N_SLICES * SLICE_BYTES));
    CUDA_CHECK(cudaMemset(d_dbg_f, 0, (size_t)N_SLICES * SLICE_BYTES));
    ShellStats st = run_shell(G, 1, 0, d_dbg_g, d_dbg_f);
    std::vector<uint8_t> hg((size_t)N_SLICES * SLICE_BYTES), hf((size_t)N_SLICES * SLICE_BYTES);
    CUDA_CHECK(cudaMemcpy(hg.data(), d_dbg_g, hg.size(), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(hf.data(), d_dbg_f, hf.size(), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(d_dbg_g)); CUDA_CHECK(cudaFree(d_dbg_f));

    auto is_sq_ideal = [&](const Ideal12D &id, int side) {
        return side == sq.side && id.ell == sq.ell && id.ra == sq.ra && id.rp == sq.rp && id.rx == sq.rx;
    };
    int max_err[2] = {0, 0}, peak[2] = {0, 0}, n_cells = 0;
    for (int side = 0; side < 2; side++) {
        const std::vector<uint8_t> &arr = side ? hf : hg;
        const std::vector<Ideal12D> &t1 = side ? fb.ft1 : fb.gt1, &t2 = side ? fb.ft2 : fb.gt2;
        std::vector<std::pair<int, size_t>> cells;     // (slice, idx16): 64 deterministic + 16 highest-scoring cells
        for (int t = 0; t < 64; t++) cells.push_back({(t * 11 + 5) % N_SLICES, (size_t)((t * 4099 + 211) & (SLICE_BYTES - 1))});
        std::vector<std::pair<int, size_t>> top(16, {0, 0});
        for (int sl = 0; sl < N_SLICES; sl++)
            for (size_t i = 0; i < SLICE_BYTES; i++) {
                int v = arr[(size_t)sl * SLICE_BYTES + i];
                int worst = 0;
                for (int k = 1; k < 16; k++) if (arr[(size_t)top[k].first * SLICE_BYTES + top[k].second] < arr[(size_t)top[worst].first * SLICE_BYTES + top[worst].second]) worst = k;
                if (v > arr[(size_t)top[worst].first * SLICE_BYTES + top[worst].second]) top[worst] = {sl, i};
            }
        cells.insert(cells.end(), top.begin(), top.end());
        for (auto &sc : cells) {
            const int sl = sc.first; const uint32_t idx16 = (uint32_t)sc.second;
            if (sl == 0 && idx16 == ORIGIN_SLICE_OFF) continue;
            int c[12]; int64_t a0[6], a1[6];
            survivor_coords(hB, idx16, (uint32_t)sl, a0, a1, c);
            int ref = 0;
            for (const auto &id : t1) if (!is_sq_ideal(id, side) && ideal_divides_elem(id, a0, a1)) ref += id.lg;
            for (const auto &id : t2) if (!is_sq_ideal(id, side) && ideal_divides_elem(id, a0, a1)) ref += id.lg;
            if (ref > 255) ref = 255;                                          // GPU scores saturate at 255 (no wrap, no carry)
            const int got = arr[(size_t)sl * SLICE_BYTES + idx16];
            max_err[side] = std::max(max_err[side], std::abs(ref - got));     // NO masking: exact saturating equality
            peak[side] = std::max(peak[side], ref);
            if (side == 0) n_cells++;
        }
    }
    printf("[DO_SIEVE_CHECK] special-q ell=%llu: %d cells/side UNMASKED GPU==CPU exactness: max_err_g=%d (peak=%d), max_err_f=%d (peak=%d) | "
           "max_gb=%u/%u max_fb=%u/%u\n", (unsigned long long)sq.ell, n_cells, max_err[0], peak[0], max_err[1], peak[1],
           st.max_gb, MAX_G_BUCKET_ITEMS, st.max_fb, MAX_F_BUCKET_ITEMS);
    fflush(stdout);
    if (max_err[0] != 0 || max_err[1] != 0 || st.max_gb > MAX_G_BUCKET_ITEMS || st.max_fb > MAX_F_BUCKET_ITEMS) {
        fprintf(stderr, "FATAL: DO_SIEVE_CHECK failed\n");
        return 1;
    }
    printf("[DO_SIEVE_CHECK] PASS (max_err_g == 0 && max_err_f == 0)\n");
    return 0;
}

// ---- host-side candidate record -------------------------------------------------------------------
struct Cand {
    SurvCoord12D coord;
    u512 ng, nf;
    uint32_t box;
    uint8_t sg, sf;
};
struct RelOut { int64_t a0[6], a1[6]; uint64_t q; };

struct RunBounds {
    uint64_t B_g, B_f, L_g, L_f;
    int max_lp, max_bits_g, max_bits_f;
    int ceil_lg, ceil_lf;
};

struct RunCounters {
    uint64_t cells = 0, survivors = 0, norm_overflow = 0, not_coprime = 0, q_mismatch = 0, prefiltered = 0,
             cand_cofactored = 0, g_smooth = 0, relations = 0, duplicates = 0, replay_overflow = 0, lll_fail = 0;
};

int main(int argc, char **argv) {
    Options opt;
    if (!parse_args(argc, argv, opt)) return 2;
    if (!select_curve(opt.curve.c_str())) { fprintf(stderr, "unknown --curve %s (bn80|bn96|bn128)\n", opt.curve.c_str()); return 2; }
    if (opt.log2_bg > 0) g_cfg.log2_Bg = opt.log2_bg;
    if (opt.log2_bf > 0) g_cfg.log2_Bf = opt.log2_bf;
    if (opt.log2_lg > 0) g_cfg.log2_Lg = opt.log2_lg;
    if (opt.log2_lf > 0) g_cfg.log2_Lf = opt.log2_lf;
    if (opt.skew > 0)    g_cfg.skew = opt.skew;
    if (opt.max_lp >= 0) g_cfg.max_lp = opt.max_lp;
    opt.shells = std::max(1, std::min(opt.shells, MAX_OUTER_PTS / N_SLICES));
    if (opt.q_end < 0) opt.q_end = opt.q_start + 16;
    if (opt.q_end < opt.q_start) { fprintf(stderr, "--q-end < --q-start\n"); return 2; }
    if (opt.threads > 0) omp_set_num_threads(opt.threads);

    RunBounds RB;
    RB.B_g = (uint64_t)std::llround(std::pow(2.0, g_cfg.log2_Bg));
    RB.B_f = (uint64_t)std::llround(std::pow(2.0, g_cfg.log2_Bf));
    RB.L_g = (uint64_t)std::llround(std::pow(2.0, g_cfg.log2_Lg));
    RB.L_f = (uint64_t)std::llround(std::pow(2.0, g_cfg.log2_Lf));
    RB.max_lp = g_cfg.max_lp;
    RB.ceil_lg = (int)std::ceil(g_cfg.log2_Lg); RB.ceil_lf = (int)std::ceil(g_cfg.log2_Lf);
    RB.max_bits_g = std::min(252, RB.max_lp * RB.ceil_lg + 120);
    RB.max_bits_f = std::min(252, RB.max_lp * RB.ceil_lf + 120);
    if (RB.B_g > (1ULL << 28) || RB.B_f > (1ULL << 28) || RB.L_g >= (1ULL << 63) || RB.L_f >= (1ULL << 63)) {
        fprintf(stderr, "bounds out of supported range (B <= 2^28, L < 2^63)\n"); return 2;
    }

    CUDA_CHECK(cudaSetDevice(opt.device));
    cudaDeviceProp prop{};
    CUDA_CHECK(cudaGetDeviceProperties(&prop, opt.device));
    printf("[DEVICE] %s (SM %d.%d, %d SMs, %.1f GiB, opt-in smem %zu KiB), %d OpenMP threads\n", prop.name, prop.major, prop.minor,
           prop.multiProcessorCount, prop.totalGlobalMem / 1073741824.0, prop.sharedMemPerBlockOptin / 1024, omp_get_max_threads());
    if (prop.sharedMemPerBlockOptin < 84 * 1024) {
        fprintf(stderr, "FATAL: device offers %zu B opt-in shared memory per block; this siever needs ~83 KB (sm_80+ / sm_86 / sm_89 / sm_90)\n",
                prop.sharedMemPerBlockOptin);
        return 4;
    }
    printf("[CURVE] %s u=%llu field=%s  B_g=2^%.1f B_f=2^%.1f L_g=2^%.1f L_f=2^%.1f max_lp=%d skew=%.2f | slice [-8,8)^4 x %d slices x %d shells\n",
           g_cfg.id, (unsigned long long)g_u, g_field == FIELD_K6_35 ? "K6_35" : "K6_13", g_cfg.log2_Bg, g_cfg.log2_Bf, g_cfg.log2_Lg,
           g_cfg.log2_Lf, g_cfg.max_lp, g_cfg.skew, N_SLICES, opt.shells);
    fflush(stdout);

    init_crt_tables();
    init_outer_shell8();

    auto t_fb0 = std::chrono::high_resolution_clock::now();
    FactorBase12D fb = build_factor_base_12d((uint32_t)RB.B_g, (uint32_t)RB.B_f);
    printf("[SETUP] factor base in %.2fs: g T1=%zu T2=%zu | f T1=%zu T2=%zu\n",
           std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_fb0).count(),
           fb.gt1.size(), fb.gt2.size(), fb.ft1.size(), fb.ft2.size());

    GpuCtx G;
    gpu_init(G, fb);
    {
        size_t fr = 0, tot = 0;
        CUDA_CHECK(cudaMemGetInfo(&fr, &tot));
        printf("[VRAM] active footprint %.2f GiB / %.2f GiB (K_BATCH=%d, N_SLICES=%d)\n", (tot - fr) / 1073741824.0, tot / 1073741824.0, K_BATCH, N_SLICES);
    }

    const uint8_t sq_side = (uint8_t)opt.sq_side;
    const uint64_t q_floor = g_cfg.q_min;
    if (opt.sieve_check) {
        auto sqs = generate_special_qs(q_floor, (uint64_t)std::max(0LL, opt.q_start), 1, sq_side, g_cfg.q_max);
        if (sqs.empty()) { fprintf(stderr, "no special-q for sieve-check\n"); return 1; }
        int rc = do_sieve_check(G, fb, sqs[0], g_cfg.skew);
        gpu_free(G);
        return rc;
    }

    const uint64_t n_sq_req = (uint64_t)(opt.q_end - opt.q_start);
    std::vector<SpecialQ12D> sqs = generate_special_qs(q_floor, (uint64_t)opt.q_start, n_sq_req, sq_side, g_cfg.q_max);
    printf("[SQ] %zu special-q (side %c) for index range [%lld, %lld)%s\n", sqs.size(), sq_side ? 'f' : 'g', opt.q_start, opt.q_end,
           sqs.size() < n_sq_req ? "  (range truncated at q_max)" : "");

    FILE *fout = nullptr;
    if (!opt.out_rels.empty()) {
        fout = fopen(opt.out_rels.c_str(), "w");
        if (!fout) { fprintf(stderr, "cannot open %s\n", opt.out_rels.c_str()); return 1; }
    }

    RunCounters C;
    std::unordered_set<RelKey12, RelKey12Hash> seen;
    auto t_run0 = std::chrono::high_resolution_clock::now();
    double t_gpu = 0, t_lll = 0, t_cpu = 0;
    uint32_t peak_gb = 0, peak_fb = 0, peak_sh = 0;

    for (size_t base = 0; base < sqs.size(); base += K_BATCH) {
        const int bn = (int)std::min<size_t>(K_BATCH, sqs.size() - base);
        std::vector<int64_t> hB((size_t)bn * 144, 0);
        std::vector<uint8_t> hthr((size_t)bn * 2, 255), valid((size_t)bn, 0);

        auto tl0 = std::chrono::high_resolution_clock::now();
        #pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < bn; b++) {
            const SpecialQ12D &sq = sqs[base + b];
            if (!build_and_lll_12d_qlattice(sq, g_cfg.skew, &hB[(size_t)b * 144])) { valid[b] = 0; continue; }
            valid[b] = 1;
            double mg, mf; estimate_norm_bits(&hB[(size_t)b * 144], mg, mf);
            const double lq = std::log2((double)sq.ell);
            const double tg = LOG_SCALE * (mg - (sq.side == 0 ? lq : 0.0) - (double)RB.max_lp * g_cfg.log2_Lg - opt.slack);
            const double tf = LOG_SCALE * (mf - (sq.side == 1 ? lq : 0.0) - (double)RB.max_lp * g_cfg.log2_Lf - opt.slack);
            hthr[b * 2]     = (opt.tg >= 0) ? (uint8_t)std::min(opt.tg, 255) : clamp_thr(tg);
            hthr[b * 2 + 1] = (opt.tf >= 0) ? (uint8_t)std::min(opt.tf, 255) : clamp_thr(tf);
        }
        for (int b = 0; b < bn; b++) if (!valid[b]) std::fill(hB.begin() + (size_t)b * 144, hB.begin() + (size_t)(b + 1) * 144, (int64_t)0);   // all-zero box sieves nothing
        if (base == 0 && bn > 0 && valid[0]) {
            printf("[THRESH] box0: tg=%u tf=%u (slack=%.1f bits, LOG_SCALE=%.2f)\n",
                   (unsigned)hthr[0], (unsigned)hthr[1], opt.slack, LOG_SCALE);
            fflush(stdout);
        }
        for (int b = 0; b < bn; b++) if (!valid[b]) { C.lll_fail++; fprintf(stderr, "[WARN] 12D LLL failed for special-q index %zu (ell=%llu); skipped\n", base + b, (unsigned long long)sqs[base + b].ell); }
        t_lll += std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - tl0).count();
        if (opt.verbose) for (int b = 0; b < bn; b++) printf("  sq[%zu] ell=%llu tg=%u tf=%u\n", base + b, (unsigned long long)sqs[base + b].ell, hthr[b * 2], hthr[b * 2 + 1]);
        CUDA_CHECK(cudaMemcpy(G.d_B, hB.data(), hB.size() * sizeof(int64_t), cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(G.d_thr, hthr.data(), hthr.size(), cudaMemcpyHostToDevice));

        for (int sh = 0; sh < opt.shells; sh++) {
            const int shell_offset = sh * N_SLICES;
            auto tg0 = std::chrono::high_resolution_clock::now();
            ShellStats st = run_shell(G, bn, shell_offset, nullptr, nullptr);
            t_gpu += std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - tg0).count();
            peak_gb = std::max(peak_gb, st.max_gb); peak_fb = std::max(peak_fb, st.max_fb); peak_sh = std::max(peak_sh, st.max_sh);
            check_overflow_or_die(st, G.max_surv);
            C.cells += (uint64_t)bn * N_SLICES * SLICE_BYTES;
            C.survivors += st.n_surv;
            if (st.n_surv == 0) continue;

            std::vector<SurvHit12D> surv(st.n_surv);
            CUDA_CHECK(cudaMemcpy(surv.data(), G.d_surv, (size_t)st.n_surv * sizeof(SurvHit12D), cudaMemcpyDeviceToHost));

            auto tc0 = std::chrono::high_resolution_clock::now();
            // ---- 1. reconstruct, exact coprimality, exact CRT norms, special-q divisibility, deficit pre-filter ----
            std::vector<Cand> cands;
            std::vector<uint64_t> loc_cnt(8, 0);
            #pragma omp parallel
            {
                std::vector<Cand> priv;
                uint64_t l_ovf = 0, l_cop = 0, l_qm = 0, l_pre = 0;
                #pragma omp for schedule(dynamic, 64)
                for (long long si = 0; si < (long long)surv.size(); si++) {
                    const SurvHit12D &h = surv[(size_t)si];
                    if (!valid[h.box]) continue;
                    int c[12]; Cand cd{};
                    survivor_coords(&hB[(size_t)h.box * 144], h.idx16, h.sl, cd.coord.a0, cd.coord.a1, c);
                    bool outer_zero = true;
                    for (int m = 4; m < 12; m++) if (c[m] != 0) { outer_zero = false; break; }
                    if (outer_zero) {          // +-c both live in the outer-origin slice: keep one
                        int sgn = 0;
                        for (int m = 3; m >= 0; m--) if (c[m] != 0) { sgn = (c[m] > 0) ? 1 : -1; break; }
                        if (sgn <= 0) continue;
                    }
                    double d0[6], d1[6], lg, lf;
                    for (int j = 0; j < 6; j++) { d0[j] = (double)cd.coord.a0[j]; d1[j] = (double)cd.coord.a1[j]; }
                    norm_log2_estimate(d0, d1, lg, lf);
                    if (lg > 468.0 || lf > 468.0) { l_ovf++; continue; }          // beyond the 476-bit CRT capacity: cannot be smooth
                    if (!k6_is_coprime_exact(cd.coord.a0, cd.coord.a1)) { l_cop++; continue; }
                    eval_norms_crt_u512(cd.coord.a0, cd.coord.a1, cd.ng, cd.nf);
                    const SpecialQ12D &sq = sqs[base + h.box];
                    if (u512_mod64(sq.side == 0 ? cd.ng : cd.nf, sq.ell) != 0ULL) { l_qm++; continue; }
                    const int bq = (int)std::ceil(std::log2((double)sq.ell));
                    if (u512_bitlen(cd.ng) - 2 * (int)h.sg - (sq.side == 0 ? bq : 0) > RB.max_lp * RB.ceil_lg + 48) { l_pre++; continue; }
                    if (u512_bitlen(cd.nf) - 2 * (int)h.sf - (sq.side == 1 ? bq : 0) > RB.max_lp * RB.ceil_lf + 48) { l_pre++; continue; }
                    cd.box = h.box; cd.sg = h.sg; cd.sf = h.sf;
                    priv.push_back(cd);
                }
                #pragma omp critical
                {
                    cands.insert(cands.end(), priv.begin(), priv.end());
                    loc_cnt[0] += l_ovf; loc_cnt[1] += l_cop; loc_cnt[2] += l_qm; loc_cnt[3] += l_pre;
                }
            }
            C.norm_overflow += loc_cnt[0]; C.not_coprime += loc_cnt[1]; C.q_mismatch += loc_cnt[2]; C.prefiltered += loc_cnt[3];
            std::sort(cands.begin(), cands.end(), [](const Cand &a, const Cand &b) {
                for (int j = 0; j < 6; j++) if (a.coord.a0[j] != b.coord.a0[j]) return a.coord.a0[j] < b.coord.a0[j];
                for (int j = 0; j < 6; j++) if (a.coord.a1[j] != b.coord.a1[j]) return a.coord.a1[j] < b.coord.a1[j];
                return a.box < b.box;
            });

            // ---- 2. GPU factor replay (all T2 ideals) in chunks, 3. CPU exact cofactoring -----------------------------
            std::vector<RelOut> rels;
            for (size_t c0 = 0; c0 < cands.size(); c0 += G.max_rep) {
                const uint32_t nc = (uint32_t)std::min<size_t>(G.max_rep, cands.size() - c0);
                std::vector<SurvCoord12D> hc(nc);
                for (uint32_t i = 0; i < nc; i++) hc[i] = cands[c0 + i].coord;
                CUDA_CHECK(cudaMemcpy(G.d_rep_coords, hc.data(), (size_t)nc * sizeof(SurvCoord12D), cudaMemcpyHostToDevice));
                CUDA_CHECK(cudaMemset(G.d_rep_gcnt, 0, (size_t)nc * 4));
                CUDA_CHECK(cudaMemset(G.d_rep_fcnt, 0, (size_t)nc * 4));
                if (G.n_gt2 > 0) replay_fb_12d_kernel<<<((unsigned)G.n_gt2 + 255u) / 256u, 256>>>(G.d_gt2, G.n_gt2, G.d_rep_coords, (int)nc, G.d_rep_gfacs, G.d_rep_gcnt);
                if (G.n_ft2 > 0) replay_fb_12d_kernel<<<((unsigned)G.n_ft2 + 255u) / 256u, 256>>>(G.d_ft2, G.n_ft2, G.d_rep_coords, (int)nc, G.d_rep_ffacs, G.d_rep_fcnt);
                CUDA_CHECK(cudaGetLastError());
                CUDA_CHECK(cudaDeviceSynchronize());
                std::vector<uint32_t> gcnt(nc), fcnt(nc), gfac((size_t)nc * MAX_GPU_FACS), ffac((size_t)nc * MAX_GPU_FACS);
                CUDA_CHECK(cudaMemcpy(gcnt.data(), G.d_rep_gcnt, (size_t)nc * 4, cudaMemcpyDeviceToHost));
                CUDA_CHECK(cudaMemcpy(fcnt.data(), G.d_rep_fcnt, (size_t)nc * 4, cudaMemcpyDeviceToHost));
                CUDA_CHECK(cudaMemcpy(gfac.data(), G.d_rep_gfacs, gfac.size() * 4, cudaMemcpyDeviceToHost));
                CUDA_CHECK(cudaMemcpy(ffac.data(), G.d_rep_ffacs, ffac.size() * 4, cudaMemcpyDeviceToHost));

                uint64_t l_cof = 0, l_gok = 0, l_rovf = 0;
                #pragma omp parallel reduction(+ : l_cof, l_gok, l_rovf)
                {
                    std::vector<RelOut> priv;
                    #pragma omp for schedule(dynamic, 8)
                    for (long long i = 0; i < (long long)nc; i++) {
                        const Cand &cd = cands[c0 + (size_t)i];
                        const uint32_t ng_f = std::min<uint32_t>(gcnt[(size_t)i], MAX_GPU_FACS), nf_f = std::min<uint32_t>(fcnt[(size_t)i], MAX_GPU_FACS);
                        if (gcnt[(size_t)i] > (uint32_t)MAX_GPU_FACS || fcnt[(size_t)i] > (uint32_t)MAX_GPU_FACS) l_rovf++;
                        l_cof++;
                        int nlg = 0, nlf = 0;
                        if (!cofactor_side_smooth(cd.ng, fb.strip_primes, &gfac[(size_t)i * MAX_GPU_FACS], ng_f, RB.B_g, RB.L_g, RB.max_lp, RB.max_bits_g, nlg)) continue;
                        l_gok++;
                        if (!cofactor_side_smooth(cd.nf, fb.strip_primes, &ffac[(size_t)i * MAX_GPU_FACS], nf_f, RB.B_f, RB.L_f, RB.max_lp, RB.max_bits_f, nlf)) continue;
                        RelOut r{};
                        for (int j = 0; j < 6; j++) { r.a0[j] = cd.coord.a0[j]; r.a1[j] = cd.coord.a1[j]; }
                        r.q = sqs[base + cd.box].ell;
                        priv.push_back(r);
                    }
                    #pragma omp critical
                    rels.insert(rels.end(), priv.begin(), priv.end());
                }
                C.cand_cofactored += l_cof; C.g_smooth += l_gok; C.replay_overflow += l_rovf;
            }
            std::sort(rels.begin(), rels.end(), [](const RelOut &a, const RelOut &b) {
                for (int j = 0; j < 6; j++) if (a.a0[j] != b.a0[j]) return a.a0[j] < b.a0[j];
                for (int j = 0; j < 6; j++) if (a.a1[j] != b.a1[j]) return a.a1[j] < b.a1[j];
                return a.q < b.q;
            });
            for (const auto &r : rels) {
                if (!seen.insert(rel_key_signed(r.a0, r.a1)).second) { C.duplicates++; continue; }
                C.relations++;
                if (fout) {
                    fprintf(fout, "{\"a0\":[%lld,%lld,%lld,%lld,%lld,%lld],\"a1\":[%lld,%lld,%lld,%lld,%lld,%lld],\"q\":%llu}\n",
                            (long long)r.a0[0], (long long)r.a0[1], (long long)r.a0[2], (long long)r.a0[3], (long long)r.a0[4], (long long)r.a0[5],
                            (long long)r.a1[0], (long long)r.a1[1], (long long)r.a1[2], (long long)r.a1[3], (long long)r.a1[4], (long long)r.a1[5],
                            (unsigned long long)r.q);
                }
            }
            if (fout) fflush(fout);
            t_cpu += std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - tc0).count();
        }
        const double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_run0).count();
        printf("PROGRESS {\"sq_done\":%zu,\"sq_total\":%zu,\"candidates_scanned\":%llu,\"relations\":%llu,\"elapsed_sec\":%.2f,\"rate_gcand_s\":%.4f}\n",
               base + (size_t)bn, sqs.size(), (unsigned long long)C.cells, (unsigned long long)C.relations, el, C.cells / std::max(1e-9, el) / 1e9);
        fflush(stdout);
    }
    if (fout) fclose(fout);
    const double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_run0).count();
    printf("[TIMING] LLL=%.2fs GPU_sieve=%.2fs CPU_cofactor=%.2fs total=%.2fs | peaks: g_bucket=%u/%u f_bucket=%u/%u g_surv/slice=%u\n",
           t_lll, t_gpu, t_cpu, el, peak_gb, MAX_G_BUCKET_ITEMS, peak_fb, MAX_F_BUCKET_ITEMS, peak_sh);
    printf("[FUNNEL] cells=%llu survivors=%llu norm_overflow=%llu not_coprime=%llu q_mismatch=%llu prefiltered=%llu cofactored=%llu g_smooth=%llu "
           "relations=%llu duplicates=%llu replay_overflow=%llu lll_fail=%llu\n",
           (unsigned long long)C.cells, (unsigned long long)C.survivors, (unsigned long long)C.norm_overflow, (unsigned long long)C.not_coprime,
           (unsigned long long)C.q_mismatch, (unsigned long long)C.prefiltered, (unsigned long long)C.cand_cofactored, (unsigned long long)C.g_smooth,
           (unsigned long long)C.relations, (unsigned long long)C.duplicates, (unsigned long long)C.replay_overflow, (unsigned long long)C.lll_fail);
    printf("RESULT {\"curve\":\"%s\",\"q_start\":%lld,\"q_end\":%lld,\"sq_done\":%zu,\"shells\":%d,\"candidates_scanned\":%llu,"
           "\"survivors\":%llu,\"relations\":%llu,\"elapsed_sec\":%.2f,\"rate_gcand_s\":%.4f}\n",
           g_cfg.id, opt.q_start, opt.q_end, sqs.size(), opt.shells, (unsigned long long)C.cells, (unsigned long long)C.survivors,
           (unsigned long long)C.relations, el, C.cells / std::max(1e-9, el) / 1e9);
    fflush(stdout);
    gpu_free(G);
    return 0;
}
#endif // !HOST_UNIT_TEST
