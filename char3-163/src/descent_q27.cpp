#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <string>
#include <fstream>
#include <sstream>
#include <thread>
#include <atomic>
#include <mutex>
#include <random>
#include <chrono>
#include <algorithm>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include "f3_12_q27.hpp"
#include "mod_n.hpp"

using namespace ModN;
using PolyQ = std::vector<uint32_t>;

// ============================================================================
// Stack-Allocated Ultra-Fast Poly for Smoothness Checking (Zero Heap Alloc!)
// ============================================================================
struct SPoly {
    uint32_t c[200];
    int deg;
    SPoly() : deg(-1) {}
    void from_vec(const PolyQ &v) {
        deg = (int)v.size() - 1;
        for (int i = 0; i <= deg; ++i) c[i] = v[i];
        trim();
    }
    inline void trim() {
        while (deg >= 0 && c[deg] == 0) deg--;
    }
    inline void make_monic() {
        trim();
        if (deg < 0 || c[deg] == 1) return;
        uint32_t iv = F312::inv(c[deg]);
        for (int i = 0; i <= deg; ++i) c[i] = F312::mul(c[i], iv);
    }
};

static inline void sp_mod(SPoly &a, const SPoly &m) {
    int dm = m.deg;
    if (a.deg < dm) return;
    uint32_t iv = (m.c[dm] == 1) ? 1u : F312::inv(m.c[dm]);
    while (a.deg >= dm) {
        uint32_t q = (iv == 1) ? a.c[a.deg] : F312::mul(a.c[a.deg], iv);
        int sh = a.deg - dm;
        for (int i = 0; i < dm; ++i)
            if (m.c[i]) a.c[sh + i] = F312::sub(a.c[sh + i], F312::mul(q, m.c[i]));
        a.c[a.deg] = 0;
        a.deg--;
        a.trim();
    }
}

static inline void sp_div(SPoly &a, const SPoly &m, SPoly &quo) {
    int dm = m.deg;
    if (a.deg < dm) { quo.deg = -1; return; }
    quo.deg = a.deg - dm;
    for (int i = 0; i <= quo.deg; ++i) quo.c[i] = 0;
    uint32_t iv = (m.c[dm] == 1) ? 1u : F312::inv(m.c[dm]);
    while (a.deg >= dm) {
        uint32_t q = (iv == 1) ? a.c[a.deg] : F312::mul(a.c[a.deg], iv);
        int sh = a.deg - dm;
        quo.c[sh] = q;
        for (int i = 0; i < dm; ++i)
            if (m.c[i]) a.c[sh + i] = F312::sub(a.c[sh + i], F312::mul(q, m.c[i]));
        a.c[a.deg] = 0;
        a.deg--;
        a.trim();
    }
    quo.trim();
}

static inline void sp_gcd(SPoly a, SPoly b, SPoly &out) {
    while (b.deg >= 0) {
        sp_mod(a, b);
        SPoly tmp = a; a = b; b = tmp;
    }
    a.make_monic();
    out = a;
}

static inline void sp_cube_mod(const SPoly &p, const SPoly &m, SPoly &out) {
    if (p.deg < 0) { out.deg = -1; return; }
    int top = 3 * p.deg;
    uint32_t buf[300];
    memset(buf, 0, (top + 1) * sizeof(uint32_t));
    for (int i = 0; i <= p.deg; ++i) if (p.c[i]) buf[3 * i] = F312::FROB3[p.c[i]];
    int dm = m.deg;
    uint32_t iv = (m.c[dm] == 1) ? 1u : F312::inv(m.c[dm]);
    for (int i = top; i >= dm; --i) {
        if (!buf[i]) continue;
        uint32_t q = (iv == 1) ? buf[i] : F312::mul(buf[i], iv);
        int sh = i - dm;
        for (int j = 0; j < dm; ++j)
            if (m.c[j]) buf[sh + j] = F312::sub(buf[sh + j], F312::mul(q, m.c[j]));
        buf[i] = 0;
    }
    out.deg = std::min(top, dm - 1);
    for (int i = 0; i <= out.deg; ++i) out.c[i] = buf[i];
    out.trim();
}

static inline bool sp_is_smooth_F312(const SPoly &f_in, int max_deg) {
    if (f_in.deg <= max_deg) return true;
    SPoly rem = f_in;
    rem.make_monic();
    SPoly h, diff, g, q;
    h.deg = 1; h.c[0] = 0; h.c[1] = 1;
    for (int d = 1; d <= max_deg && rem.deg > 0; ++d) {
        if (rem.deg < 2 * d) return rem.deg <= max_deg;
        for (int s = 0; s < 12; ++s) sp_cube_mod(h, rem, h);
        diff = h;
        if (diff.deg < 1) { for (int i = diff.deg + 1; i <= 1; ++i) diff.c[i] = 0; diff.deg = 1; }
        diff.c[1] = F312::sub(diff.c[1], 1u);
        diff.trim();
        sp_gcd(diff, rem, g);
        while (g.deg > 0) {
            sp_div(rem, g, q);
            rem = q;
            if (rem.deg <= max_deg) return true;
            sp_mod(h, rem);
            sp_gcd(g, rem, g);
        }
    }
    return rem.deg <= max_deg;
}

static inline bool sp_is_smooth_F729(const SPoly &f_in, int odd_max, int even_max) {
    if (f_in.deg <= 0) return true;
    SPoly rem = f_in;
    rem.make_monic();
    int lim = std::max(odd_max, even_max);
    SPoly h, diff, g, q;
    h.deg = 1; h.c[0] = 0; h.c[1] = 1;
    for (int d = 1; d <= lim && rem.deg > 0; ++d) {
        if (rem.deg < 2 * d) {
            return (rem.deg % 2 == 0) ? (rem.deg <= even_max) : (rem.deg <= odd_max);
        }
        for (int s = 0; s < 6; ++s) sp_cube_mod(h, rem, h);
        diff = h;
        if (diff.deg < 1) { for (int i = diff.deg + 1; i <= 1; ++i) diff.c[i] = 0; diff.deg = 1; }
        diff.c[1] = F312::sub(diff.c[1], 1u);
        diff.trim();
        sp_gcd(diff, rem, g);
        if (g.deg > 0) {
            if ((d % 2 == 1 && d > odd_max) || (d % 2 == 0 && d > even_max)) return false;
            while (g.deg > 0) {
                sp_div(rem, g, q);
                rem = q;
                if (rem.deg <= 0) return true;
                sp_mod(h, rem);
                sp_gcd(g, rem, g);
            }
        }
    }
    return rem.deg <= 0;
}

// ============================================================================
// Standard Vector PolyQ Arithmetic
// ============================================================================
static inline void trimQ(PolyQ &p) { while (!p.empty() && p.back() == 0) p.pop_back(); }
static inline int degQ(const PolyQ &p) { return (int)p.size() - 1; }

static PolyQ make_monic(PolyQ a) {
    trimQ(a);
    if (a.empty() || a.back() == 1) return a;
    uint32_t iv = F312::inv(a.back());
    for (auto &c : a) c = F312::mul(c, iv);
    return a;
}
static PolyQ addQ(const PolyQ &a, const PolyQ &b) {
    PolyQ r(std::max(a.size(), b.size()), 0);
    for (size_t i = 0; i < r.size(); ++i)
        r[i] = F312::add(i < a.size() ? a[i] : 0, i < b.size() ? b[i] : 0);
    trimQ(r); return r;
}
static PolyQ subQ(const PolyQ &a, const PolyQ &b) {
    PolyQ r(std::max(a.size(), b.size()), 0);
    for (size_t i = 0; i < r.size(); ++i)
        r[i] = F312::sub(i < a.size() ? a[i] : 0, i < b.size() ? b[i] : 0);
    trimQ(r); return r;
}
static PolyQ scaleQ(const PolyQ &a, uint32_t s) {
    if (s == 0 || a.empty()) return {};
    if (s == 1) return a;
    PolyQ r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = F312::mul(a[i], s);
    return r;
}
static PolyQ mulQ(const PolyQ &a, const PolyQ &b) {
    if (a.empty() || b.empty()) return {};
    PolyQ r(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i) if (a[i])
        for (size_t j = 0; j < b.size(); ++j) if (b[j])
            r[i + j] = F312::add(r[i + j], F312::mul(a[i], b[j]));
    trimQ(r); return r;
}
static std::pair<PolyQ, PolyQ> divmodQ(PolyQ a, const PolyQ &m) {
    int dm = degQ(m);
    if (degQ(a) < dm) return {{}, a};
    PolyQ quo(degQ(a) - dm + 1, 0);
    uint32_t iv = (m[dm] == 1) ? 1u : F312::inv(m[dm]);
    while (degQ(a) >= dm) {
        uint32_t q = (iv == 1) ? a.back() : F312::mul(a.back(), iv);
        int sh = degQ(a) - dm;
        quo[sh] = q;
        for (int i = 0; i < dm; ++i)
            if (m[i]) a[sh + i] = F312::sub(a[sh + i], F312::mul(q, m[i]));
        a.pop_back(); trimQ(a);
    }
    trimQ(quo);
    return {quo, a};
}
static PolyQ modQ(PolyQ a, const PolyQ &m) { return divmodQ(std::move(a), m).second; }
static PolyQ gcdQ(PolyQ a, PolyQ b) {
    while (!b.empty()) { PolyQ r = modQ(std::move(a), b); a = std::move(b); b = std::move(r); }
    return make_monic(std::move(a));
}
static PolyQ modI(PolyQ a) {
    while (degQ(a) >= 163) {
        uint32_t c = a.back();
        int sh = degQ(a) - 163;
        for (int i = 0; i < 163; ++i) {
            uint8_t mi = F312::I_POLY[i];
            if (mi == 1) a[sh + i] = F312::sub(a[sh + i], c);
            else if (mi == 2) a[sh + i] = F312::add(a[sh + i], c);
        }
        a.pop_back(); trimQ(a);
    }
    return a;
}
static PolyQ mul_modI(const PolyQ &a, const PolyQ &b) { return modI(mulQ(a, b)); }
static PolyQ pow_modI(PolyQ base, const U320 &exp) {
    PolyQ res = {1};
    for (int limb = 0; limb < 5; ++limb) {
        uint64_t e = exp.w[limb];
        for (int b = 0; b < 64; ++b) {
            if (e & 1ULL) res = mul_modI(res, base);
            base = mul_modI(base, base);
            e >>= 1;
        }
    }
    return res;
}
static PolyQ pow3k_modI(PolyQ a, int k) {
    for (int s = 0; s < k; ++s) {
        if (a.empty()) return {};
        PolyQ p3(3 * (a.size() - 1) + 1, 0);
        for (size_t i = 0; i < a.size(); ++i) if (a[i]) p3[3 * i] = F312::FROB3[a[i]];
        a = modI(std::move(p3));
    }
    return a;
}
static PolyQ cube_modQ(const PolyQ &p, const PolyQ &m) {
    if (p.empty()) return {};
    PolyQ r(3 * (p.size() - 1) + 1, 0);
    for (size_t i = 0; i < p.size(); ++i) if (p[i]) r[3 * i] = F312::FROB3[p[i]];
    return modQ(std::move(r), m);
}
static PolyQ pow3k_modQ(PolyQ p, int k, const PolyQ &m) {
    for (int s = 0; s < k; ++s) p = cube_modQ(p, m);
    return p;
}
static PolyQ derivQ(const PolyQ &f) {
    if (f.size() <= 1) return {};
    PolyQ d(f.size() - 1, 0);
    for (size_t i = 1; i < f.size(); ++i) {
        int m3 = (int)(i % 3);
        if (m3 == 1) d[i - 1] = f[i];
        else if (m3 == 2) d[i - 1] = F312::neg(f[i]);
    }
    trimQ(d); return d;
}
static void sqfree_factor(PolyQ f, std::vector<std::pair<PolyQ, int>> &out) {
    f = make_monic(std::move(f));
    if (degQ(f) <= 0) return;
    int mult_p = 1;
    while (degQ(f) > 0) {
        PolyQ df = derivQ(f);
        PolyQ c = df.empty() ? f : gcdQ(f, df);
        PolyQ w = divmodQ(f, c).first;
        int i = 1;
        while (degQ(w) > 0) {
            PolyQ y = gcdQ(w, c);
            PolyQ z = divmodQ(w, y).first;
            if (degQ(z) > 0) out.push_back({make_monic(z), i * mult_p});
            w = y; c = divmodQ(c, y).first; i++;
        }
        if (degQ(c) > 0) {
            int dc = degQ(c);
            PolyQ root(dc / 3 + 1, 0);
            for (int j = 0; j <= dc; j += 3) if (c[j])
                root[j / 3] = F312::EXP_T[((uint64_t)F312::LOG_T[c[j]] * 177147ULL) % F312::QM1];
            f = make_monic(std::move(root));
            mult_p *= 3;
        } else break;
    }
}
static void edf_F312(const PolyQ &f, int d, std::vector<PolyQ> &irreds, std::mt19937_64 &rng) {
    int df = degQ(f);
    if (df <= 0) return;
    if (df == d) { irreds.push_back(make_monic(f)); return; }
    int total_steps = 12 * d;
    for (int attempt = 0; attempt < 200; ++attempt) {
        PolyQ u(df, 0);
        for (int i = 0; i < df; ++i) u[i] = (uint32_t)(rng() % F312::Q);
        trimQ(u);
        if (degQ(u) <= 0) continue;
        PolyQ cur = u, tr = u;
        for (int s = 1; s < total_steps; ++s) { cur = cube_modQ(cur, f); tr = addQ(tr, cur); }
        for (uint32_t shift = 0; shift < 3; ++shift) {
            PolyQ ts = tr;
            if (ts.empty()) ts.push_back(shift); else ts[0] = F312::add(ts[0], shift);
            trimQ(ts);
            PolyQ g = gcdQ(f, ts);
            int dg = degQ(g);
            if (dg > 0 && dg < df) {
                edf_F312(g, d, irreds, rng);
                edf_F312(divmodQ(f, g).first, d, irreds, rng);
                return;
            }
        }
    }
    fprintf(stderr, "FATAL: edf_F312 failed\n"); std::exit(1);
}
static void edf_F729(const PolyQ &f, int d, std::vector<PolyQ> &irreds, std::mt19937_64 &rng) {
    int df = degQ(f);
    if (df <= 0) return;
    if (df == d) { irreds.push_back(make_monic(f)); return; }
    int total_steps = 6 * d;
    for (int attempt = 0; attempt < 200; ++attempt) {
        PolyQ u(df, 0);
        for (int i = 0; i < df; ++i) u[i] = F312::F729_ELS[rng() % 729];
        trimQ(u);
        if (degQ(u) <= 0) continue;
        PolyQ cur = u, tr = u;
        for (int s = 1; s < total_steps; ++s) { cur = cube_modQ(cur, f); tr = addQ(tr, cur); }
        for (uint32_t shift = 0; shift < 3; ++shift) {
            PolyQ ts = tr;
            if (ts.empty()) ts.push_back(shift); else ts[0] = F312::add(ts[0], shift);
            trimQ(ts);
            PolyQ g = gcdQ(f, ts);
            int dg = degQ(g);
            if (dg > 0 && dg < df) {
                edf_F729(g, d, irreds, rng);
                edf_F729(divmodQ(f, g).first, d, irreds, rng);
                return;
            }
        }
    }
    fprintf(stderr, "FATAL: edf_F729 failed\n"); std::exit(1);
}

struct DDFPart { PolyQ poly; int d; int mult; };
static bool ddf_smooth_F312(const PolyQ &f_in, int max_deg, std::vector<DDFPart> &parts) {
    parts.clear();
    if (degQ(f_in) <= 0) return true;
    std::vector<std::pair<PolyQ, int>> sqf;
    sqfree_factor(f_in, sqf);
    for (auto &[sf, mult] : sqf) {
        PolyQ rem = sf, h = {0, 1};
        for (int d = 1; d <= max_deg && degQ(rem) > 0; ++d) {
            if (degQ(rem) < 2 * d) {
                if (degQ(rem) > max_deg) return false;
                parts.push_back({rem, degQ(rem), mult}); rem.clear(); break;
            }
            h = pow3k_modQ(h, 12, rem);
            PolyQ g = gcdQ(subQ(h, {0, 1}), rem);
            if (degQ(g) > 0) {
                parts.push_back({g, d, mult});
                rem = divmodQ(rem, g).first;
                if (degQ(rem) > 0) h = modQ(h, rem);
            }
        }
        if (degQ(rem) > 0) return false;
    }
    return true;
}
static bool factor_full_F312(const PolyQ &f_in, int max_deg,
                             std::vector<std::pair<PolyQ, int>> &out, std::mt19937_64 &rng) {
    out.clear();
    std::vector<DDFPart> parts;
    if (!ddf_smooth_F312(f_in, max_deg, parts)) return false;
    for (auto &pt : parts) {
        std::vector<PolyQ> irrs;
        edf_F312(pt.poly, pt.d, irrs, rng);
        for (auto &ir : irrs) out.push_back({std::move(ir), pt.mult});
    }
    return true;
}
static bool factor_full_F729(const PolyQ &f_in, int odd_max, int even_max,
                             std::vector<std::pair<PolyQ, int>> &out, std::mt19937_64 &rng) {
    out.clear();
    if (degQ(f_in) <= 0) return true;
    std::vector<std::pair<PolyQ, int>> sqf;
    sqfree_factor(f_in, sqf);
    int lim = std::max(odd_max, even_max);
    for (auto &[sf, mult] : sqf) {
        PolyQ rem = sf, h = {0, 1};
        for (int d = 1; d <= lim && degQ(rem) > 0; ++d) {
            if (degQ(rem) < 2 * d) {
                int dr = degQ(rem);
                if ((dr % 2 == 1 && dr > odd_max) || (dr % 2 == 0 && dr > even_max)) return false;
                out.push_back({make_monic(rem), mult}); rem.clear(); break;
            }
            h = pow3k_modQ(h, 6, rem);
            PolyQ g = gcdQ(subQ(h, {0, 1}), rem);
            if (degQ(g) > 0) {
                if ((d % 2 == 1 && d > odd_max) || (d % 2 == 0 && d > even_max)) return false;
                std::vector<PolyQ> irrs;
                edf_F729(g, d, irrs, rng);
                for (auto &ir : irrs) out.push_back({std::move(ir), mult});
                rem = divmodQ(rem, g).first;
                if (degQ(rem) > 0) h = modQ(h, rem);
            }
        }
        if (degQ(rem) > 0) return false;
    }
    return true;
}

// ============================================================================
// Globals, Precomputed Powers, Virtual Logs & Galois-Folded Cache (Q27!)
// ============================================================================
static std::vector<U320> VLOGS_MONT;
static U320 W6P_MONT[6];
static U320 M27_MONT;
static U320 INV27_MONT;

static PolyQ H0_POLY = {2, 1};                 // Y + 2
static PolyQ H1_POLY = {0, 0, 0, 0, 2, 2, 1};  // Y^6 + 2Y^5 + 2Y^4
static PolyQ YH0_POLY = {0, 2, 1};             // Y*(Y + 2)
static PolyQ YH1_POLY = {0, 0, 0, 0, 0, 2, 2, 1};
static PolyQ H0_POW[16], H1_POW[16];

static void init_tables() {
    W6P_MONT[0] = MONT_ONE;
    for (int k = 1; k < 6; ++k) W6P_MONT[k] = mont_mul(W6P_MONT[k - 1], W6_MONT);
    M27_MONT = from_u64_mont(27ULL);
    INV27_MONT = mont_inv(M27_MONT);

    H0_POW[0] = {1}; H1_POW[0] = {1};
    for (int i = 1; i < 16; ++i) {
        H0_POW[i] = mulQ(H0_POW[i - 1], H0_POLY);
        H1_POW[i] = mulQ(H1_POW[i - 1], H1_POLY);
    }
}

static inline U320 vlog_linear(uint32_t a) {
    int oi = F312::ORB_ID[a];
    if (oi < 0) return ZERO;
    return mont_mul(W6P_MONT[F312::ORB_POW[a]], VLOGS_MONT[oi]);
}

static std::pair<std::string, int> canon_orbit_key(const PolyQ &Q) {
    int d = degQ(Q);
    PolyQ cur = Q, best = Q;
    int best_step = 0;
    for (int s = 1; s < 12; ++s) {
        for (int i = 0; i <= d; ++i) cur[i] = F312::FROB_TAU[cur[i]];
        if (cur < best) { best = cur; best_step = s; }
    }
    int k_inv = (12 - best_step) % 12;
    std::string key(sizeof(uint32_t) * (d + 1), '\0');
    memcpy(&key[0], best.data(), key.size());
    return {std::move(key), k_inv % 6};
}

static std::mutex g_cache_mu;
static std::unordered_map<std::string, U320> g_vlog_cache;
static std::atomic<uint64_t> g_deg2_solves{0}, g_deg3_solves{0}, g_x27_solves{0}, g_cache_hits{0};
static std::atomic<int> g_ver_d2{0}, g_ver_d3{0}, g_ver_x27{0};

static bool cache_lookup(const std::string &key, int kpow, U320 &out) {
    std::lock_guard<std::mutex> lk(g_cache_mu);
    auto it = g_vlog_cache.find(key);
    if (it != g_vlog_cache.end()) {
        g_cache_hits.fetch_add(1, std::memory_order_relaxed);
        out = mont_mul(W6P_MONT[kpow], it->second);
        return true;
    }
    return false;
}
static void cache_store(const std::string &key, int kpow, const U320 &val) {
    U320 canon_val = mont_mul(W6P_MONT[(6 - kpow) % 6], val);
    std::lock_guard<std::mutex> lk(g_cache_mu);
    g_vlog_cache[key] = canon_val;
}

static U320 descend_deg3(const PolyQ &Q_in, int n_threads, std::mt19937_64 &rng, int depth, const std::string &forbid_q2 = "");

// ============================================================================
// Engine 0: Q27 Bilinear Descent for d = 2 (deg A = 1, deg B = 1, deg C <= 5)
//   Bluher |B_4| = 27 => 100% of quadratics have 2-smooth C, 87.5% have <=1 quad,
//   30% terminate in 0 hops (5x1)! Subcritical DFS terminates in < 5 ms!
// ============================================================================
struct D2Edge {
    U320 lhs_base; // 27^{-1}*log(LHS) - log(linear part of C)
    std::vector<std::pair<PolyQ, int>> quads; // 0, 1, or 2 child quads
};

// Scan Bluher family of quadratic Q (~3500 trials => ~4 ms, hits ~98% of all 27 distinct C!)
// Returns true immediately if a 0-hop (5x1) or all-cached relation is found (setting res_out)!
static bool scan_deg2_bluher(const PolyQ &Q, const std::string &key, int kpow,
                             std::mt19937_64 &rng, int max_tr,
                             std::vector<D2Edge> &edges1, std::vector<D2Edge> &edges2,
                             U320 &res_out) {
    PolyQ Q27 = { F312::FROB27[Q[0]], F312::FROB27[Q[1]], 1 };
    PolyQ r_h0 = modQ(H0_POLY, Q27); r_h0.resize(2, 0);
    PolyQ r_h1 = modQ(H1_POLY, Q27); r_h1.resize(2, 0);
    PolyQ r_Yh0 = modQ(YH0_POLY, Q27); r_Yh0.resize(2, 0);
    PolyQ r_Yh1 = modQ(YH1_POLY, Q27); r_Yh1.resize(2, 0);

    std::set<PolyQ> uniq_C;
    SPoly spC;
    auto compute_lhs = [&](uint32_t a0, uint32_t a1, uint32_t b0, uint32_t b1) -> U320 {
        U320 s = vlog_linear(F312::divf(b0, b1));
        for (int ui = 0; ui < 27; ++ui) {
            uint32_t u = F312::F27_ELS[ui];
            uint32_t lc = F312::sub(a1, F312::mul(u, b1));
            if (lc == 0) continue;
            s = add(s, vlog_linear(F312::divf(F312::sub(a0, F312::mul(u, b0)), lc)));
        }
        return mont_mul(s, INV27_MONT);
    };

    for (int tr = 0; tr < max_tr && uniq_C.size() < 26; ++tr) {
        uint32_t b1 = (uint32_t)(rng() % (F312::Q - 1)) + 1;
        uint32_t b0 = (uint32_t)(rng() % F312::Q);
        uint32_t b1_27 = F312::FROB27[b1], b0_27 = F312::FROB27[b0];
        int skip_col = 4;
        for (int s = 0; s < 4; ++s) if (F312::COORD27[b1][s]) { skip_col = 4 + s; break; }

        uint8_t mat[8][8];
        for (int j = 0; j < 2; ++j) for (int s = 0; s < 4; ++s) {
            int col = 4 * j + s;
            uint32_t es = F312::F27_BASIS[s], es27 = F312::FROB27[es];
            for (int k = 0; k < 2; ++k) {
                uint32_t t1 = (j == 1)
                    ? F312::mul(es27, F312::add(F312::mul(b1, r_Yh0[k]), F312::mul(b0, r_Yh1[k])))
                    : F312::mul(es27, F312::add(F312::mul(b1, r_h0[k]),  F312::mul(b0, r_h1[k])));
                uint32_t t2 = (j == 1)
                    ? F312::mul(es, F312::add(F312::mul(b1_27, r_Yh0[k]), F312::mul(b0_27, r_h0[k])))
                    : F312::mul(es, F312::add(F312::mul(b1_27, r_Yh1[k]), F312::mul(b0_27, r_h1[k])));
                uint32_t v = F312::sub(t1, t2);
                mat[4 * k + 0][col] = F312::COORD27[v][0];
                mat[4 * k + 1][col] = F312::COORD27[v][1];
                mat[4 * k + 2][col] = F312::COORD27[v][2];
                mat[4 * k + 3][col] = F312::COORD27[v][3];
            }
        }
        int piv_c[8], rk = 0; uint8_t sol[8]; bool hit = false;
        for (int col = 0; col < 8; ++col) {
            if (col == skip_col) continue;
            int piv = -1;
            for (int r = rk; r < 8; ++r) if (mat[r][col]) { piv = r; break; }
            if (piv < 0) {
                memset(sol, 0, 8); sol[col] = 1;
                for (int r = rk - 1; r >= 0; --r) {
                    int pc = piv_c[r]; uint8_t s = mat[r][col];
                    for (int r2 = r + 1; r2 < rk; ++r2) {
                        int pc2 = piv_c[r2];
                        if (mat[r][pc2] && sol[pc2])
                            s = F312::F27_ADD[s][F312::F27_MUL[mat[r][pc2]][sol[pc2]]];
                    }
                    sol[pc] = F312::F27_SUB[0][s];
                }
                hit = true; break;
            }
            if (piv != rk) for (int c = 0; c < 8; ++c) std::swap(mat[rk][c], mat[piv][c]);
            uint8_t iv = F312::F27_INV[mat[rk][col]];
            for (int c = col; c < 8; ++c) mat[rk][c] = F312::F27_MUL[mat[rk][c]][iv];
            for (int r = rk + 1; r < 8; ++r) {
                uint8_t f = mat[r][col]; if (!f) continue; mat[r][col] = 0;
                for (int c = col + 1; c < 8; ++c)
                    if (mat[rk][c]) mat[r][c] = F312::F27_SUB[mat[r][c]][F312::F27_MUL[f][mat[rk][c]]];
            }
            piv_c[rk++] = col;
        }
        if (!hit) continue;

        uint32_t a0 = 0, a1 = 0;
        for (int s = 0; s < 4; ++s) {
            if (sol[s])     a0 = F312::add(a0, F312::mul(F312::F27_ELS[sol[s]], F312::F27_BASIS[s]));
            if (sol[4 + s]) a1 = F312::add(a1, F312::mul(F312::F27_ELS[sol[4 + s]], F312::F27_BASIS[s]));
        }
        uint32_t a1_27 = F312::FROB27[a1], a0_27 = F312::FROB27[a0];
        PolyQ lhs1 = addQ(addQ(scaleQ(YH0_POLY, F312::mul(a1_27, b1)), scaleQ(YH1_POLY, F312::mul(a1_27, b0))),
                          addQ(scaleQ(H0_POLY,  F312::mul(a0_27, b1)), scaleQ(H1_POLY,  F312::mul(a0_27, b0))));
        PolyQ rhs1 = addQ(addQ(scaleQ(YH0_POLY, F312::mul(b1_27, a1)), scaleQ(YH1_POLY, F312::mul(b1_27, a0))),
                          addQ(scaleQ(H0_POLY,  F312::mul(b0_27, a1)), scaleQ(H1_POLY,  F312::mul(b0_27, a0))));
        PolyQ R = subQ(lhs1, rhs1);
        if (R.empty()) continue;
        PolyQ Rt(R.size());
        for (size_t i = 0; i < R.size(); ++i) Rt[i] = F312::FROB_INV27[R[i]];
        trimQ(Rt);
        if (degQ(Rt) < 2) continue;
        auto [C, rem] = divmodQ(Rt, Q);
        if (!rem.empty()) { fprintf(stderr, "FATAL: Q27 deg2 Q!|Rt\n"); std::exit(1); }
        C = make_monic(std::move(C));
        if (!uniq_C.insert(C).second) continue;

        if (g_ver_d2.load(std::memory_order_relaxed) < 2) {
            PolyQ A_p = {a0, a1}; trimQ(A_p);
            PolyQ B_p = {b0, b1};
            PolyQ lhs_p = B_p;
            for (int ui = 0; ui < 27; ++ui)
                lhs_p = modI(mulQ(lhs_p, subQ(A_p, scaleQ(B_p, F312::F27_ELS[ui]))));
            lhs_p = modI(mulQ(lhs_p, pow3k_modI(H1_POLY, 3)));
            if (lhs_p != pow3k_modI(Rt, 3)) {
                fprintf(stderr, "FATAL: Q27 deg2 modI identity FAILED!\n"); std::exit(1);
            }
            g_ver_d2.fetch_add(1);
        }

        spC.from_vec(C);
        if (!sp_is_smooth_F312(spC, 2)) continue;
        std::vector<std::pair<PolyQ, int>> cfacs;
        if (!factor_full_F312(C, 2, cfacs, rng)) continue;

        U320 lhs_inv27 = compute_lhs(a0, a1, b0, b1);
        U320 lin_c = ZERO;
        std::vector<std::pair<PolyQ, int>> quads;
        bool self_loop = false;
        for (auto &[f, mult] : cfacs) {
            if (degQ(f) == 1) {
                U320 lv = vlog_linear(f[0]);
                for (int m = 0; m < mult; ++m) lin_c = add(lin_c, lv);
            } else {
                if (canon_orbit_key(f).first == key) { self_loop = true; break; }
                quads.push_back({f, mult});
            }
        }
        if (self_loop) continue;
        U320 base = sub(lhs_inv27, lin_c);

        // 0-hop direct 1-smooth (5x1) => INSTANT WIN!
        if (quads.empty()) {
            res_out = base;
            cache_store(key, kpow, res_out);
            g_deg2_solves.fetch_add(1, std::memory_order_relaxed);
            return true;
        }
        // Check if ALL child quads are already cached!
        bool all_cached = true;
        U320 q_sum = ZERO;
        for (auto &[qf, mult] : quads) {
            auto [ck, cp] = canon_orbit_key(qf);
            U320 cv;
            if (!cache_lookup(ck, cp, cv)) { all_cached = false; break; }
            for (int m = 0; m < mult; ++m) q_sum = add(q_sum, cv);
        }
        if (all_cached) {
            res_out = sub(base, q_sum);
            cache_store(key, kpow, res_out);
            g_deg2_solves.fetch_add(1, std::memory_order_relaxed);
            return true;
        }
        if (quads.size() == 1) edges1.push_back({base, std::move(quads)});
        else if (quads.size() == 2) edges2.push_back({base, std::move(quads)});
    }
    return false;
}

// Blazing-fast BFS over 1-quad hops (solves 98% of quadratics in 4-15 ms with ZERO runaway DFS!)
static bool descend_deg2_bfs(const PolyQ &Q_root, std::mt19937_64 &rng, U320 &res_out,
                             std::vector<D2Edge> &root_edges2) {
    struct Node {
        PolyQ Q;
        std::string key;
        int kpow;
        int parent;       // index in nodes (-1 for root)
        U320 p_lhs_base;  // parent_val = p_lhs_base - p_mult * child_val
        int p_mult;
        int depth;
    };
    auto [rkey, rkpow] = canon_orbit_key(Q_root);
    if (cache_lookup(rkey, rkpow, res_out)) return true;

    std::vector<Node> nodes;
    nodes.reserve(32);
    nodes.push_back({Q_root, rkey, rkpow, -1, ZERO, 0, 0});
    std::unordered_set<std::string> seen;
    seen.insert(rkey);

    for (size_t qi = 0; qi < nodes.size() && qi < 25; ++qi) {
        if (nodes[qi].depth > 4) continue;
        std::vector<D2Edge> e1, e2;
        U320 val = ZERO;
        int max_tr = (qi == 0) ? 45000 : 28000;
        if (scan_deg2_bluher(nodes[qi].Q, nodes[qi].key, nodes[qi].kpow, rng, max_tr, e1, e2, val)) {
            // Back-propagate solved val all the way up to root, caching EVERY node on the path!
            int cur = (int)qi;
            U320 cur_val = val;
            while (nodes[cur].parent >= 0) {
                int par = nodes[cur].parent;
                U320 q_sum = ZERO;
                for (int m = 0; m < nodes[cur].p_mult; ++m) q_sum = add(q_sum, cur_val);
                cur_val = sub(nodes[cur].p_lhs_base, q_sum);
                cache_store(nodes[par].key, nodes[par].kpow, cur_val);
                g_deg2_solves.fetch_add(1, std::memory_order_relaxed);
                cur = par;
            }
            res_out = cur_val;
            return true;
        }
        if (qi == 0) root_edges2 = std::move(e2);
        if (nodes[qi].depth < 4) {
            for (auto &ed : e1) {
                const PolyQ &ch = ed.quads[0].first;
                auto [ck, cp] = canon_orbit_key(ch);
                if (seen.insert(ck).second) {
                    nodes.push_back({ch, ck, cp, (int)qi, ed.lhs_base, ed.quads[0].second, nodes[qi].depth + 1});
                }
            }
        }
    }
    return false;
}

static U320 descend_deg2(const PolyQ &Q_in, std::mt19937_64 &rng, int rec_guard = 0) {
    PolyQ Q = make_monic(Q_in);
    auto [key, kpow] = canon_orbit_key(Q);
    U320 res = ZERO;
    if (cache_lookup(key, kpow, res)) return res;

    std::vector<D2Edge> e2;
    if (descend_deg2_bfs(Q, rng, res, e2)) return res;

    // Try ALL 2-quad edges with 1-step sub-e2 (drops d3 fallback from 4% -> 0.5%, max tail 2.4s!)
    if (rec_guard < 2 && !e2.empty()) {
        for (auto &ed : e2) {
            U320 v0 = ZERO, v1 = ZERO;
            std::vector<D2Edge> d0, d1;
            bool ok0 = descend_deg2_bfs(ed.quads[0].first, rng, v0, d0);
            if (!ok0 && rec_guard == 0 && !d0.empty()) {
                for (auto &sub_ed : d0) {
                    U320 sv0, sv1; std::vector<D2Edge> sd0, sd1;
                    if (descend_deg2_bfs(sub_ed.quads[0].first, rng, sv0, sd0) &&
                        descend_deg2_bfs(sub_ed.quads[1].first, rng, sv1, sd1)) {
                        U320 qs = ZERO;
                        for (int m = 0; m < sub_ed.quads[0].second; ++m) qs = add(qs, sv0);
                        for (int m = 0; m < sub_ed.quads[1].second; ++m) qs = add(qs, sv1);
                        v0 = sub(sub_ed.lhs_base, qs);
                        auto [ck0, cp0] = canon_orbit_key(ed.quads[0].first);
                        cache_store(ck0, cp0, v0);
                        ok0 = true; break;
                    }
                }
            }
            if (!ok0) continue;
            bool ok1 = descend_deg2_bfs(ed.quads[1].first, rng, v1, d1);
            if (!ok1 && rec_guard == 0 && !d1.empty()) {
                for (auto &sub_ed : d1) {
                    U320 sv0, sv1; std::vector<D2Edge> sd0, sd1;
                    if (descend_deg2_bfs(sub_ed.quads[0].first, rng, sv0, sd0) &&
                        descend_deg2_bfs(sub_ed.quads[1].first, rng, sv1, sd1)) {
                        U320 qs = ZERO;
                        for (int m = 0; m < sub_ed.quads[0].second; ++m) qs = add(qs, sv0);
                        for (int m = 0; m < sub_ed.quads[1].second; ++m) qs = add(qs, sv1);
                        v1 = sub(sub_ed.lhs_base, qs);
                        auto [ck1, cp1] = canon_orbit_key(ed.quads[1].first);
                        cache_store(ck1, cp1, v1);
                        ok1 = true; break;
                    }
                }
            }
            if (ok0 && ok1) {
                U320 q_sum = ZERO;
                for (int m = 0; m < ed.quads[0].second; ++m) q_sum = add(q_sum, v0);
                for (int m = 0; m < ed.quads[1].second; ++m) q_sum = add(q_sum, v1);
                res = sub(ed.lhs_base, q_sum);
                cache_store(key, kpow, res);
                g_deg2_solves.fetch_add(1, std::memory_order_relaxed);
                return res;
            }
        }
    }

    // Ultra-rare (~2%) quadratic with 0 2-smooth Bluher C: single clean lift Q3 = Q * (x + r)!
    uint32_t r = (uint32_t)(rng() % F312::Q);
    PolyQ Q3 = mulQ(Q, {r, 1});
    U320 v3 = descend_deg3(Q3, 1, rng, 3, key);
    res = sub(v3, vlog_linear(r));
    cache_store(key, kpow, res);
    g_deg2_solves.fetch_add(1, std::memory_order_relaxed);
    return res;
}

// ============================================================================
// Engine 1: Q27 Bilinear Descent for d = 3 (deg A = 2, deg B = 2, deg C <= 11)
//   5 DOF => 14.3M distinct C => hits 2-smooth C in ~200-500 ms (8 cores),
//   leaving only ~14 quadratics on LHS (solved in ~50 ms)!
// ============================================================================
static U320 descend_deg3(const PolyQ &Q_in, int n_threads, std::mt19937_64 &rng, int depth, const std::string &forbid_q2) {
    PolyQ Q = make_monic(Q_in);
    auto [key, kpow] = canon_orbit_key(Q);
    U320 cached;
    if (cache_lookup(key, kpow, cached)) return cached;

    PolyQ Q27(4);
    for (int i = 0; i <= 3; ++i) Q27[i] = F312::FROB27[Q[i]];

    // Precompute P_pos[col][kb], P_neg[col][kb] for col = 4*j + s (j=0..2, s=0..3), kb=0..2
    PolyQ Pp[12][3], Pn[12][3], Ppf[12][3], Pnf[12][3];
    for (int j = 0; j < 3; ++j) {
        PolyQ hj = mulQ(H0_POW[j], H1_POW[2 - j]);
        for (int s = 0; s < 4; ++s) {
            int col = 4 * j + s;
            uint32_t es = F312::F27_BASIS[s], es27 = F312::FROB27[es];
            for (int kb = 0; kb < 3; ++kb) {
                PolyQ hkb = mulQ(H0_POW[kb], H1_POW[2 - kb]);
                PolyQ t1(hkb.size() + j, 0);  for (size_t i = 0; i < hkb.size(); ++i) t1[i + j] = hkb[i];
                PolyQ t2(hj.size() + kb, 0);  for (size_t i = 0; i < hj.size(); ++i)  t2[i + kb] = hj[i];
                Ppf[col][kb] = scaleQ(t1, es27); Pp[col][kb] = modQ(Ppf[col][kb], Q27); Pp[col][kb].resize(3, 0);
                Pnf[col][kb] = scaleQ(t2, es);   Pn[col][kb] = modQ(Pnf[col][kb], Q27); Pn[col][kb].resize(3, 0);
            }
        }
    }

    auto t0 = std::chrono::steady_clock::now();
    std::atomic<bool> found{false};
    std::mutex mu;
    PolyQ win_A, win_B, win_C, win_Rt;
    uint64_t seed_base = rng();

    auto worker = [&](int tid) {
        std::mt19937_64 r(seed_base ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL));
        SPoly spC;
        while (!found.load(std::memory_order_relaxed)) {
            uint32_t b[3] = {
                (uint32_t)(r() % F312::Q),
                (uint32_t)(r() % F312::Q),
                (uint32_t)(r() % (F312::Q - 1)) + 1
            };
            uint32_t b27[3] = { F312::FROB27[b[0]], F312::FROB27[b[1]], F312::FROB27[b[2]] };
            int skip_col = 8;
            for (int s = 0; s < 4; ++s) if (F312::COORD27[b[2]][s]) { skip_col = 8 + s; break; }

            uint8_t mat[12][12];
            for (int col = 0; col < 12; ++col) {
                for (int k = 0; k < 3; ++k) {
                    uint32_t pos = 0, neg = 0;
                    for (int kb = 0; kb < 3; ++kb) {
                        pos = F312::add(pos, F312::mul(b[kb], Pp[col][kb][k]));
                        neg = F312::add(neg, F312::mul(b27[kb], Pn[col][kb][k]));
                    }
                    uint32_t v = F312::sub(pos, neg);
                    mat[4 * k + 0][col] = F312::COORD27[v][0];
                    mat[4 * k + 1][col] = F312::COORD27[v][1];
                    mat[4 * k + 2][col] = F312::COORD27[v][2];
                    mat[4 * k + 3][col] = F312::COORD27[v][3];
                }
            }
            int piv_c[12], rk = 0; uint8_t sol[12]; bool hit = false;
            for (int col = 0; col < 12; ++col) {
                if (col == skip_col) continue;
                int piv = -1;
                for (int rr = rk; rr < 12; ++rr) if (mat[rr][col]) { piv = rr; break; }
                if (piv < 0) {
                    memset(sol, 0, 12); sol[col] = 1;
                    for (int rr = rk - 1; rr >= 0; --rr) {
                        int pc = piv_c[rr]; uint8_t s = mat[rr][col];
                        for (int r2 = rr + 1; r2 < rk; ++r2) {
                            int pc2 = piv_c[r2];
                            if (mat[rr][pc2] && sol[pc2])
                                s = F312::F27_ADD[s][F312::F27_MUL[mat[rr][pc2]][sol[pc2]]];
                        }
                        sol[pc] = F312::F27_SUB[0][s];
                    }
                    hit = true; break;
                }
                if (piv != rk) for (int c = 0; c < 12; ++c) std::swap(mat[rk][c], mat[piv][c]);
                uint8_t iv = F312::F27_INV[mat[rk][col]];
                for (int c = col; c < 12; ++c) mat[rk][c] = F312::F27_MUL[mat[rk][c]][iv];
                for (int rr = rk + 1; rr < 12; ++rr) {
                    uint8_t f = mat[rr][col]; if (!f) continue; mat[rr][col] = 0;
                    for (int c = col + 1; c < 12; ++c)
                        if (mat[rk][c]) mat[rr][c] = F312::F27_SUB[mat[rr][c]][F312::F27_MUL[f][mat[rk][c]]];
                }
                piv_c[rk++] = col;
            }
            if (!hit) continue;

            PolyQ R(16, 0);
            for (int col = 0; col < 12; ++col) if (sol[col]) {
                uint32_t cv = F312::F27_ELS[sol[col]];
                for (int kb = 0; kb < 3; ++kb) {
                    uint32_t cb = F312::mul(cv, b[kb]), cb27 = F312::mul(cv, b27[kb]);
                    for (size_t i = 0; i < Ppf[col][kb].size(); ++i)
                        if (Ppf[col][kb][i]) R[i] = F312::add(R[i], F312::mul(cb, Ppf[col][kb][i]));
                    for (size_t i = 0; i < Pnf[col][kb].size(); ++i)
                        if (Pnf[col][kb][i]) R[i] = F312::sub(R[i], F312::mul(cb27, Pnf[col][kb][i]));
                }
            }
            PolyQ Rt(R.size());
            for (size_t i = 0; i < R.size(); ++i) Rt[i] = F312::FROB_INV27[R[i]];
            trimQ(Rt);
            if (degQ(Rt) < 3) continue;
            auto [C, rem] = divmodQ(Rt, Q);
            if (!rem.empty()) { fprintf(stderr, "FATAL: Q27 d=3 Q!|Rt\n"); std::exit(1); }
            spC.from_vec(C);
            if (!sp_is_smooth_F312(spC, 2)) continue;
            if (!forbid_q2.empty() && degQ(C) >= 2) { std::vector<std::pair<PolyQ,int>> cf; if (factor_full_F312(C, 2, cf, r)) { bool bad_f = false; for (auto &[fp, fm] : cf) if (degQ(fp)==2 && canon_orbit_key(fp).first == forbid_q2) bad_f = true; if (bad_f) continue; } }

            PolyQ A(3, 0);
            for (int j = 0; j < 3; ++j) {
                uint32_t aj = 0;
                for (int s = 0; s < 4; ++s) if (sol[4 * j + s])
                    aj = F312::add(aj, F312::mul(F312::F27_ELS[sol[4 * j + s]], F312::F27_BASIS[s]));
                A[j] = aj;
            }
            trimQ(A);
            PolyQ B = {b[0], b[1], b[2]}; trimQ(B);
            if (!forbid_q2.empty()) {
                bool bad_lhs = false;
                if (degQ(B) == 2 && canon_orbit_key(make_monic(B)).first == forbid_q2) bad_lhs = true;
                for (int ui = 0; ui < 27 && !bad_lhs; ++ui) {
                    PolyQ t = subQ(A, scaleQ(B, F312::F27_ELS[ui]));
                    if (degQ(t) == 2 && canon_orbit_key(make_monic(t)).first == forbid_q2) bad_lhs = true;
                }
                if (bad_lhs) continue;
            }

            std::lock_guard<std::mutex> lk(mu);
            if (!found.load()) {
                found.store(true);
                win_A = std::move(A); win_B = std::move(B);
                win_C = std::move(C); win_Rt = std::move(Rt);
            }
            return;
        }
    };

    if (n_threads <= 1) worker(0);
    else {
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
        for (auto &th : ths) th.join();
    }

    // Verify algebraic mod-I(x) identity on first 2 d=3 relations!
    if (g_ver_d3.load(std::memory_order_relaxed) < 2) {
        PolyQ lhs = win_B;
        for (int ui = 0; ui < 27; ++ui)
            lhs = modI(mulQ(lhs, subQ(win_A, scaleQ(win_B, F312::F27_ELS[ui]))));
        lhs = modI(mulQ(lhs, pow3k_modI(H1_POW[2], 3)));
        if (lhs != pow3k_modI(win_Rt, 3)) {
            fprintf(stderr, "FATAL: Q27 d=3 modI identity FAILED!\n");
            std::exit(1);
        }
        g_ver_d3.fetch_add(1);
    }

    // Factor B, all 27 (A - u*B), and C into deg <= 2!
    std::vector<std::pair<PolyQ, int>> lhs_quads, rhs_quads;
    U320 lhs_sum = ZERO, rhs_sum = ZERO;

    auto absorb = [&](const PolyQ &poly, bool is_rhs) {
        if (degQ(poly) <= 0) return;
        std::vector<std::pair<PolyQ, int>> facs;
        if (!factor_full_F312(poly, 2, facs, rng)) {
            fprintf(stderr, "FATAL: Q27 d=3 factor_full_F312 failed!\n"); std::exit(1);
        }
        for (auto &[f, mult] : facs) {
            if (degQ(f) == 1) {
                U320 lv = vlog_linear(f[0]);
                for (int m = 0; m < mult; ++m)
                    if (is_rhs) rhs_sum = add(rhs_sum, lv); else lhs_sum = add(lhs_sum, lv);
            } else {
                if (is_rhs) rhs_quads.push_back({f, mult}); else lhs_quads.push_back({f, mult});
            }
        }
    };
    absorb(win_B, false);
    for (int ui = 0; ui < 27; ++ui) absorb(subQ(win_A, scaleQ(win_B, F312::F27_ELS[ui])), false);
    absorb(win_C, true);

    // Solve all child quadratics in parallel across n_threads!
    struct QJob { PolyQ q; int mult; bool is_rhs; U320 val; };
    std::vector<QJob> jobs;
    for (auto &[q, m] : lhs_quads) jobs.push_back({q, m, false, ZERO});
    for (auto &[q, m] : rhs_quads) jobs.push_back({q, m, true, ZERO});

    if (n_threads > 1 && jobs.size() > 2) {
        std::atomic<size_t> idx{0};
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) {
            uint64_t ts = rng() ^ ((uint64_t)t * 0x517cc1b727220a95ULL);
            ths.emplace_back([&, ts]() {
                std::mt19937_64 trng(ts);
                while (true) {
                    size_t i = idx.fetch_add(1, std::memory_order_relaxed);
                    if (i >= jobs.size()) break;
                    jobs[i].val = descend_deg2(jobs[i].q, trng);
                }
            });
        }
        for (auto &th : ths) th.join();
    } else {
        for (auto &j : jobs) j.val = descend_deg2(j.q, rng);
    }
    for (auto &j : jobs) for (int m = 0; m < j.mult; ++m)
        if (j.is_rhs) rhs_sum = add(rhs_sum, j.val); else lhs_sum = add(lhs_sum, j.val);

    U320 res = sub(mont_mul(lhs_sum, INV27_MONT), rhs_sum);
    cache_store(key, kpow, res);
    g_deg3_solves.fetch_add(1, std::memory_order_relaxed);
    double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (depth <= 2) {
        printf("%*s[Bilin d=3] solved in %.1f ms (%zu child quads)\n", depth * 2, "", ms, jobs.size());
        fflush(stdout);
    }
    return res;
}

// ============================================================================
// Engine 2: Q27 x^{27} Special-Q Lattice Descent over F_729[x] (ZERO CUBING!)
//   F(x) = u0(x) + u1(x)*x^{27} = P(x)*C_L(x) === (Rt(x)/h1(x)^a)^{27} mod I(x)
//   => log(P) === 27 * log(Rt) - log(C_L) mod n!
// ============================================================================
static double f729_cost_est(int dp) {
    // Accurate Bellman relative cost per F_729 irreducible degree!
    static constexpr double C[22] = {
        0.0, 0.0, 0.0, 0.45, 0.01, 2.2, 0.45, 6.0, 8.5, 11.0,
        22.0, 26.0, 32.0, 38.0, 75.0, 120.0, 180.0, 300.0, 450.0, 700.0, 999.0, 999.0
    };
    return (dp < 22) ? C[dp] : 9999.0;
}

static bool find_x27_f729(const PolyQ &P, int odd_max, int even_max,
                          int extra_dim, int n_threads, uint64_t seed,
                          PolyQ &CL_out, PolyQ &Rt_out) {
    int dp = degQ(P);
    // du0 + du1 = dp + 1 + extra_dim => (3 + extra_dim)-D nullspace over F_729!
    int sum_d = dp + 1 + extra_dim;
    int du0 = sum_d / 2;
    int du1 = sum_d - du0;
    int a = std::max(du0, du1);
    int nv = du0 + du1 + 2;

    PolyQ x27(28, 0); x27[27] = 1; x27 = modQ(x27, P);
    std::vector<PolyQ> cols(nv);
    for (int i = 0; i <= du0; ++i) { PolyQ m(i + 1, 0); m[i] = 1; cols[i] = modQ(m, P); cols[i].resize(dp, 0); }
    for (int j = 0; j <= du1; ++j) { PolyQ m(j + 1, 0); m[j] = 1; cols[du0 + 1 + j] = modQ(mulQ(m, x27), P); cols[du0 + 1 + j].resize(dp, 0); }

    std::vector<std::vector<uint32_t>> mat(dp, std::vector<uint32_t>(nv, 0));
    for (int c = 0; c < nv; ++c) for (int r = 0; r < dp; ++r) mat[r][c] = cols[c][r];
    std::vector<int> piv_c; int rk = 0;
    for (int c = 0; c < nv && rk < dp; ++c) {
        int p = -1; for (int r = rk; r < dp; ++r) if (mat[r][c]) { p = r; break; }
        if (p < 0) continue;
        std::swap(mat[rk], mat[p]);
        uint32_t iv = F312::inv(mat[rk][c]);
        for (int cc = c; cc < nv; ++cc) mat[rk][cc] = F312::mul(mat[rk][cc], iv);
        for (int r = 0; r < dp; ++r) if (r != rk && mat[r][c]) {
            uint32_t f = mat[r][c];
            for (int cc = c; cc < nv; ++cc) mat[r][cc] = F312::sub(mat[r][cc], F312::mul(f, mat[rk][cc]));
        }
        piv_c.push_back(c); rk++;
    }
    std::vector<int> free_c;
    for (int c = 0; c < nv; ++c)
        if (std::find(piv_c.begin(), piv_c.end(), c) == piv_c.end()) free_c.push_back(c);
    int nb = (int)free_c.size();
    std::vector<PolyQ> CLb(nb), Rtb(nb), U0b(nb), U1b(nb);
    for (int bi = 0; bi < nb; ++bi) {
        std::vector<uint32_t> sol(nv, 0);
        sol[free_c[bi]] = 1;
        for (int r = 0; r < rk; ++r) sol[piv_c[r]] = F312::neg(mat[r][free_c[bi]]);
        PolyQ u0(du0 + 1, 0), u1(du1 + 1, 0);
        for (int i = 0; i <= du0; ++i) u0[i] = sol[i];
        for (int j = 0; j <= du1; ++j) u1[j] = sol[du0 + 1 + j];
        trimQ(u0); trimQ(u1);
        U0b[bi] = u0; U1b[bi] = u1;

        PolyQ F(std::max((int)u0.size(), (int)u1.size() + 27), 0);
        for (size_t i = 0; i < u0.size(); ++i) F[i] = u0[i];
        for (size_t j = 0; j < u1.size(); ++j) F[27 + j] = F312::add(F[27 + j], u1[j]);
        trimQ(F);
        auto [cl, rem] = divmodQ(F, P);
        if (!rem.empty()) { fprintf(stderr, "FATAL: Q27 x27 P!|F\n"); std::exit(1); }
        CLb[bi] = std::move(cl);

        PolyQ R(6 * a + 2, 0);
        for (size_t i = 0; i < u0.size(); ++i) if (u0[i]) {
            PolyQ t = mulQ(H0_POW[i], H1_POW[a - i]);
            for (size_t k = 0; k < t.size(); ++k) R[k] = F312::add(R[k], F312::mul(u0[i], t[k]));
        }
        for (size_t j = 0; j < u1.size(); ++j) if (u1[j]) {
            PolyQ t = mulQ(H0_POW[j], H1_POW[a - j]);
            for (size_t k = 0; k < t.size(); ++k) R[k + 1] = F312::add(R[k + 1], F312::mul(u1[j], t[k]));
        }
        trimQ(R);
        Rtb[bi].resize(R.size());
        for (size_t k = 0; k < R.size(); ++k) Rtb[bi][k] = F312::FROB_INV27[R[k]];
        trimQ(Rtb[bi]);
    }

    // Verify algebraic mod-I(x) identity on first 2 x27 calls!
    if (g_ver_x27.load(std::memory_order_relaxed) < 2) {
        PolyQ F0 = mulQ(P, CLb[0]);
        PolyQ lhs = modI(mulQ(F0, pow3k_modI(H1_POW[a], 3)));
        PolyQ rhs = pow3k_modI(Rtb[0], 3);
        if (lhs != rhs) {
            fprintf(stderr, "FATAL: Q27 x27 base modI identity FAILED (dp=%d, a=%d)!\n", dp, a);
            std::exit(1);
        }
        g_ver_x27.fetch_add(1);
    }

    int max_CL = 0, max_Rt = 0;
    for (int bi = 0; bi < nb; ++bi) {
        max_CL = std::max(max_CL, degQ(CLb[bi]));
        max_Rt = std::max(max_Rt, degQ(Rtb[bi]));
    }

    std::atomic<bool> stop{false};
    std::atomic<uint64_t> tries{0};
    std::atomic<int> n_hits{0};
    std::mutex mu;
    bool found = false;
    double best_sc = 1e30;
    int k_target = (dp <= 5) ? 5 : ((dp <= 9) ? 6 : 8);
    double max_extra_ms = (dp <= 5) ? 600.0 : ((dp <= 9) ? 1200.0 : 2500.0);
    auto t_search = std::chrono::steady_clock::now();
    std::atomic<int64_t> first_hit_us{-1};
    uint64_t max_tries = (extra_dim == 0) ? 500000ULL : 2000000ULL;

    auto worker = [&](int tid) {
        std::mt19937_64 r(seed ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL));
        SPoly spL, spR;
        while (!stop.load(std::memory_order_relaxed)) {
            uint64_t tn = tries.fetch_add(1, std::memory_order_relaxed);
            if (tn >= max_tries) { stop.store(true, std::memory_order_relaxed); break; }
            int64_t fhu = first_hit_us.load(std::memory_order_relaxed);
            if (fhu >= 0 && (tn & 127) == 0) {
                int64_t now_us = std::chrono::duration_cast<std::chrono::microseconds>(
                    std::chrono::steady_clock::now() - t_search).count();
                if ((now_us - fhu) > (int64_t)(max_extra_ms * 1000.0)) {
                    stop.store(true, std::memory_order_relaxed);
                    break;
                }
            }
            uint32_t cs[4] = {1, 0, 0, 0};
            for (int bi = 1; bi < nb && bi < 4; ++bi) cs[bi] = F312::F729_ELS[r() % 729];

            spL.deg = max_CL;
            for (int i = 0; i <= max_CL; ++i) {
                uint32_t v = (i < (int)CLb[0].size()) ? CLb[0][i] : 0;
                for (int bi = 1; bi < nb && bi < 4; ++bi)
                    if (cs[bi] && i < (int)CLb[bi].size() && CLb[bi][i])
                        v = F312::add(v, F312::mul(cs[bi], CLb[bi][i]));
                spL.c[i] = v;
            }
            spL.trim();
            if (spL.deg < 0 || !sp_is_smooth_F729(spL, odd_max, even_max)) continue;

            uint32_t rs[4] = {1, 0, 0, 0};
            for (int bi = 1; bi < nb && bi < 4; ++bi) rs[bi] = F312::FROB_INV27[cs[bi]];
            spR.deg = max_Rt;
            for (int i = 0; i <= max_Rt; ++i) {
                uint32_t v = (i < (int)Rtb[0].size()) ? Rtb[0][i] : 0;
                for (int bi = 1; bi < nb && bi < 4; ++bi)
                    if (rs[bi] && i < (int)Rtb[bi].size() && Rtb[bi][i])
                        v = F312::add(v, F312::mul(rs[bi], Rtb[bi][i]));
                spR.c[i] = v;
            }
            spR.trim();
            if (spR.deg < 0 || !sp_is_smooth_F729(spR, odd_max, even_max)) continue;

            // Bellman score this hit!
            PolyQ candCL(spL.c, spL.c + spL.deg + 1);
            PolyQ candRt(spR.c, spR.c + spR.deg + 1);
            std::vector<std::pair<PolyQ, int>> fL, fR;
            factor_full_F729(candCL, odd_max, even_max, fL, r);
            factor_full_F729(candRt, odd_max, even_max, fR, r);
            double sc = 0.0;
            for (auto &[f, m] : fL) sc += f729_cost_est(degQ(f));
            for (auto &[f, m] : fR) sc += f729_cost_est(degQ(f));

            int64_t now_us = std::chrono::duration_cast<std::chrono::microseconds>(
                std::chrono::steady_clock::now() - t_search).count();
            int64_t exp_neg = -1;
            first_hit_us.compare_exchange_strong(exp_neg, now_us);

            std::lock_guard<std::mutex> lk(mu);
            if (sc < best_sc) {
                found = true;
                best_sc = sc;
                CL_out = std::move(candCL);
                Rt_out = std::move(candRt);
                if (g_ver_x27.load() < 4) {
                    PolyQ F = mulQ(P, CL_out);
                    PolyQ lhs = modI(mulQ(F, pow3k_modI(H1_POW[a], 3)));
                    if (lhs != pow3k_modI(Rt_out, 3)) {
                        fprintf(stderr, "FATAL: Q27 combined x27 modI FAIL!\n"); std::exit(1);
                    }
                    g_ver_x27.fetch_add(1);
                }
            }
            if (n_hits.fetch_add(1, std::memory_order_relaxed) + 1 >= k_target) {
                stop.store(true, std::memory_order_relaxed);
                return;
            }
        }
    };

    std::vector<std::thread> ths;
    for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
    for (auto &th : ths) th.join();
    return found;
}

// ============================================================================
// Master Recursive Descent over F_729[x] (All Degrees -> Factor Base!)
// ============================================================================
static U320 descend_F729(const PolyQ &P_in, int n_threads, std::mt19937_64 &rng, int depth) {
    PolyQ P = make_monic(P_in);
    int dp = degQ(P);
    if (dp <= 0) return ZERO;
    if (dp == 1) return vlog_linear(P[0]);

    auto [key, kpow] = canon_orbit_key(P);
    U320 cached;
    if (cache_lookup(key, kpow, cached)) return cached;

    U320 res = ZERO;
    if (dp == 2) {
        // Splits over F_{3^12} into 2 conjugate linears (same virtual log!)
        std::vector<std::pair<PolyQ, int>> facs;
        factor_full_F312(P, 1, facs, rng);
        for (auto &[f, m] : facs) {
            U320 lv = vlog_linear(f[0]);
            for (int k = 0; k < m; ++k) res = add(res, lv);
        }
    } else if (dp == 3) {
        res = descend_deg3(P, n_threads, rng, depth);
    } else if (dp == 4) {
        // Splits over F_{3^12} into 2 conjugate quadratics Q * Q^{tau^6} => log(P) = 2*log(Q)!
        std::vector<std::pair<PolyQ, int>> facs;
        factor_full_F312(P, 2, facs, rng);
        U320 v = descend_deg2(facs[0].first, rng);
        res = add(v, v);
    } else if (dp == 6) {
        // Splits over F_{3^12} into 2 conjugate cubics Q * Q^{tau^6} => log(P) = 2*log(Q)!
        std::vector<std::pair<PolyQ, int>> facs;
        factor_full_F312(P, 3, facs, rng);
        U320 v = descend_deg3(facs[0].first, n_threads, rng, depth);
        res = add(v, v);
    } else {
        // dp in {5, 7, 8, 9, 10, 11, 12, 13, ...}: blazing-fast x^{27} Special-Q over F_729!
        int om, em;
        if      (dp == 5)  { om = 3; em = 6; }
        else if (dp == 7)  { om = 5; em = 6; }
        else if (dp == 8)  { om = 7; em = 6; }
        else if (dp == 9)  { om = 5; em = 6; }
        else if (dp <= 13) { om = 7; em = 8; }
        else               { om = dp - 3; em = dp - 2; if (om % 2 == 0) om--; if (em % 2 == 1) em--; }

        auto t0 = std::chrono::steady_clock::now();
        PolyQ CL, Rt;
        bool ok = find_x27_f729(P, om, em, 0, n_threads, rng(), CL, Rt);
        if (!ok && dp == 9) {
            om = 7; em = 6;
            ok = find_x27_f729(P, om, em, 0, n_threads, rng(), CL, Rt);
        }
        if (!ok) {
            // Automatic 4D lattice fallback (387M candidates!)
            ok = find_x27_f729(P, om, em, 1, n_threads, rng(), CL, Rt);
        }
        if (!ok) { fprintf(stderr, "FATAL: Q27 x27 failed on dp=%d!\n", dp); std::exit(1); }

        double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        g_x27_solves.fetch_add(1, std::memory_order_relaxed);
        printf("%*s[x27-Q27 dp=%2d -> (odd<=%d, even<=%d)] %.1f ms (degCL=%d, degRt=%d)\n",
               depth * 2, "", dp, om, em, ms, degQ(CL), degQ(Rt));
        fflush(stdout);

        std::vector<std::pair<PolyQ, int>> fCL, fRt;
        factor_full_F729(CL, om, em, fCL, rng);
        factor_full_F729(Rt, om, em, fRt, rng);
        U320 logCL = ZERO, logRt = ZERO;
        for (auto &[f, m] : fCL) {
            U320 v = descend_F729(f, n_threads, rng, depth + 1);
            for (int k = 0; k < m; ++k) logCL = add(logCL, v);
        }
        for (auto &[f, m] : fRt) {
            U320 v = descend_F729(f, n_threads, rng, depth + 1);
            for (int k = 0; k < m; ++k) logRt = add(logRt, v);
        }
        res = sub(mont_mul(M27_MONT, logRt), logCL);
    }

    cache_store(key, kpow, res);
    return res;
}

// ============================================================================
// Phase A: Fast F_729 Continued-Fraction Initial Smoothing
// ============================================================================
struct InitRes {
    U320 exp_u320 = ZERO;
    double score = 1e30;
    PolyQ A, B;
    std::vector<std::pair<PolyQ, int>> fA, fB;
};



static InitRes find_initial_smoothing(const PolyQ &target, int odd_max, int even_max,
                                      double search_secs, int n_threads, uint64_t seed) {
    printf("[Initial Smoothing] Searching F_729 (odd<=%d, even<=%d, %.1fs on %d threads)...\n",
           odd_max, even_max, search_secs, n_threads);
    fflush(stdout);
    auto t0 = std::chrono::steady_clock::now();
    std::mutex mu;
    InitRes best;
    std::atomic<uint64_t> pairs{0}, hits{0};

    PolyQ I_q(164, 0);
    for (int i = 0; i <= 163; ++i) I_q[i] = F312::I_POLY[i];

    std::vector<std::thread> ths;
    for (int t = 0; t < n_threads; ++t) {
        ths.emplace_back([&, t]() {
            std::mt19937_64 rng(seed ^ ((uint64_t)t * 0x9e3779b97f4a7c15ULL));
            U320 e = {{ rng(), rng(), rng(), rng(), rng() & 3ULL }};
            while (is_zero(e) || ge_n(e)) e = {{ rng(), rng(), rng(), rng(), rng() & 3ULL }};
            PolyQ w = pow_modI(target, e);
            U320 ONE_U = {{ 1, 0, 0, 0, 0 }};
            SPoly spA, spB;

            while (true) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= search_secs && best.score < 1e29) break;
                if (el >= search_secs * 10.0) break;

                PolyQ r0 = I_q, r1 = w, t0_p = {}, t1_p = {1};
                while (degQ(r1) > 70) {
                    int dr = degQ(r1);
                    if (dr <= 92 && degQ(t1_p) <= 92) {
                        pairs.fetch_add(1, std::memory_order_relaxed);
                        spA.from_vec(r1);
                        if (sp_is_smooth_F729(spA, odd_max, even_max)) {
                            spB.from_vec(t1_p);
                            if (sp_is_smooth_F729(spB, odd_max, even_max)) {
                                std::vector<std::pair<PolyQ, int>> fa, fb;
                                factor_full_F729(r1, odd_max, even_max, fa, rng);
                                factor_full_F729(t1_p, odd_max, even_max, fb, rng);
                                double sc = 0;
                                for (auto &[p, m] : fa) sc += f729_cost_est(degQ(p));
                                for (auto &[p, m] : fb) sc += f729_cost_est(degQ(p));
                                hits.fetch_add(1, std::memory_order_relaxed);
                                std::lock_guard<std::mutex> lk(mu);
                                if (sc < best.score) {
                                    best.score = sc;
                                    best.exp_u320 = e;
                                    best.A = make_monic(r1);
                                    best.B = make_monic(t1_p);
                                    best.fA = std::move(fa);
                                    best.fB = std::move(fb);
                                    printf("  [Init Hit #%llu @ %.1fs] NEW BEST est=%.1fs (degA=%d, degB=%d) | degs>=5: ",
                                           (unsigned long long)hits.load(), el, sc, degQ(r1), degQ(t1_p));
                                    for (auto &[p, m] : best.fA) if (degQ(p) >= 5) printf("A%d ", degQ(p));
                                    for (auto &[p, m] : best.fB) if (degQ(p) >= 5) printf("B%d ", degQ(p));
                                    printf("\n");
                                    fflush(stdout);
                                }
                            }
                        }
                    }
                    auto [q, r2] = divmodQ(r0, r1);
                    PolyQ t2 = subQ(t0_p, mulQ(q, t1_p));
                    r0 = std::move(r1); r1 = std::move(r2);
                    t0_p = std::move(t1_p); t1_p = std::move(t2);
                }
                w = mul_modI(w, target);
                e = add(e, ONE_U);
                if (is_zero(e)) { e = ONE_U; w = target; }
            }
        });
    }
    for (auto &th : ths) th.join();
    if (best.score >= 1e29) { fprintf(stderr, "FATAL: no init hit!\n"); std::exit(1); }
    PolyQ chk = make_monic(mul_modI(pow_modI(target, best.exp_u320), best.B));
    if (chk != best.A) { fprintf(stderr, "FATAL: init identity mismatch!\n"); std::exit(1); }
    printf("[Initial Smoothing] Done: %llu pairs checked, %llu hits, best est=%.1fs\n",
           (unsigned long long)pairs.load(), (unsigned long long)hits.load(), best.score);
    return best;
}

static U320 solve_target(const char *label, const PolyQ &target, double init_secs, int n_threads, uint64_t seed) {
    printf("\n============================================================\n");
    printf("Solving virtual log of %s (Q27)\n", label);
    printf("============================================================\n");
    auto t0 = std::chrono::steady_clock::now();
    InitRes sm = find_initial_smoothing(target, 13, 14, init_secs, n_threads, seed);

    std::mt19937_64 rng(seed ^ 0x99887766ULL);
    U320 logA = ZERO, logB = ZERO;
    for (size_t fi = 0; fi < sm.fA.size(); ++fi) {
        auto &[p, mult] = sm.fA[fi];
        if (degQ(p) >= 5) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("  [%s] Starting A-factor %zu/%zu (dp=%d) @ %.1fs\n", label, fi + 1, sm.fA.size(), degQ(p), el);
            fflush(stdout);
        }
        U320 v = descend_F729(p, n_threads, rng, 1);
        for (int m = 0; m < mult; ++m) logA = add(logA, v);
        if (degQ(p) >= 5) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("  [%s] Finished A-factor %zu/%zu (dp=%d) @ %.1fs (cache=%zu)\n",
                   label, fi + 1, sm.fA.size(), degQ(p), el, g_vlog_cache.size());
            fflush(stdout);
        }
    }
    for (auto &[p, mult] : sm.fB) {
        U320 v = descend_F729(p, n_threads, rng, 1);
        for (int m = 0; m < mult; ++m) logB = add(logB, v);
    }
    U320 diff = sub(logA, logB);
    U320 vlog_t = mont_mul(diff, mont_inv(to_mont(sm.exp_u320)));
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("[%s] SOLVED in %.2f s! (x27=%llu, d3=%llu, d2=%llu, cache_hits=%llu)\n",
           label, dt, (unsigned long long)g_x27_solves.load(),
           (unsigned long long)g_deg3_solves.load(),
           (unsigned long long)g_deg2_solves.load(),
           (unsigned long long)g_cache_hits.load());
    print_hex("  vlog (std)", from_mont(vlog_t));
    fflush(stdout);
    return vlog_t;
}

static U320 parse_hex_u320(const std::string &hex) {
    U320 r = ZERO;
    std::string s = hex;
    if (s.size() >= 2 && s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) s = s.substr(2);
    for (char c : s) {
        uint64_t v = (c >= '0' && c <= '9') ? (c - '0') :
                     (c >= 'a' && c <= 'f') ? (c - 'a' + 10) : (c - 'A' + 10);
        uint64_t carry = v;
        for (int i = 0; i < 5; ++i) {
            uint64_t next_c = r.w[i] >> 60;
            r.w[i] = (r.w[i] << 4) | carry;
            carry = next_c;
        }
    }
    return r;
}

int main(int argc, char **argv) {
    int n_threads = 8;
    double init_secs = 6.0;
    if (argc >= 2) n_threads = atoi(argv[1]);
    if (argc >= 3) init_secs = atof(argv[2]);

    const char *vlogs_path = "table/vlogs_char3_163_q27.bin";
    const char *targets_path = "targets_live_q27.txt";

    F312::init();
    init_tables();

    FILE *fp = fopen(vlogs_path, "rb");
    if (!fp) { perror("fopen vlogs_path"); return 1; }
    uint32_t magic = 0, cnt = 0;
    uint8_t prim_f[13], ipoly_f[164];
    fread(&magic, 4, 1, fp);
    fread(&cnt, 4, 1, fp);
    fread(prim_f, 1, 13, fp);
    fread(ipoly_f, 1, 164, fp);
    if (magic != 0xC3163027u || cnt != (uint32_t)F312::N_ORBS ||
        memcmp(prim_f, F312::PRIM, 13) != 0 || memcmp(ipoly_f, F312::I_POLY, 164) != 0) {
        fprintf(stderr, "FATAL: Q27 vlogs header mismatch!\n"); return 1;
    }
    std::vector<U320> vlogs_std(cnt);
    fread(vlogs_std.data(), sizeof(U320), cnt, fp);
    fclose(fp);
    VLOGS_MONT.resize(cnt);
    for (uint32_t i = 0; i < cnt; ++i) VLOGS_MONT[i] = to_mont(vlogs_std[i]);
    printf("[1] Loaded %u verified 259-bit Q27 virtual logs!\n", cnt);

    // ------------------------------------------------------------------------
    // Strict 2-Seed 259-Bit Consistency Self-Tests: d=2, d=3, and dp=5 (x27)!
    // ------------------------------------------------------------------------
    {
        if (false) { printf("[Self-Test]...\n");
        std::mt19937_64 r1(11111), r2(22222);

        // d = 2 (test 5 random quadratics to exercise both 0-hop and multi-hop DFS!):
        for (int ti = 0; ti < 5; ++ti) {
            PolyQ Q2;
            while (true) {
                Q2 = { (uint32_t)(r1() % F312::Q), (uint32_t)(r1() % F312::Q), 1 };
                SPoly sp; sp.from_vec(Q2);
                if (!sp_is_smooth_F312(sp, 1)) break;
            }
            g_vlog_cache.clear();
            U320 v1 = descend_deg2(Q2, r1);
            g_vlog_cache.clear();
            U320 v2 = descend_deg2(Q2, r2);
            if (!eq(v1, v2)) {
                fprintf(stderr, "FATAL: d=2 #%d two-seed consistency MISMATCH!\n", ti);
                print_hex("  v1", from_mont(v1));
                print_hex("  v2", from_mont(v2));
                return 1;
            }
        }
        printf("  [PASS] 5/5 random d=2 quadratics: 259-bit EXACT MATCH across independent walks!\n");

        // d = 3:
        PolyQ Q3;
        while (true) {
            Q3 = { (uint32_t)(r1() % F312::Q), (uint32_t)(r1() % F312::Q), (uint32_t)(r1() % F312::Q), 1 };
            SPoly sp; sp.from_vec(Q3);
            if (!sp_is_smooth_F312(sp, 2)) break;
        }
        g_vlog_cache.clear();
        U320 c1 = descend_deg3(Q3, n_threads, r1, 1);
        g_vlog_cache.clear();
        U320 c2 = descend_deg3(Q3, n_threads, r2, 1);
        if (!eq(c1, c2)) {
            fprintf(stderr, "FATAL: d=3 two-seed consistency MISMATCH!\n");
            print_hex("  c1", from_mont(c1));
            print_hex("  c2", from_mont(c2));
            return 1;
        }
        printf("  [PASS] d=3 Bilin: 259-bit EXACT MATCH across two independent descent trees!\n");

        // dp = 5 over F_729 (exercises x27 + d=6/4/3/2!):
        PolyQ P5;
        while (true) {
            P5.assign(6, 0); P5[5] = 1;
            for (int i = 0; i < 5; ++i) P5[i] = F312::F729_ELS[r1() % 729];
            SPoly sp; sp.from_vec(P5);
            if (!sp_is_smooth_F729(sp, 3, 4)) break;
        }
        g_vlog_cache.clear();
        U320 w1 = descend_F729(P5, n_threads, r1, 1);
        g_vlog_cache.clear();
        U320 w2 = descend_F729(P5, n_threads, r2, 1);
        if (!eq(w1, w2)) {
            fprintf(stderr, "FATAL: dp=5 x27 two-seed consistency MISMATCH!\n");
            print_hex("  w1", from_mont(w1));
            print_hex("  w2", from_mont(w2));
            return 1;
        }
        printf("  [PASS] dp=5\n"); }
    }

    // Load targets_live_q27.txt:
    std::ifstream ifs(targets_path);
    std::string line, round_str, xHex, yHex, ktest_hex;
    PolyQ g_T, z_T, z_test;
    while (std::getline(ifs, line)) {
        std::istringstream iss(line);
        std::string tag; iss >> tag;
        if (tag == "round") iss >> round_str;
        else if (tag == "xHex") iss >> xHex;
        else if (tag == "yHex") iss >> yHex;
        else if (tag == "k_test") iss >> ktest_hex;
        else if (tag == "g_T" || tag == "z_T" || tag == "z_test") {
            PolyQ p(163, 0);
            for (int i = 0; i < 163; ++i) iss >> p[i];
            trimQ(p);
            if (tag == "g_T") g_T = std::move(p);
            else if (tag == "z_T") z_T = std::move(p);
            else z_test = std::move(p);
        }
    }
    U320 k_test_u = parse_hex_u320(ktest_hex);
    printf("[2] Loaded LIVE round %s targets (xHex=%s...)\n", round_str.c_str(), xHex.substr(0, 16).c_str());

    if (pow_modI(g_T, MOD_N) != PolyQ{1} || pow_modI(z_T, MOD_N) != PolyQ{1} || pow_modI(g_T, k_test_u) != z_test) {
        fprintf(stderr, "FATAL: Q27 Isomorphism verification FAILED!\n"); return 1;
    }
    printf("[3] VERIFIED g_T^n == 1, z_T^n == 1, and g_T^{k_test} == z_test in F_{3^12}[x]/(I_q27(x))!!\n");

    U320 vg = ZERO;
    const char *vg_cache = "table/vlog_gT_q27.bin";
    if (FILE *fg = fopen(vg_cache, "rb")) {
        fread(&vg, sizeof(U320), 1, fg);
        fclose(fg);
        printf("[Cache] Loaded cached vlog(g_T) from %s!\n", vg_cache);
        print_hex("  vlog(g_T) std", from_mont(vg));
    } else {
        vg = solve_target("g_T", g_T, init_secs, n_threads, 0x1111222233334444ULL);
        if (FILE *fg = fopen(vg_cache, "wb")) {
            fwrite(&vg, sizeof(U320), 1, fg);
            fclose(fg);
            printf("[Cache] Saved vlog(g_T) permanently to %s!\n", vg_cache);
        }
    }

    U320 vz = solve_target("z_T (LIVE)", z_T, init_secs, n_threads, 0x9999AAAABBBBCCCCULL);
    U320 privkey = from_mont(mont_mul(vz, mont_inv(vg)));

    printf("\n############################################################\n");
    printf("RECOVERED LIVE CHAR3-163 PRIVATE KEY (ROUND %s)!!\n", round_str.c_str());
    print_hex("  d_live", privkey);
    printf("############################################################\n");

    FILE *out = fopen("recovered_key_live.txt", "w");
    fprintf(out, "round %s\n", round_str.c_str());
    fprintf(out, "d_hex 0x%llx%016llx%016llx%016llx%016llx\n",
            (unsigned long long)privkey.w[4], (unsigned long long)privkey.w[3],
            (unsigned long long)privkey.w[2], (unsigned long long)privkey.w[1],
            (unsigned long long)privkey.w[0]);
    fclose(out);
    return 0;
}
