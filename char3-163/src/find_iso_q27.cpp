#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <random>
#include <chrono>
#include "f3_12_q27.hpp"

// Arithmetic in K = F_3[x] / (I_POLY(x)) (degree 163 over F_3)
struct ElemK {
    uint8_t c[163];
    bool is_zero() const {
        for (int i = 0; i < 163; ++i) if (c[i]) return false;
        return true;
    }
    bool is_one() const {
        if (c[0] != 1) return false;
        for (int i = 1; i < 163; ++i) if (c[i]) return false;
        return true;
    }
};

static ElemK K_zero() { ElemK r{}; return r; }
static ElemK K_one()  { ElemK r{}; r.c[0] = 1; return r; }

static ElemK K_add(const ElemK &a, const ElemK &b) {
    ElemK r;
    for (int i = 0; i < 163; ++i) {
        uint8_t v = a.c[i] + b.c[i];
        r.c[i] = v >= 3 ? v - 3 : v;
    }
    return r;
}
static ElemK K_sub(const ElemK &a, const ElemK &b) {
    ElemK r;
    for (int i = 0; i < 163; ++i) {
        uint8_t v = a.c[i] + 3 - b.c[i];
        r.c[i] = v >= 3 ? v - 3 : v;
    }
    return r;
}
static ElemK K_mul(const ElemK &a, const ElemK &b) {
    uint16_t tmp[326] = {0};
    for (int i = 0; i < 163; ++i) {
        uint8_t ai = a.c[i];
        if (!ai) continue;
        if (ai == 1) {
            for (int j = 0; j < 163; ++j) tmp[i + j] += b.c[j];
        } else {
            for (int j = 0; j < 163; ++j) tmp[i + j] += 2 * b.c[j];
        }
    }
    for (int i = 324; i >= 163; --i) {
        uint8_t q = tmp[i] % 3;
        if (!q) continue;
        int sh = i - 163;
        if (q == 1) {
            for (int j = 0; j < 163; ++j) tmp[sh + j] += (3 - F312::I_POLY[j]) % 3;
        } else {
            for (int j = 0; j < 163; ++j) tmp[sh + j] += F312::I_POLY[j];
        }
    }
    ElemK r;
    for (int i = 0; i < 163; ++i) r.c[i] = tmp[i] % 3;
    return r;
}
static ElemK K_cube(const ElemK &a) {
    uint16_t tmp[489] = {0};
    for (int i = 0; i < 163; ++i) if (a.c[i]) tmp[3 * i] = a.c[i];
    for (int i = 486; i >= 163; --i) {
        uint8_t q = tmp[i] % 3;
        if (!q) continue;
        int sh = i - 163;
        if (q == 1) {
            for (int j = 0; j < 163; ++j) tmp[sh + j] += (3 - F312::I_POLY[j]) % 3;
        } else {
            for (int j = 0; j < 163; ++j) tmp[sh + j] += F312::I_POLY[j];
        }
    }
    ElemK r;
    for (int i = 0; i < 163; ++i) r.c[i] = tmp[i] % 3;
    return r;
}
static ElemK K_inv(const ElemK &a) {
    using P3 = std::vector<uint8_t>;
    auto trim = [](P3 &p) { while (!p.empty() && p.back() == 0) p.pop_back(); };
    P3 u(a.c, a.c + 163); trim(u);
    P3 v(F312::I_POLY, F312::I_POLY + 164);
    P3 g1 = {1}, g2 = {};
    while (u.size() > 1) {
        if (u.size() < v.size()) { u.swap(v); g1.swap(g2); }
        int sh = (int)u.size() - (int)v.size();
        uint8_t c = (u.back() * v.back()) % 3;
        for (size_t i = 0; i < v.size(); ++i) u[sh + i] = (u[sh + i] + 3 - (c * v[i]) % 3) % 3;
        trim(u);
        if (!g2.empty()) {
            if (g1.size() < g2.size() + sh) g1.resize(g2.size() + sh, 0);
            for (size_t i = 0; i < g2.size(); ++i) g1[sh + i] = (g1[sh + i] + 3 - (c * g2[i]) % 3) % 3;
            trim(g1);
        }
    }
    uint8_t sc = u[0];
    ElemK r = K_zero();
    for (size_t i = 0; i < g1.size() && i < 163; ++i) r.c[i] = (g1[i] * sc) % 3;
    return r;
}

using PolyK = std::vector<ElemK>;
static void trimK(PolyK &p) { while (!p.empty() && p.back().is_zero()) p.pop_back(); }

static PolyK modK(PolyK a, const PolyK &m) {
    int dm = (int)m.size() - 1;
    ElemK inv_lc = m.back().is_one() ? K_one() : K_inv(m.back());
    while ((int)a.size() - 1 >= dm) {
        ElemK q = K_mul(a.back(), inv_lc);
        int sh = (int)a.size() - 1 - dm;
        for (int i = 0; i <= dm; ++i)
            if (!m[i].is_zero()) a[sh + i] = K_sub(a[sh + i], K_mul(q, m[i]));
        trimK(a);
    }
    return a;
}
static PolyK gcdK(PolyK a, PolyK b) {
    while (!b.empty()) {
        PolyK r = modK(std::move(a), b);
        a = std::move(b); b = std::move(r);
    }
    if (!a.empty() && !a.back().is_one()) {
        ElemK inv_lc = K_inv(a.back());
        for (auto &e : a) e = K_mul(e, inv_lc);
    }
    return a;
}
static PolyK cubeK(const PolyK &p, const PolyK &m) {
    if (p.empty()) return {};
    PolyK r(3 * (p.size() - 1) + 1, K_zero());
    for (size_t i = 0; i < p.size(); ++i)
        if (!p[i].is_zero()) r[3 * i] = K_cube(p[i]);
    return modK(std::move(r), m);
}

int main() {
    F312::init();
    uint32_t sigma = 0, rho = 0;
    for (int i = 0; i < 729; ++i) {
        uint32_t e = F312::F729_ELS[i];
        if (!sigma && F312::add(F312::mul(e, e), 1u) == 0) sigma = e;
        if (!rho && F312::add(F312::sub(F312::FROB3[e], e), 1u) == 0) rho = e;
    }
    printf("[Q27] Found in F_729 subset F_{3^12}: sigma=%u (log=%u), rho=%u (log=%u)\n",
           sigma, F312::LOG_T[sigma], rho, F312::LOG_T[rho]);
    if (!sigma || !rho) { fprintf(stderr, "FATAL: sigma/rho not found\n"); return 1; }

    PolyK cur(164, K_zero());
    cur[163] = K_one();
    cur[59].c[0] = 2;
    cur[0] = K_one();

    std::mt19937_64 rng(20261220ULL);
    auto t0 = std::chrono::steady_clock::now();
    while (cur.size() > 2) {
        ElemK r = K_zero();
        for (int i = 0; i < 163; ++i) r.c[i] = rng() % 3;
        if (r.is_zero()) continue;
        PolyK p = { K_zero(), r };
        PolyK tr = p;
        for (int k = 1; k < 163; ++k) {
            p = cubeK(p, cur);
            if (tr.size() < p.size()) tr.resize(p.size(), K_zero());
            for (size_t i = 0; i < p.size(); ++i) tr[i] = K_add(tr[i], p[i]);
            trimK(tr);
        }
        bool split = false;
        for (uint8_t s = 0; s < 3; ++s) {
            PolyK ts = tr;
            if (ts.empty()) ts.push_back(K_zero());
            ts[0].c[0] = (ts[0].c[0] + s) % 3;
            trimK(ts);
            PolyK g = gcdK(cur, ts);
            if (g.size() > 1 && g.size() < cur.size()) {
                printf("  Split deg %zu -> %zu\n", cur.size() - 1, g.size() - 1);
                cur = std::move(g);
                split = true;
                break;
            }
        }
        if (!split) printf("  (retry trace)\n");
    }
    ElemK alpha = K_sub(K_zero(), cur[0]);
    auto K_pow = [](ElemK base, uint64_t e) {
        ElemK res = K_one();
        while (e) {
            if (e & 1) res = K_mul(res, base);
            base = K_mul(base, base);
            e >>= 1;
        }
        return res;
    };
    ElemK a163 = K_pow(alpha, 163);
    ElemK a59  = K_pow(alpha, 59);
    ElemK check = K_add(K_add(a163, K_add(a59, a59)), K_one());
    if (!check.is_zero()) { fprintf(stderr, "FATAL: alpha^163 + 2*alpha^59 + 1 != 0!\n"); return 1; }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("[Q27] VERIFIED exact isomorphism root alpha(x) in %.2f s!\n", dt);

    FILE *fp = fopen("table/iso_data_q27.json", "w");
    fprintf(fp, "{\n  \"sigma_f312\": %u,\n  \"rho_f312\": %u,\n  \"prim_f312\": [", sigma, rho);
    for (int i = 0; i < 13; ++i) fprintf(fp, "%d%s", F312::PRIM[i], i < 12 ? "," : "");
    fprintf(fp, "],\n  \"I_poly\": [");
    for (int i = 0; i < 164; ++i) fprintf(fp, "%d%s", F312::I_POLY[i], i < 163 ? "," : "");
    fprintf(fp, "],\n  \"alpha_of_t\": [");
    for (int i = 0; i < 163; ++i) fprintf(fp, "%d%s", alpha.c[i], i < 162 ? "," : "");
    fprintf(fp, "]\n}\n");
    fclose(fp);
    printf("Saved iso_data_q27.json!\n");
    return 0;
}
