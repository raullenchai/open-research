#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <array>

// ============================================================================
// Blazing-Fast F_{3^12} Engine + Champion Q27 (q0 = 27, k = 4) Representation:
//   h1(Y) = Y^6 + 2*Y^5 + 2*Y^4 = Y^4 * (Y^2 + 2Y + 2)  in F_3[Y] (log h1(x) === 0 mod n!)
//   h0(Y) = Y + 2                                       in F_3[Y]
//   I(x)  = h1(x^27)*x - h0(x^27) = x^163 + 2*x^136 + 2*x^109 + 2*x^27 + 1 (IRREDUCIBLE pentanomial!)
//   Because k = 4 (F_{27^4} = F_{3^12}), Bluher |B_4| = 27 => 100% deg-2 elimination (0 bad quadratics!)
// ============================================================================
namespace F312 {

static constexpr uint32_t Q = 531441;       // 3^12
static constexpr uint32_t QM1 = 531440;     // 3^12 - 1
static constexpr int N_ORBS_EXPECTED = 44336;

static uint16_t ADD6[729][729];
static uint16_t SUB6[729][729];
static uint32_t EXP_T[2 * QM1];
static uint32_t LOG_T[Q];
static uint32_t FROB3[Q];
static uint32_t FROB9[Q];
static uint32_t FROB27[Q];
static uint32_t FROB81[Q];
static uint32_t FROB729[Q];
static uint32_t FROB_TAU[Q];     // a -> a^{3^7} = a^{3^163}
static uint32_t FROB_INV27[Q];   // a -> a^{3^9} (27 * 3^9 = 3^12 === 1!)

static uint32_t F27_ELS[27];
static uint32_t F729_ELS[729];
static uint8_t  IS_F27[Q];
static uint8_t  IS_F729[Q];
static uint8_t  F27_IDX[Q];      // 0..26 if in F_27, else 255

static int32_t  ORB_ID[Q];
static uint8_t  ORB_POW[Q];
static uint32_t ORB_REP[N_ORBS_EXPECTED];
static int      N_ORBS = 0;

static uint8_t PRIM[13];

// Champion Q27 pentanomial: I(x) = x^163 + 2x^136 + 2x^109 + 2x^27 + 1
static constexpr uint8_t H0_F3[2] = {2, 1};
static constexpr uint8_t H1_F3[7] = {0, 0, 0, 0, 2, 2, 1};
static uint8_t I_POLY[164];

// F_27 4D basis of F_{3^12}: {1, z, z^2, z^3}
static uint8_t COORD27[Q][4];
static uint8_t F27_ADD[27][27];
static uint8_t F27_SUB[27][27];
static uint8_t F27_MUL[27][27];
static uint8_t F27_INV[27];
static uint32_t F27_BASIS[4];

static inline uint32_t add(uint32_t a, uint32_t b) {
    uint32_t ah = a / 729, al = a - ah * 729;
    uint32_t bh = b / 729, bl = b - bh * 729;
    return (uint32_t)ADD6[ah][bh] * 729u + (uint32_t)ADD6[al][bl];
}
static inline uint32_t sub(uint32_t a, uint32_t b) {
    uint32_t ah = a / 729, al = a - ah * 729;
    uint32_t bh = b / 729, bl = b - bh * 729;
    return (uint32_t)SUB6[ah][bh] * 729u + (uint32_t)SUB6[al][bl];
}
static inline uint32_t neg(uint32_t a) {
    uint32_t ah = a / 729, al = a - ah * 729;
    return (uint32_t)SUB6[0][ah] * 729u + (uint32_t)SUB6[0][al];
}
static inline uint32_t mul(uint32_t a, uint32_t b) {
    return (a == 0 || b == 0) ? 0u : EXP_T[LOG_T[a] + LOG_T[b]];
}
static inline uint32_t inv(uint32_t a) {
    return EXP_T[QM1 - LOG_T[a]];
}
static inline uint32_t divf(uint32_t a, uint32_t b) {
    return (a == 0) ? 0u : EXP_T[LOG_T[a] + QM1 - LOG_T[b]];
}
static inline uint32_t sqr(uint32_t a) {
    return (a == 0) ? 0u : EXP_T[2u * LOG_T[a]];
}
static inline uint32_t fpow(uint32_t a, uint64_t e) {
    if (a == 0) return (e == 0) ? 1u : 0u;
    return EXP_T[((uint64_t)LOG_T[a] * (e % QM1)) % QM1];
}

static bool init() {
    static bool done = false;
    if (done) return true;

    for (int a = 0; a < 729; ++a) {
        int ta[6], tmp = a;
        for (int i = 0; i < 6; ++i) { ta[i] = tmp % 3; tmp /= 3; }
        for (int b = 0; b < 729; ++b) {
            int tb = b, s = 0, d = 0, p3 = 1;
            for (int i = 0; i < 6; ++i) {
                int bi = tb % 3; tb /= 3;
                s += ((ta[i] + bi) % 3) * p3;
                d += ((ta[i] - bi + 3) % 3) * p3;
                p3 *= 3;
            }
            ADD6[a][b] = (uint16_t)s;
            SUB6[a][b] = (uint16_t)d;
        }
    }

    bool found_prim = false;
    for (int k = 2; k <= 6 && !found_prim; ++k) {
        for (int ck = 0; ck < 3 && !found_prim; ++ck) {
            for (int c1 = 0; c1 < 3 && !found_prim; ++c1) {
                for (int c0 = 1; c0 < 3 && !found_prim; ++c0) {
                    if (ck == 0 && c1 == 0) continue;
                    uint8_t rk = (3 - ck) % 3, r1 = (3 - c1) % 3, r0 = (3 - c0) % 3;
                    uint8_t t[12] = {1,0,0,0,0,0,0,0,0,0,0,0};
                    bool ok = true;
                    uint32_t step = 0;
                    for (uint32_t i = 0; i < QM1; ++i) {
                        uint32_t val = 0, p3 = 1;
                        for (int j = 0; j < 12; ++j) { val += t[j] * p3; p3 *= 3; }
                        if (i > 0 && val == 1) { ok = false; break; }
                        EXP_T[i] = val;
                        EXP_T[i + QM1] = val;
                        LOG_T[val] = i;
                        uint8_t top = t[11];
                        for (int j = 11; j >= 1; --j) t[j] = t[j - 1];
                        t[0] = 0;
                        if (top) {
                            t[0] = (t[0] + top * r0) % 3;
                            t[1] = (t[1] + top * r1) % 3;
                            t[k] = (t[k] + top * rk) % 3;
                        }
                        step = i + 1;
                    }
                    if (ok && step == QM1) {
                        uint32_t val = 0, p3 = 1;
                        for (int j = 0; j < 12; ++j) { val += t[j] * p3; p3 *= 3; }
                        if (val == 1) {
                            found_prim = true;
                            for (int j = 0; j < 13; ++j) PRIM[j] = 0;
                            PRIM[12] = 1; PRIM[k] = ck; PRIM[1] = c1; PRIM[0] = c0;
                        }
                    }
                }
            }
        }
    }
    if (!found_prim) { fprintf(stderr, "FATAL: no primitive deg-12 poly found\n"); std::exit(1); }
    LOG_T[0] = 0xFFFFFFFFu;

    FROB3[0] = FROB9[0] = FROB27[0] = FROB81[0] = FROB729[0] = FROB_TAU[0] = FROB_INV27[0] = 0;
    for (uint32_t i = 0; i < QM1; ++i) {
        uint32_t a = EXP_T[i];
        FROB3[a]      = EXP_T[((uint64_t)i * 3ULL) % QM1];
        FROB9[a]      = EXP_T[((uint64_t)i * 9ULL) % QM1];
        FROB27[a]     = EXP_T[((uint64_t)i * 27ULL) % QM1];
        FROB81[a]     = EXP_T[((uint64_t)i * 81ULL) % QM1];
        FROB729[a]    = EXP_T[((uint64_t)i * 729ULL) % QM1];
        FROB_TAU[a]   = EXP_T[((uint64_t)i * 2187ULL) % QM1];  // 3^7 = 3^{163 mod 12}
        FROB_INV27[a] = EXP_T[((uint64_t)i * 19683ULL) % QM1]; // 3^9 = 19683 (27 * 3^9 = 3^12 === 1!)
    }

    std::fill(IS_F27, IS_F27 + Q, 0);
    std::fill(IS_F729, IS_F729 + Q, 0);
    std::fill(F27_IDX, F27_IDX + Q, 255);
    F27_ELS[0] = 0; IS_F27[0] = 1; F27_IDX[0] = 0;
    for (int i = 0; i < 26; ++i) {
        uint32_t e = EXP_T[i * (QM1 / 26)];
        F27_ELS[i + 1] = e;
        IS_F27[e] = 1;
        F27_IDX[e] = (uint8_t)(i + 1);
    }
    F729_ELS[0] = 0; IS_F729[0] = 1;
    for (int i = 0; i < 728; ++i) {
        uint32_t e = EXP_T[i * (QM1 / 728)];
        F729_ELS[i + 1] = e;
        IS_F729[e] = 1;
    }

    for (int i = 0; i < 27; ++i) {
        for (int j = 0; j < 27; ++j) {
            F27_ADD[i][j] = F27_IDX[add(F27_ELS[i], F27_ELS[j])];
            F27_SUB[i][j] = F27_IDX[sub(F27_ELS[i], F27_ELS[j])];
            F27_MUL[i][j] = F27_IDX[mul(F27_ELS[i], F27_ELS[j])];
        }
    }
    F27_INV[0] = 0;
    for (int i = 1; i < 27; ++i) F27_INV[i] = F27_IDX[inv(F27_ELS[i])];

    F27_BASIS[0] = 1;
    F27_BASIS[1] = EXP_T[1];
    F27_BASIS[2] = EXP_T[2];
    F27_BASIS[3] = EXP_T[3];
    for (int c0 = 0; c0 < 27; ++c0) {
        uint32_t v0 = F27_ELS[c0];
        for (int c1 = 0; c1 < 27; ++c1) {
            uint32_t v1 = add(v0, mul(F27_ELS[c1], F27_BASIS[1]));
            for (int c2 = 0; c2 < 27; ++c2) {
                uint32_t v2 = add(v1, mul(F27_ELS[c2], F27_BASIS[2]));
                for (int c3 = 0; c3 < 27; ++c3) {
                    uint32_t a = add(v2, mul(F27_ELS[c3], F27_BASIS[3]));
                    COORD27[a][0] = (uint8_t)c0;
                    COORD27[a][1] = (uint8_t)c1;
                    COORD27[a][2] = (uint8_t)c2;
                    COORD27[a][3] = (uint8_t)c3;
                }
            }
        }
    }

    // 12-fold Galois orbits under tau (a -> a^{3^7})
    std::fill(ORB_ID, ORB_ID + Q, -2);
    N_ORBS = 0;
    for (uint32_t a = 0; a < Q; ++a) {
        if (ORB_ID[a] != -2) continue;
        if (FROB81[a] == a || FROB27[a] == a) {
            ORB_ID[a] = -1;
            ORB_POW[a] = 0;
            continue;
        }
        int id = N_ORBS++;
        ORB_REP[id] = a;
        uint32_t cur = a;
        for (int k = 0; k < 12; ++k) {
            if (ORB_ID[cur] != -2) break;
            ORB_ID[cur] = id;
            ORB_POW[cur] = (uint8_t)(k % 6);
            cur = FROB_TAU[cur];
        }
    }
    if (N_ORBS != N_ORBS_EXPECTED) {
        fprintf(stderr, "FATAL: N_ORBS = %d != %d\n", N_ORBS, N_ORBS_EXPECTED);
        std::exit(1);
    }

    // Pentanomial I(x) = h1(x^27)*x - h0(x^27) = x^163 + 2x^136 + 2x^109 + 2x^27 + 1
    for (int i = 0; i <= 163; ++i) I_POLY[i] = 0;
    I_POLY[163] = 1;
    I_POLY[136] = 2;
    I_POLY[109] = 2;
    I_POLY[27]  = 2;
    I_POLY[0]   = 1;

    done = true;
    return true;
}

} // namespace F312
