#pragma once

#include "int_wide.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>

namespace bn80 {

// ============================================================================
// Exact Z[zeta_12] Ring Element: c0 + c1*z + c2*z^2 + c3*z^3 (z^4 = z^2 - 1)
// ============================================================================
struct CycVal {
    i64 c[4] = {0, 0, 0, 0};

    constexpr CycVal() = default;
    constexpr CycVal(i64 a0, i64 a1, i64 a2, i64 a3) : c{a0, a1, a2, a3} {}

    bool is_zero() const { return (c[0] | c[1] | c[2] | c[3]) == 0; }
    bool operator==(const CycVal& o) const {
        return c[0]==o.c[0] && c[1]==o.c[1] && c[2]==o.c[2] && c[3]==o.c[3];
    }
    bool operator!=(const CycVal& o) const { return !(*this == o); }

    CycVal operator-() const { return CycVal(-c[0], -c[1], -c[2], -c[3]); }

    CycVal operator+(const CycVal& o) const {
        return CycVal(c[0]+o.c[0], c[1]+o.c[1], c[2]+o.c[2], c[3]+o.c[3]);
    }
    CycVal operator-(const CycVal& o) const {
        return CycVal(c[0]-o.c[0], c[1]-o.c[1], c[2]-o.c[2], c[3]-o.c[3]);
    }
    CycVal& operator+=(const CycVal& o) {
        c[0]+=o.c[0]; c[1]+=o.c[1]; c[2]+=o.c[2]; c[3]+=o.c[3];
        return *this;
    }
    CycVal& operator-=(const CycVal& o) {
        c[0]-=o.c[0]; c[1]-=o.c[1]; c[2]-=o.c[2]; c[3]-=o.c[3];
        return *this;
    }

    // Exact multiplication in Z[zeta_12] (z^4 = z^2 - 1, z^5 = z^3 - z, z^6 = -1)
    CycVal operator*(const CycVal& o) const {
        i128 t0 = static_cast<i128>(c[0]) * o.c[0];
        i128 t1 = static_cast<i128>(c[0]) * o.c[1] + static_cast<i128>(c[1]) * o.c[0];
        i128 t2 = static_cast<i128>(c[0]) * o.c[2] + static_cast<i128>(c[1]) * o.c[1] + static_cast<i128>(c[2]) * o.c[0];
        i128 t3 = static_cast<i128>(c[0]) * o.c[3] + static_cast<i128>(c[1]) * o.c[2]
                + static_cast<i128>(c[2]) * o.c[1] + static_cast<i128>(c[3]) * o.c[0];
        i128 t4 = static_cast<i128>(c[1]) * o.c[3] + static_cast<i128>(c[2]) * o.c[2] + static_cast<i128>(c[3]) * o.c[1];
        i128 t5 = static_cast<i128>(c[2]) * o.c[3] + static_cast<i128>(c[3]) * o.c[2];
        i128 t6 = static_cast<i128>(c[3]) * o.c[3];
        return CycVal(
            static_cast<i64>(t0 - t4 - t6),
            static_cast<i64>(t1 - t5),
            static_cast<i64>(t2 + t4),
            static_cast<i64>(t3 + t5)
        );
    }

    bool overflows_safe(i64 cap = (1LL << 28)) const {
        return std::abs(c[0]) > cap || std::abs(c[1]) > cap ||
               std::abs(c[2]) > cap || std::abs(c[3]) > cap;
    }

    // Power zeta_12^j (j in 0..11)
    static constexpr CycVal zeta_pow(int j) {
        j = ((j % 12) + 12) % 12;
        switch (j) {
            case 0:  return CycVal( 1,  0,  0,  0);
            case 1:  return CycVal( 0,  1,  0,  0);
            case 2:  return CycVal( 0,  0,  1,  0);
            case 3:  return CycVal( 0,  0,  0,  1);
            case 4:  return CycVal(-1,  0,  1,  0);
            case 5:  return CycVal( 0, -1,  0,  1);
            case 6:  return CycVal(-1,  0,  0,  0);
            case 7:  return CycVal( 0, -1,  0,  0);
            case 8:  return CycVal( 0,  0, -1,  0);
            case 9:  return CycVal( 0,  0,  0, -1);
            case 10: return CycVal( 1,  0, -1,  0);
            case 11: return CycVal( 0,  1,  0, -1);
            default: return CycVal( 0,  0,  0,  0);
        }
    }

    // Dual-Eisenstein minimal-L_1 norm (exact number of TG-CSR addition-only slots)
    i64 l1_norm() const {
        auto med3 = [](i64 a, i64 b, i64 d) -> i64 {
            if (a > b) std::swap(a, b);
            if (b > d) std::swap(b, d);
            if (a > b) std::swap(a, b);
            return b;
        };
        i64 t = med3(0, -c[0], c[2]);
        i64 s = med3(0, -c[1], c[3]);
        return std::abs(c[0] + t) + std::abs(c[2] - t) + std::abs(t)
             + std::abs(c[1] + s) + std::abs(c[3] - s) + std::abs(s);
    }

    // Decompose into 12 non-negative bucket multiplicities b[0..11] for zeta_12^0 .. zeta_12^11
    std::array<i64, 12> to_tgcsr_buckets() const {
        auto med3 = [](i64 a, i64 b, i64 d) -> i64 {
            if (a > b) std::swap(a, b);
            if (b > d) std::swap(b, d);
            if (a > b) std::swap(a, b);
            return b;
        };
        std::array<i64, 12> b{};
        i64 t = med3(0, -c[0], c[2]);
        i64 s = med3(0, -c[1], c[3]);
        i64 e[6] = {c[0] + t, c[1] + s, c[2] - t, c[3] - s, t, s};
        for (int i = 0; i < 6; ++i) {
            if (e[i] > 0) b[i] = e[i];
            else if (e[i] < 0) b[i + 6] = -e[i];
        }
        return b;
    }

    // Evaluate at zeta_12 = omega12 mod r (standard integer in [0, r))
    u128 eval_mod_r(u128 omega12, const Mont128& mr) const {
        auto red = [&](i64 v) -> u128 {
            if (v >= 0) return static_cast<u128>(v) % mr.m;
            u128 av = static_cast<u128>(-v) % mr.m;
            return av == 0 ? 0 : (mr.m - av);
        };
        u128 w = mr.to_mont(omega12);
        u128 acc = mr.to_mont(red(c[3]));
        acc = mr.add_raw(mr.mul_mont(acc, w), mr.to_mont(red(c[2])));
        acc = mr.add_raw(mr.mul_mont(acc, w), mr.to_mont(red(c[1])));
        acc = mr.add_raw(mr.mul_mont(acc, w), mr.to_mont(red(c[0])));
        return mr.from_mont(acc);
    }
};

// ============================================================================
// 12-Unit & 36-Unit Lookup Tables for UP-SGE & CUP-SGE
// ============================================================================
struct CycUnitTable {
    std::array<CycVal, 36> units;
    std::array<CycVal, 36> inv_units;

    CycUnitTable() {
        const CycVal one_plus_z(1, 1, 0, 0);
        const CycVal inv_one_plus_z(0, 0, 1, -1); // z^2 - z^3
        for (int j = 0; j < 12; ++j) {
            CycVal zj = CycVal::zeta_pow(j);
            CycVal zinv = CycVal::zeta_pow((12 - j) % 12);
            // 0..11: 12-unit roots of unity +-zeta_12^j
            units[j] = zj;
            inv_units[j] = zinv;
            // 12..23: zeta_12^j * (1 + zeta_12)
            units[12 + j] = zj * one_plus_z;
            inv_units[12 + j] = zinv * inv_one_plus_z;
            // 24..35: zeta_12^j * (1 + zeta_12)^{-1}
            units[24 + j] = zj * inv_one_plus_z;
            inv_units[24 + j] = zinv * one_plus_z;
        }
    }

    // Returns unit index in [0..11] if v is a 12-unit, else -1
    int find_unit12(const CycVal& v) const {
        if (v.l1_norm() != 1) return -1;
        for (int i = 0; i < 12; ++i) {
            if (units[i] == v) return i;
        }
        return -1;
    }

    // Returns unit index in [0..35] if v is a 36-unit, else -1
    int find_unit36(const CycVal& v) const {
        i64 l1 = v.l1_norm();
        if (l1 == 1) {
            for (int i = 0; i < 12; ++i) if (units[i] == v) return i;
        } else if (l1 == 2) {
            for (int i = 12; i < 36; ++i) if (units[i] == v) return i;
        }
        return -1;
    }
};

inline const CycUnitTable& cyc_units() {
    static const CycUnitTable tbl;
    return tbl;
}

} // namespace bn80
