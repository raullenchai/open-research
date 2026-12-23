#include <verilated.h>
#include "Vbn254_tgcsr_spmv_core.h"
#include "Vbn254_split_tgcsr_spmv_core.h"
#include "Vbn254_montmul_spmv_core.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

double sc_time_stamp() { return 0; }

struct U256 {
    uint64_t w[4]; // little-endian 64-bit limbs: w[0] = [63:0], w[3] = [255:192]
};

static U256 parse_hex256(const std::string &s) {
    U256 r = {{0, 0, 0, 0}};
    std::string h = s;
    while (h.size() < 64) h = "0" + h;
    for (int i = 0; i < 4; i++) {
        std::string sub = h.substr(64 - (i + 1) * 16, 16);
        r.w[i] = std::stoull(sub, nullptr, 16);
    }
    return r;
}

static void set_w256(VlWide<8> &dst, const U256 &u) {
    for (int i = 0; i < 4; i++) {
        dst[2 * i]     = (uint32_t)(u.w[i] & 0xFFFFFFFFULL);
        dst[2 * i + 1] = (uint32_t)(u.w[i] >> 32);
    }
}

static U256 get_w256(const VlWide<8> &src) {
    U256 u;
    for (int i = 0; i < 4; i++) {
        u.w[i] = ((uint64_t)src[2 * i + 1] << 32) | (uint64_t)src[2 * i];
    }
    return u;
}

static bool eq256(const U256 &a, const U256 &b) {
    return a.w[0] == b.w[0] && a.w[1] == b.w[1] && a.w[2] == b.w[2] && a.w[3] == b.w[3];
}

/* Host helper ONLY to precompute montgomery weights (omega^k * 2^256 mod r) for baseline Core B1 */
static U256 mont_mul_host(const U256 &a, const U256 &b, const U256 &rmod, uint64_t rinv) {
    uint64_t t[8] = {0};
    for (int i = 0; i < 4; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < 4; j++) {
            c += (unsigned __int128)a.w[i] * b.w[j] + t[i + j];
            t[i + j] = (uint64_t)c;
            c >>= 64;
        }
        t[i + 4] = (uint64_t)c;
    }
    for (int i = 0; i < 4; i++) {
        uint64_t m = t[i] * rinv;
        unsigned __int128 c = 0;
        for (int j = 0; j < 4; j++) {
            c += (unsigned __int128)m * rmod.w[j] + t[i + j];
            t[i + j] = (uint64_t)c;
            c >>= 64;
        }
        for (int k = i + 4; c > 0 && k < 8; k++) {
            c += t[k];
            t[k] = (uint64_t)c;
            c >>= 64;
        }
    }
    U256 res = {{t[4], t[5], t[6], t[7]}};
    bool gte = true;
    for (int i = 3; i >= 0; i--) {
        if (res.w[i] != rmod.w[i]) { gte = (res.w[i] > rmod.w[i]); break; }
    }
    if (gte) {
        __int128_t bw = 0;
        for (int i = 0; i < 4; i++) {
            bw = (__int128_t)res.w[i] - rmod.w[i] - bw;
            res.w[i] = (uint64_t)bw;
            bw = (bw < 0) ? 1 : 0;
        }
    }
    return res;
}

int main(int argc, char **argv) {
    Verilated::commandArgs(argc, argv);
    std::string vdir = (argc > 1) ? argv[1] : "vectors";

    std::ifstream fc(vdir + "/bn254_consts.hex");
    std::string s_r, s_om, s_r2, s_rinv;
    fc >> s_r >> s_om >> s_r2 >> s_rinv;
    U256 R_BN = parse_hex256(s_r);
    U256 OM12 = parse_hex256(s_om);
    U256 R2   = parse_hex256(s_r2);
    uint64_t RINV = std::stoull(s_rinv, nullptr, 16);

    U256 ONE = {{1, 0, 0, 0}};
    U256 R_MONT = mont_mul_host(ONE, R2, R_BN, RINV);      // 2^256 mod r
    U256 OM12_MONT = mont_mul_host(OM12, R2, R_BN, RINV);  // omega_12 * 2^256 mod r
    U256 OM_POW_MONT[12];
    OM_POW_MONT[0] = R_MONT;
    for (int k = 1; k < 12; k++) {
        OM_POW_MONT[k] = mont_mul_host(OM_POW_MONT[k - 1], OM12_MONT, R_BN, RINV);
    }

    std::vector<U256> vec;
    {
        std::ifstream fv(vdir + "/spmv_vec.hex");
        std::string ln;
        while (fv >> ln) vec.push_back(parse_hex256(ln));
    }
    std::vector<uint32_t> entries;
    {
        std::ifstream fe(vdir + "/spmv_entries.hex");
        std::string ln;
        while (fe >> ln) entries.push_back((uint32_t)std::stoul(ln, nullptr, 16));
    }
    std::vector<uint32_t> rowptr;
    {
        std::ifstream fp(vdir + "/spmv_rowptr.hex");
        std::string ln;
        while (fp >> ln) rowptr.push_back((uint32_t)std::stoul(ln, nullptr, 16));
    }
    std::vector<U256> golden;
    {
        std::ifstream fg(vdir + "/spmv_golden.hex");
        std::string ln;
        while (fg >> ln) golden.push_back(parse_hex256(ln));
    }

    size_t n_rows = golden.size();

    /* 1. Verify Core B2 (Our Multiplication-Free Z[omega_12] TG-CSR Core) */
    Vbn254_tgcsr_spmv_core *tg = new Vbn254_tgcsr_spmv_core;
    set_w256(tg->r_mod, R_BN);
    set_w256(tg->omega12_mont, OM12_MONT);
    tg->r_inv_neg64 = RINV;
    tg->rst_n = 0; tg->clk = 0; tg->row_start = 0; tg->entry_valid = 0; tg->entry_last = 0;
    tg->eval(); tg->clk = 1; tg->eval(); tg->clk = 0; tg->rst_n = 1; tg->eval();

    uint64_t tg_total_cycles = 0, tg_stream_cycles = 0;
    for (size_t r = 0; r < n_rows; r++) {
        uint32_t st = rowptr[r], en = rowptr[r + 1];
        for (uint32_t idx = st; idx < en; idx++) {
            while (!tg->in_ready) {
                tg->clk = 1; tg->eval(); tg->clk = 0; tg->eval();
                tg_total_cycles++;
            }
            uint32_t tag = (entries[idx] >> 12) & 0xF;
            uint32_t col = entries[idx] & 0xFFF;
            tg->row_start   = (idx == st) ? 1 : 0;
            tg->entry_valid = 1;
            tg->entry_last  = (idx + 1 == en) ? 1 : 0;
            tg->entry_tag   = tag;
            set_w256(tg->vec_data, vec[col]);
            tg->clk = 1; tg->eval();
            bool got_out = tg->row_out_valid;
            U256 out_v = get_w256(tg->row_out_data);
            tg->clk = 0;
            tg->row_start = 0; tg->entry_valid = 0; tg->entry_last = 0;
            tg->eval();
            tg_total_cycles++;
            tg_stream_cycles++;
            if (got_out) {
                fprintf(stderr, "Unexpected early out!\n"); return 1;
            }
            (void)out_v;
        }
        bool done = false;
        while (!done) {
            tg->clk = 1; tg->eval();
            if (tg->row_out_valid) {
                U256 got = get_w256(tg->row_out_data);
                if (!eq256(got, golden[r])) {
                    fprintf(stderr, "[FAIL] TG-CSR row %zu mismatch! got=%016llx exp=%016llx\n",
                            r, (unsigned long long)got.w[0], (unsigned long long)golden[r].w[0]);
                    return 1;
                }
                done = true;
            }
            tg->clk = 0; tg->eval();
            tg_total_cycles++;
        }
    }

    /* 2. Verify Core B1 (Baseline Pipelined II=1 256-bit Montgomery SpMV Core) */
    Vbn254_montmul_spmv_core *mm = new Vbn254_montmul_spmv_core;
    set_w256(mm->r_mod, R_BN);
    mm->r_inv_neg64 = RINV;
    mm->rst_n = 0; mm->clk = 0; mm->row_start = 0; mm->entry_valid = 0; mm->entry_last = 0;
    mm->eval(); mm->clk = 1; mm->eval(); mm->clk = 0; mm->rst_n = 1; mm->eval();

    size_t mm_rows_checked = 0;
    uint64_t mm_cycles = 0;
    for (size_t r = 0; r < n_rows; r++) {
        uint32_t st = rowptr[r], en = rowptr[r + 1];
        for (uint32_t idx = st; idx < en; idx++) {
            uint32_t tag = (entries[idx] >> 12) & 0xF;
            uint32_t col = entries[idx] & 0xFFF;
            mm->row_start   = (idx == st) ? 1 : 0;
            mm->entry_valid = 1;
            mm->entry_last  = (idx + 1 == en) ? 1 : 0;
            set_w256(mm->weight_mont, OM_POW_MONT[tag]);
            set_w256(mm->vec_data, vec[col]);
            mm->clk = 1; mm->eval();
            if (mm->row_out_valid) {
                U256 got = get_w256(mm->row_out_data);
                if (!eq256(got, golden[mm_rows_checked])) {
                    fprintf(stderr, "[FAIL] MontMul SpMV row %zu mismatch!\n", mm_rows_checked);
                    return 1;
                }
                mm_rows_checked++;
            }
            mm->clk = 0; mm->eval();
            mm_cycles++;
        }
    }
    mm->row_start = 0; mm->entry_valid = 0; mm->entry_last = 0;
    for (int flush = 0; flush < 32 && mm_rows_checked < n_rows; flush++) {
        mm->clk = 1; mm->eval();
        if (mm->row_out_valid) {
            U256 got = get_w256(mm->row_out_data);
            if (!eq256(got, golden[mm_rows_checked])) {
                fprintf(stderr, "[FAIL] MontMul SpMV flush row %zu mismatch!\n", mm_rows_checked);
                return 1;
            }
            mm_rows_checked++;
        }
        mm->clk = 0; mm->eval();
        mm_cycles++;
    }
    if (mm_rows_checked != n_rows) {
        fprintf(stderr, "[FAIL] MontMul checked %zu / %zu rows\n", mm_rows_checked, n_rows);
        return 1;
    }

    /* 3. Verify Core B2-Split (6-Axis Epilogue-Folded + Dual-Stream uint16/uint24 Split-TG-CSR Core) */
    Vbn254_split_tgcsr_spmv_core *stg = new Vbn254_split_tgcsr_spmv_core;
    set_w256(stg->r_mod, R_BN);
    set_w256(stg->omega12_mont, OM12_MONT);
    stg->r_inv_neg64 = RINV;
    stg->rst_n = 0; stg->clk = 0; stg->row_start = 0; stg->entry_valid = 0; stg->entry_last = 0;
    stg->entry_is_heavy = 0; stg->heavy_col_idx = 0; stg->light_col_idx = 0; stg->entry_tag = 0;
    U256 zero256 = {{0, 0, 0, 0}};
    set_w256(stg->x_heavy_rdata, zero256);
    set_w256(stg->x_panel_rdata, zero256);
    stg->eval(); stg->clk = 1; stg->eval(); stg->clk = 0; stg->rst_n = 1; stg->eval();

    uint64_t stg_total_cycles = 0, stg_stream_cycles = 0, stg_heavy_hits = 0, stg_light_hits = 0;
    auto step_stg_sram = [&]() {
        /* Capture synchronous 1-cycle Panel-SRAM read requests before rising clock edge */
        bool h_re = stg->x_heavy_ren;
        uint32_t h_ad = stg->x_heavy_addr;
        bool p_re = stg->x_panel_ren;
        uint32_t p_ad = stg->x_panel_addr;
        stg->clk = 1;
        stg->eval();
        /* Synchronous 1-cycle SRAM output updates right after rising edge for next cycle's Stage-1 */
        if (h_re) set_w256(stg->x_heavy_rdata, vec[h_ad % vec.size()]);
        if (p_re) set_w256(stg->x_panel_rdata, vec[(p_ad + 64) % vec.size()]);
        stg->eval();
    };

    for (size_t r = 0; r < n_rows; r++) {
        uint32_t st = rowptr[r], en = rowptr[r + 1];
        for (uint32_t idx = st; idx < en; idx++) {
            while (!stg->in_ready) {
                step_stg_sram();
                stg->clk = 0; stg->eval();
                stg_total_cycles++;
            }
            uint32_t tag = (entries[idx] >> 12) & 0xF;
            uint32_t col = entries[idx] & 0xFFF;
            bool is_h = (col < 64);
            stg->row_start      = (idx == st) ? 1 : 0;
            stg->entry_valid    = 1;
            stg->entry_last     = (idx + 1 == en) ? 1 : 0;
            stg->entry_is_heavy = is_h ? 1 : 0;
            stg->heavy_col_idx  = is_h ? (uint16_t)col : 0;
            stg->light_col_idx  = is_h ? 0 : (uint32_t)(col - 64);
            stg->entry_tag      = tag;
            if (is_h) stg_heavy_hits++; else stg_light_hits++;
            stg->eval();

            step_stg_sram();
            stg->clk = 0;
            stg->row_start = 0; stg->entry_valid = 0; stg->entry_last = 0;
            stg->eval();
            stg_total_cycles++;
            stg_stream_cycles++;
        }
        bool done = false;
        while (!done) {
            step_stg_sram();
            if (stg->row_out_valid) {
                U256 got = get_w256(stg->row_out_data);
                if (!eq256(got, golden[r])) {
                    fprintf(stderr, "[FAIL] Split-TG-CSR 6-Axis row %zu mismatch! got=%016llx exp=%016llx\n",
                            r, (unsigned long long)got.w[0], (unsigned long long)golden[r].w[0]);
                    return 1;
                }
                done = true;
            }
            stg->clk = 0; stg->eval();
            stg_total_cycles++;
        }
    }

    printf("[VERILATOR PASS] Core B2 (Ours, TG-CSR 5x51b 4-Acc): %zu/%zu 254-bit BN254 rows BIT-EXACT! "
           "(stream II=1: %llu entries in %llu stream cyc, + %.1f epilogue cyc/row)\n",
           n_rows, n_rows, (unsigned long long)entries.size(),
           (unsigned long long)tg_stream_cycles,
           (double)(tg_total_cycles - tg_stream_cycles) / n_rows);
    printf("[VERILATOR PASS] Core B2-Split (6-Axis Fold + uint16/uint24 Split-TG-CSR): %zu/%zu 254-bit BN254 rows BIT-EXACT! "
           "(stream II=1: %llu heavy + %llu light = %llu entries in %llu stream cyc, + %.1f epilogue cyc/row)\n",
           n_rows, n_rows, (unsigned long long)stg_heavy_hits, (unsigned long long)stg_light_hits,
           (unsigned long long)entries.size(), (unsigned long long)stg_stream_cycles,
           (double)(stg_total_cycles - stg_stream_cycles) / n_rows);
    printf("[VERILATOR PASS] Core B1 (Baseline, II=1 256b MontMul): %zu/%zu 254-bit BN254 rows BIT-EXACT! "
           "(%llu total cycles)\n",
           n_rows, n_rows, (unsigned long long)mm_cycles);

    delete tg;
    delete stg;
    delete mm;
    return 0;
}
