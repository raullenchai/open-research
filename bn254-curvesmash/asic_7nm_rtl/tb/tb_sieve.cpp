#include <verilated.h>
#include "Vbn254_gfirst_sieve_tile.h"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    Verilated::commandArgs(argc, argv);
    std::string vdir = (argc > 1) ? argv[1] : "vectors";

    std::vector<uint8_t> wheel64;
    {
        std::ifstream fw(vdir + "/sieve_wheel64.hex");
        std::string ln;
        while (fw >> ln) wheel64.push_back((uint8_t)std::stoul(ln, nullptr, 16));
    }
    std::vector<uint32_t> hits;
    {
        std::ifstream fh(vdir + "/sieve_hits.hex");
        std::string ln;
        while (fh >> ln) hits.push_back((uint32_t)std::stoul(ln, nullptr, 16));
    }
    std::vector<uint32_t> golden_surv;
    {
        std::ifstream fs(vdir + "/sieve_survivors_golden.hex");
        std::string ln;
        while (fs >> ln) golden_surv.push_back((uint32_t)std::stoul(ln, nullptr, 16));
    }

    Vbn254_gfirst_sieve_tile *dut = new Vbn254_gfirst_sieve_tile;
    dut->rst_n = 0; dut->clk = 0; dut->wheel_we = 0; dut->start_init = 0;
    dut->hits_done = 0; dut->thresh = 115; dut->hit_valid = 0;
    dut->eval(); dut->clk = 1; dut->eval(); dut->clk = 0; dut->rst_n = 1; dut->eval();

    /* Load 64-byte periodic small-prime wheel */
    for (int i = 0; i < 64; i++) {
        dut->wheel_we = 1;
        dut->wheel_addr = i;
        dut->wheel_wdata = wheel64[i];
        dut->clk = 1; dut->eval(); dut->clk = 0; dut->eval();
    }
    dut->wheel_we = 0;

    /* Trigger Phase 1 (Wheel Init: 4 bytes/cycle -> 4,096 cycles for 16 KB) */
    dut->start_init = 1;
    dut->clk = 1; dut->eval(); dut->clk = 0; dut->start_init = 0; dut->eval();

    /* Wait until hit_ready asserts (entering Phase 2 Scatter) */
    uint64_t init_cycles = 0;
    while (!dut->hit_ready) {
        dut->clk = 1; dut->eval(); dut->clk = 0; dut->eval();
        init_cycles++;
    }

    /* Stream all 16,384 hits up to 4 hits/cycle */
    size_t idx = 0;
    uint64_t scatter_cycles = 0;
    std::vector<uint32_t> got_surv;

    while (idx < hits.size()) {
        if (dut->hit_ready) {
            uint8_t vm = 0;
            uint32_t h[4] = {0, 0, 0, 0};
            for (int lane = 0; lane < 4 && idx < hits.size(); lane++, idx++) {
                vm |= (1 << lane);
                h[lane] = hits[idx] & 0x3FFFFFU;
            }
            dut->hit_valid = vm;
            dut->hit_0 = h[0]; dut->hit_1 = h[1]; dut->hit_2 = h[2]; dut->hit_3 = h[3];
            dut->hits_done = (idx == hits.size()) ? 1 : 0;
        } else {
            dut->hit_valid = 0;
        }
        dut->clk = 1; dut->eval();
        if (dut->surv_valid) got_surv.push_back(dut->surv_addr);
        dut->clk = 0; dut->eval();
        scatter_cycles++;
    }

    dut->hit_valid = 0;
    dut->hits_done = 1;

    uint64_t scan_cycles = 0;
    while (!dut->tile_done) {
        dut->clk = 1; dut->eval();
        if (dut->surv_valid) got_surv.push_back(dut->surv_addr);
        bool done = dut->tile_done;
        dut->clk = 0; dut->eval();
        scan_cycles++;
        if (done) break;
        if (scan_cycles > 50000) {
            fprintf(stderr, "[FAIL] Sieve tile timeout! got %zu survivors\n", got_surv.size());
            return 1;
        }
    }

    if (got_surv.size() != golden_surv.size()) {
        fprintf(stderr, "[FAIL] Survivor count mismatch! got=%zu expected=%zu\n",
                got_surv.size(), golden_surv.size());
        return 1;
    }
    for (size_t i = 0; i < golden_surv.size(); i++) {
        if (got_surv[i] != golden_surv[i]) {
            fprintf(stderr, "[FAIL] Survivor[%zu] mismatch: got=0x%04x expected=0x%04x\n",
                    i, got_surv[i], golden_surv[i]);
            return 1;
        }
    }

    printf("[VERILATOR PASS] Core A (BN254 4-Bank g-First Sieve Tile): %zu/%zu survivors BIT-EXACT!\n"
           "                 Init=%llu cyc (4.00 B/cyc) | Scatter=%llu cyc for %zu hits (%.2f hits/cyc sustained!) | Drain+Scan=%llu cyc\n",
           got_surv.size(), golden_surv.size(),
           (unsigned long long)init_cycles,
           (unsigned long long)scatter_cycles, hits.size(),
           (double)hits.size() / (double)scatter_cycles,
           (unsigned long long)scan_cycles);

    delete dut;
    return 0;
}
