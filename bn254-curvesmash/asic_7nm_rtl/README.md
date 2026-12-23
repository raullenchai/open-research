# BN254 7nm ASIC Verilog RTL, Verilator Testbenches & ASAP7 Synthesis Reports

Full-precision **254-bit BN254** synthesizable Verilog RTL, `Verilator` cycle-accurate C++ testbenches, golden test vectors, and `Yosys`/`ABC` **ASAP7 7nm FinFET** (`RVT TT 0.70V`) gate-level synthesis reports and placed die-shot visualizations.

## Directory Layout

- `rtl/`
  - `bn254_tgcsr_spmv_core.v`: **Core B2 (Ours)** — `II=1` multiplication-free `5x51-bit` redundant-limb $\mathbb{Z}[\omega_{12}]$ `TG-CSR` SpMV engine (`86,619` cells, `7,098.75 µm²`, `8.89 mW` in ASAP7 7nm; **`16.78×` smaller area** & **`21.76×` lower power** than `Core B1`).
  - `bn254_split_tgcsr_spmv_core.v`: **Split-TG-CSR** variant (`111,488` cells, `11.36 mW` in ASAP7 7nm).
  - `bn254_montmul_spmv_core.v`: **Core B1 (Baseline)** — `II=1` 4-stage pipelined radix-64 CIOS 256-bit Montgomery folded $\mathbb{F}_r$ SpMV engine (`1,647,518` cells, `119,105.39 µm²`, `193.40 mW` in ASAP7 7nm).
  - `bn254_gfirst_sieve_tile.v`: **Core A (Ours)** — 4-bank byte-interleaved 16 KB L1 `g`-first sieve tile with 64B wheel init, $4\times 4$ bank crossbar, $4\times 64$ conflict FIFOs, and RMW hazard bypass (`68,767` cells, `0.01156 mm²` incl. 16 KB 6T-SRAM, `16.06 mW`, **`3.95 hits/cyc`** sustained).
- `tb/` & `vectors/`: Golden 254-bit BN254 vector generator (`vectors/gen_bn254_vectors.py`) and C++ Verilator testbenches (`tb/tb_spmv.cpp`, `tb/tb_sieve.cpp` — `64/64` rows & `698/698` sieve survivors bit-exact).
- `synth/`: Logic-only sieve wrapper (`bn254_gfirst_sieve_logic_only.v`), 4 KB SRAM black-box stub (`sram_4096x8_bb.v`), and ASAP7 7nm `1x` physical LEFs (`synth/pdk/`).
- `reports/`: Exact Yosys/ABC ASAP7 7nm gate-level cell & area reports (`*_asap7_stat.txt`) and rendered 300-DPI die-shot / wafer-floorplan figures (`fig1_bn254_7nm_placed_dieshot.{png,pdf}`, `fig2_bn254_wafer_floorplan_and_bom.{png,pdf}`).
