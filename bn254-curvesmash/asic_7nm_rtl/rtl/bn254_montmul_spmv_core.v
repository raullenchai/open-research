`timescale 1ns / 1ps
/*
 * bn254_montmul_spmv_core.v
 * =========================
 * Conventional Unstructured Folded F_r SpMV Baseline at MATCHED II = 1 Throughput!
 * Because naive Galois folding turns +-1 entries into unstructured 254-bit scalars
 * w_k in F_r, sustaining II = 1 (1 nonzero entry per clock cycle to saturate HBM3e)
 * requires a fully unrolled, pipelined 4-stage radix-64 CIOS 256-bit Montgomery
 * multiplier (32 parallel 64x64 multipliers across 4 pipeline stages) + 256-bit
 * modular accumulator.
 */
module bn254_montmul_stage (
    input  wire         clk,
    input  wire         rst_n,
    input  wire         in_valid,
    input  wire         in_start,
    input  wire         in_last,
    input  wire [63:0]  a_i,
    input  wire [255:0] b_in,
    input  wire [319:0] t_in,       /* 5x64-bit partial accumulator */
    input  wire [255:0] r_mod,
    input  wire [63:0]  r_inv_neg64,

    output reg          out_valid,
    output reg          out_start,
    output reg          out_last,
    output reg  [255:0] b_out,
    output reg  [319:0] t_out
);
    /* Sub-stage A (registered): T_mac = t_in + a_i * b_in (4 x 64x64 multipliers) */
    reg         s1_valid, s1_start, s1_last;
    reg [255:0] s1_b;
    reg [320:0] s1_tmac;
    reg [63:0]  s1_m;

    wire [127:0] p0 = a_i * b_in[63:0];
    wire [127:0] p1 = a_i * b_in[127:64];
    wire [127:0] p2 = a_i * b_in[191:128];
    wire [127:0] p3 = a_i * b_in[255:192];

    wire [320:0] mac_full = {1'b0, t_in}
                          + {193'd0, p0}
                          + {129'd0, p1, 64'd0}
                          + {65'd0,  p2, 128'd0}
                          + {1'd0,   p3, 192'd0};
    wire [63:0] m_next = mac_full[63:0] * r_inv_neg64;

    /* Sub-stage B (registered): T_red = (s1_tmac + s1_m * r_mod) >> 64 (4 x 64x64 multipliers) */
    wire [127:0] q0 = s1_m * r_mod[63:0];
    wire [127:0] q1 = s1_m * r_mod[127:64];
    wire [127:0] q2 = s1_m * r_mod[191:128];
    wire [127:0] q3 = s1_m * r_mod[255:192];

    wire [321:0] red_full = {1'b0, s1_tmac}
                          + {194'd0, q0}
                          + {130'd0, q1, 64'd0}
                          + {66'd0,  q2, 128'd0}
                          + {2'd0,   q3, 192'd0};

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            s1_valid <= 1'b0; s1_start <= 1'b0; s1_last <= 1'b0;
            s1_b <= 256'd0; s1_tmac <= 321'd0; s1_m <= 64'd0;
            out_valid <= 1'b0; out_start <= 1'b0; out_last <= 1'b0;
            b_out <= 256'd0; t_out <= 320'd0;
        end else begin
            s1_valid <= in_valid;
            s1_start <= in_start;
            s1_last  <= in_last;
            s1_b     <= b_in;
            s1_tmac  <= mac_full;
            s1_m     <= m_next;

            out_valid <= s1_valid;
            out_start <= s1_start;
            out_last  <= s1_last;
            b_out     <= s1_b;
            t_out     <= red_full[321:64]; /* exact division by 2^64! */
        end
    end
endmodule


module bn254_montmul_spmv_core (
    input  wire         clk,
    input  wire         rst_n,
    input  wire         row_start,
    input  wire         entry_valid,
    input  wire         entry_last,
    input  wire [255:0] weight_mont, /* w_k * 2^256 mod r */
    input  wire [255:0] vec_data,
    output wire         in_ready,

    input  wire [255:0] r_mod,
    input  wire [63:0]  r_inv_neg64,

    output reg          row_out_valid,
    output reg  [255:0] row_out_data
);
    assign in_ready = 1'b1; /* True II = 1 fully pipelined datapath */

    /* Delay a_1, a_2, a_3 alongside the 8-cycle (4 x 2-substage) CIOS pipeline */
    reg [191:0] a_hi_d1, a_hi_d2;       /* a[255:64] delayed 2 cycles for stage 1 */
    reg [127:0] a_hi2_d3, a_hi2_d4;     /* a[255:128] delayed 4 cycles for stage 2 */
    reg [63:0]  a_hi3_d5, a_hi3_d6;     /* a[255:192] delayed 6 cycles for stage 3 */

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            a_hi_d1 <= 192'd0; a_hi_d2 <= 192'd0;
            a_hi2_d3 <= 128'd0; a_hi2_d4 <= 128'd0;
            a_hi3_d5 <= 64'd0;  a_hi3_d6 <= 64'd0;
        end else begin
            a_hi_d1  <= weight_mont[255:64];
            a_hi_d2  <= a_hi_d1;
            a_hi2_d3 <= a_hi_d2[191:64];
            a_hi2_d4 <= a_hi2_d3;
            a_hi3_d5 <= a_hi2_d4[127:64];
            a_hi3_d6 <= a_hi3_d5;
        end
    end

    wire         v0, st0, ls0, v1, st1, ls1, v2, st2, ls2, v3, st3, ls3;
    wire [255:0] b0, b1, b2, b3;
    wire [319:0] t0, t1, t2, t3;

    bn254_montmul_stage u_st0 (
        .clk(clk), .rst_n(rst_n),
        .in_valid(entry_valid), .in_start(row_start), .in_last(entry_last),
        .a_i(weight_mont[63:0]), .b_in(vec_data), .t_in(320'd0),
        .r_mod(r_mod), .r_inv_neg64(r_inv_neg64),
        .out_valid(v0), .out_start(st0), .out_last(ls0), .b_out(b0), .t_out(t0)
    );

    bn254_montmul_stage u_st1 (
        .clk(clk), .rst_n(rst_n),
        .in_valid(v0), .in_start(st0), .in_last(ls0),
        .a_i(a_hi_d2[63:0]), .b_in(b0), .t_in(t0),
        .r_mod(r_mod), .r_inv_neg64(r_inv_neg64),
        .out_valid(v1), .out_start(st1), .out_last(ls1), .b_out(b1), .t_out(t1)
    );

    bn254_montmul_stage u_st2 (
        .clk(clk), .rst_n(rst_n),
        .in_valid(v1), .in_start(st1), .in_last(ls1),
        .a_i(a_hi2_d4[63:0]), .b_in(b1), .t_in(t1),
        .r_mod(r_mod), .r_inv_neg64(r_inv_neg64),
        .out_valid(v2), .out_start(st2), .out_last(ls2), .b_out(b2), .t_out(t2)
    );

    bn254_montmul_stage u_st3 (
        .clk(clk), .rst_n(rst_n),
        .in_valid(v2), .in_start(st2), .in_last(ls2),
        .a_i(a_hi3_d6), .b_in(b2), .t_in(t2),
        .r_mod(r_mod), .r_inv_neg64(r_inv_neg64),
        .out_valid(v3), .out_start(st3), .out_last(ls3), .b_out(b3), .t_out(t3)
    );

    wire [255:0] prod_norm = ((t3[319:256] != 64'd0) || (t3[255:0] >= r_mod))
                           ? (t3[255:0] - r_mod) : t3[255:0];

    reg  [255:0] row_acc;
    wire [255:0] base_acc = st3 ? 256'd0 : row_acc;
    wire [256:0] sum_raw  = {1'b0, base_acc} + {1'b0, prod_norm};
    wire [255:0] sum_mod  = (sum_raw >= {1'b0, r_mod}) ? (sum_raw[255:0] - r_mod) : sum_raw[255:0];

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            row_acc       <= 256'd0;
            row_out_valid <= 1'b0;
            row_out_data  <= 256'd0;
        end else begin
            row_out_valid <= 1'b0;
            if (v3) begin
                row_acc <= sum_mod;
                if (ls3) begin
                    row_out_valid <= 1'b1;
                    row_out_data  <= sum_mod;
                    row_acc       <= 256'd0;
                end
            end
        end
    end
endmodule
