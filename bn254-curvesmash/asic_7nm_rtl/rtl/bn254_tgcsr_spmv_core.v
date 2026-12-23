`timescale 1ns / 1ps
/*
 * bn254_tgcsr_spmv_core.v
 * =======================
 * Multiplication-Free Z[omega_12] Tag-Grouped CSR (TG-CSR) SpMV Core for BN254.
 * - Inner Loop (II = 1, 1 nonzero entry per clock cycle):
 *     Zero multipliers, zero 254-bit carry chains! Slices 254-bit `vec_data` into
 *     5x51-bit redundant limbs (zero logic gates) and updates four 5x64-bit signed
 *     accumulators (A0, A1, A2, A3) according to Phi_12(w) = w^4 - w^2 + 1 = 0.
 * - Row-End Epilogue (shared once per row):
 *     Exact 15-cycle multiplier-free shift-subtract mod-r reduction + 1-DSP iterative
 *     radix-64 CIOS Montgomery Horner collapse A0 + w*(A1 + w*(A2 + w*A3)) mod r.
 */
module bn254_tgcsr_spmv_core (
    input  wire         clk,
    input  wire         rst_n,
    input  wire         row_start,
    input  wire         entry_valid,
    input  wire         entry_last,
    input  wire [3:0]   entry_tag,
    input  wire [255:0] vec_data,
    output wire         in_ready,

    input  wire [255:0] r_mod,
    input  wire [255:0] omega12_mont, /* OMEGA12 * 2^256 mod r */
    input  wire [63:0]  r_inv_neg64,  /* -r^{-1} mod 2^64 */

    output reg          row_out_valid,
    output reg  [255:0] row_out_data
);

    localparam ST_STREAM  = 3'd0;
    localparam ST_CARRY   = 3'd1;
    localparam ST_MODSHIFT= 3'd2;
    localparam ST_ADD_ACC = 3'd3;
    localparam ST_MONT    = 3'd4;

    reg [2:0] state;
    assign in_ready = (state == ST_STREAM);

    /* Four 5x64-bit signed redundant-limb accumulators A[0..3][0..4] */
    reg signed [63:0] acc [0:3][0:4];

    /* Zero-gate 5x51-bit limb slicing of 254-bit F_r input */
    wire signed [63:0] v_limb [0:4];
    assign v_limb[0] = {13'd0, vec_data[50:0]};
    assign v_limb[1] = {13'd0, vec_data[101:51]};
    assign v_limb[2] = {13'd0, vec_data[152:102]};
    assign v_limb[3] = {13'd0, vec_data[203:153]};
    assign v_limb[4] = {14'd0, vec_data[253:204]};

    /* Decode tag in 0..11 into per-basis action: 2'b00 = 0, 2'b01 = +v, 2'b10 = -v */
    reg [1:0] act0, act1, act2, act3;
    always @(*) begin
        act0 = 2'b00; act1 = 2'b00; act2 = 2'b00; act3 = 2'b00;
        case (entry_tag)
            4'd0:  begin act0 = 2'b01; end
            4'd1:  begin act1 = 2'b01; end
            4'd2:  begin act2 = 2'b01; end
            4'd3:  begin act3 = 2'b01; end
            4'd4:  begin act2 = 2'b01; act0 = 2'b10; end /*  w^2 - 1 */
            4'd5:  begin act3 = 2'b01; act1 = 2'b10; end /*  w^3 - w */
            4'd6:  begin act0 = 2'b10; end
            4'd7:  begin act1 = 2'b10; end
            4'd8:  begin act2 = 2'b10; end
            4'd9:  begin act3 = 2'b10; end
            4'd10: begin act2 = 2'b10; act0 = 2'b01; end /* -w^2 + 1 */
            4'd11: begin act3 = 2'b10; act1 = 2'b01; end /* -w^3 + w */
            default: ;
        endcase
    end

    /* Epilogue registers (Horner index idx = 3 down to 0) */
    reg [1:0]   h_idx;
    reg         cur_neg;
    reg [267:0] cur_mag;
    reg [255:0] cur_rem;
    reg [13:0]  cur_lsb;
    reg [3:0]   sh_cnt;
    reg [255:0] horner_acc;

    /* Compact 1-multiplier iterative radix-64 CIOS Montgomery multiplier state:
     * Computes T = horner_acc * omega12_mont * 2^{-256} mod r_mod in 4 outer rounds (i=0..3),
     * each having 4 MAC steps (j=0..3) + 1 m-latch + 4 REDC steps (j=0..3) = 9 substeps x 4 = 36 cycles! */
    reg [1:0]   m_i;
    reg [3:0]   m_sub;
    reg [63:0]  t_buf [0:5];
    reg [63:0]  m_factor;
    reg [64:0]  m_carry;

    /* Single shared 64x64 -> 128 unsigned multiplier for the row-end epilogue */
    reg  [63:0] mul_a, mul_b;
    wire [127:0] mul_p = mul_a * mul_b;

    wire [63:0] h_limb [0:3];
    assign h_limb[0] = horner_acc[63:0];
    assign h_limb[1] = horner_acc[127:64];
    assign h_limb[2] = horner_acc[191:128];
    assign h_limb[3] = horner_acc[255:192];

    wire [63:0] om_limb [0:3];
    assign om_limb[0] = omega12_mont[63:0];
    assign om_limb[1] = omega12_mont[127:64];
    assign om_limb[2] = omega12_mont[191:128];
    assign om_limb[3] = omega12_mont[255:192];

    wire [63:0] r_limb [0:3];
    assign r_limb[0] = r_mod[63:0];
    assign r_limb[1] = r_mod[127:64];
    assign r_limb[2] = r_mod[191:128];
    assign r_limb[3] = r_mod[255:192];

    wire [3:0] redc_idx = m_sub - 4'd5;

    always @(*) begin
        mul_a = 64'd0;
        mul_b = 64'd0;
        if (state == ST_MONT) begin
            if (m_sub <= 4'd3) begin
                mul_a = h_limb[m_i];
                mul_b = om_limb[m_sub[1:0]];
            end else if (m_sub == 4'd4) begin
                mul_a = t_buf[0];
                mul_b = r_inv_neg64;
            end else if (m_sub <= 4'd8) begin
                mul_a = m_factor;
                mul_b = r_limb[redc_idx[1:0]];
            end
        end
    end

    /* Combinational carry-propagation of acc[h_idx][0..4] (5x51 signed) -> signed 268-bit integer */
    reg signed [63:0] c_t0, c_t1, c_t2, c_t3, c_t4;
    reg signed [268:0] c_full;
    always @(*) begin
        c_t0 = acc[h_idx][0];
        c_t1 = acc[h_idx][1] + (c_t0 >>> 51);
        c_t0 = c_t0 & 64'h0007FFFFFFFFFFFF;
        c_t2 = acc[h_idx][2] + (c_t1 >>> 51);
        c_t1 = c_t1 & 64'h0007FFFFFFFFFFFF;
        c_t3 = acc[h_idx][3] + (c_t2 >>> 51);
        c_t2 = c_t2 & 64'h0007FFFFFFFFFFFF;
        c_t4 = acc[h_idx][4] + (c_t3 >>> 51);
        c_t3 = c_t3 & 64'h0007FFFFFFFFFFFF;
        c_full = $signed({205'd0, c_t0})
               + $signed({154'd0, c_t1, 51'd0})
               + $signed({103'd0, c_t2, 102'd0})
               + $signed({52'd0,  c_t3, 153'd0})
               + $signed({{1{c_t4[63]}}, c_t4, 204'd0});
    end

    wire [268:0] c_abs = (c_full < 0) ? (-c_full) : c_full;
    wire [255:0] c_top254 = {2'b00, c_abs[267:14]};
    wire [255:0] c_init_rem = (c_top254 >= r_mod) ? (c_top254 - r_mod) : c_top254;
    wire [256:0] sh_next = {cur_rem[255:0], cur_lsb[13]};
    wire [256:0] sh_red  = (sh_next >= {1'b0, r_mod}) ? (sh_next - {1'b0, r_mod}) : sh_next;

    wire [255:0] signed_rem = (cur_neg && (cur_rem != 256'd0)) ? (r_mod - cur_rem) : cur_rem;
    wire [256:0] sum_acc    = {1'b0, horner_acc} + {1'b0, signed_rem};
    wire [255:0] sum_acc_mod= (sum_acc >= {1'b0, r_mod}) ? sum_acc[255:0] - r_mod : sum_acc[255:0];

    wire [2:0]   mac_idx  = {1'b0, m_sub[1:0]};
    wire [128:0] mac_sum  = {1'b0, mul_p} + {65'd0, t_buf[mac_idx]} + {64'd0, m_carry};
    wire [128:0] redc_sum = {1'b0, mul_p} + {65'd0, t_buf[redc_idx[2:0]]} + {64'd0, m_carry};
    wire [65:0]  top_sum  = {2'd0, t_buf[4]} + {1'd0, m_carry};
    wire [255:0] mont_cand= {t_buf[3], t_buf[2], t_buf[1], t_buf[0]};
    wire [255:0] mont_norm= ((t_buf[4] != 64'd0) || (mont_cand >= r_mod)) ? (mont_cand - r_mod) : mont_cand;

    integer b, l;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            state <= ST_STREAM;
            row_out_valid <= 1'b0;
            row_out_data  <= 256'd0;
            h_idx <= 2'd3;
            cur_neg <= 1'b0;
            cur_mag <= 268'd0;
            cur_rem <= 256'd0;
            cur_lsb <= 14'd0;
            sh_cnt  <= 4'd0;
            horner_acc <= 256'd0;
            m_i <= 2'd0;
            m_sub <= 4'd0;
            m_factor <= 64'd0;
            m_carry <= 65'd0;
            for (b = 0; b < 6; b = b + 1) t_buf[b] <= 64'd0;
            for (b = 0; b < 4; b = b + 1)
                for (l = 0; l < 5; l = l + 1)
                    acc[b][l] <= 64'sd0;
        end else begin
            row_out_valid <= 1'b0;

            case (state)
                ST_STREAM: begin
                    if (row_start && !entry_valid) begin
                        for (b = 0; b < 4; b = b + 1)
                            for (l = 0; l < 5; l = l + 1)
                                acc[b][l] <= 64'sd0;
                    end else if (entry_valid) begin
                        for (l = 0; l < 5; l = l + 1) begin
                            acc[0][l] <= (row_start ? 64'sd0 : acc[0][l]) + ((act0 == 2'b01) ? v_limb[l] : ((act0 == 2'b10) ? -v_limb[l] : 64'sd0));
                            acc[1][l] <= (row_start ? 64'sd0 : acc[1][l]) + ((act1 == 2'b01) ? v_limb[l] : ((act1 == 2'b10) ? -v_limb[l] : 64'sd0));
                            acc[2][l] <= (row_start ? 64'sd0 : acc[2][l]) + ((act2 == 2'b01) ? v_limb[l] : ((act2 == 2'b10) ? -v_limb[l] : 64'sd0));
                            acc[3][l] <= (row_start ? 64'sd0 : acc[3][l]) + ((act3 == 2'b01) ? v_limb[l] : ((act3 == 2'b10) ? -v_limb[l] : 64'sd0));
                        end
                        if (entry_last) begin
                            h_idx <= 2'd3;
                            horner_acc <= 256'd0;
                            state <= ST_CARRY;
                        end
                    end
                end

                ST_CARRY: begin
                    cur_neg <= (c_full < 0) ? 1'b1 : 1'b0;
                    cur_mag <= c_abs[267:0];
                    cur_rem <= c_init_rem;
                    cur_lsb <= c_abs[13:0];
                    sh_cnt  <= 4'd14;
                    state   <= ST_MODSHIFT;
                end

                ST_MODSHIFT: begin
                    if (sh_cnt > 4'd0) begin
                        cur_rem <= sh_red[255:0];
                        cur_lsb <= {cur_lsb[12:0], 1'b0};
                        sh_cnt  <= sh_cnt - 4'd1;
                        if (sh_cnt == 4'd1) state <= ST_ADD_ACC;
                    end else begin
                        state <= ST_ADD_ACC;
                    end
                end

                ST_ADD_ACC: begin
                    horner_acc <= sum_acc_mod;
                    if (h_idx == 2'd0) begin
                        row_out_valid <= 1'b1;
                        row_out_data  <= sum_acc_mod;
                        for (b = 0; b < 4; b = b + 1)
                            for (l = 0; l < 5; l = l + 1)
                                acc[b][l] <= 64'sd0;
                        state <= ST_STREAM;
                    end else begin
                        /* Multiply horner_acc by OMEGA12 mod r via CIOS Montgomery mul */
                        for (b = 0; b < 6; b = b + 1) t_buf[b] <= 64'd0;
                        m_i <= 2'd0;
                        m_sub <= 4'd0;
                        m_carry <= 65'd0;
                        state <= ST_MONT;
                    end
                end

                ST_MONT: begin
                    if (m_sub <= 4'd3) begin
                        t_buf[mac_idx] <= mac_sum[63:0];
                        if (m_sub == 4'd3) begin
                            /* Add mac_sum[128:64] into t_buf[4..5] */
                            {t_buf[5], t_buf[4]} <= {64'd0, t_buf[4]} + {63'd0, mac_sum[128:64]};
                            m_carry <= 65'd0;
                        end else begin
                            m_carry <= mac_sum[128:64];
                        end
                        m_sub <= m_sub + 4'd1;
                    end else if (m_sub == 4'd4) begin
                        m_factor <= mul_p[63:0];
                        m_carry  <= 65'd0;
                        m_sub    <= 4'd5;
                    end else if (m_sub <= 4'd8) begin
                        if (redc_idx == 4'd0) begin
                            /* Low 64 bits cancel to zero identically! */
                            m_carry <= redc_sum[128:64];
                        end else begin
                            t_buf[redc_idx[2:0] - 3'd1] <= redc_sum[63:0];
                            m_carry <= redc_sum[128:64];
                        end
                        if (m_sub == 4'd8) begin
                            m_sub <= 4'd9;
                        end else begin
                            m_sub <= m_sub + 4'd1;
                        end
                    end else begin
                        /* m_sub == 9: shift t_buf[4..5] down to t_buf[3..4] */
                        t_buf[3] <= top_sum[63:0];
                        t_buf[4] <= t_buf[5] + {62'd0, top_sum[65:64]};
                        t_buf[5] <= 64'd0;
                        m_carry  <= 65'd0;
                        if (m_i == 2'd3) begin
                            /* Final normalize */
                            begin : final_mont_blk
                                reg [255:0] cnd;
                                reg [63:0]  hi_w;
                                cnd  = {top_sum[63:0], t_buf[2], t_buf[1], t_buf[0]};
                                hi_w = t_buf[5] + {62'd0, top_sum[65:64]};
                                horner_acc <= ((hi_w != 64'd0) || (cnd >= r_mod)) ? (cnd - r_mod) : cnd;
                            end
                            h_idx <= h_idx - 2'd1;
                            state <= ST_CARRY;
                        end else begin
                            m_i   <= m_i + 2'd1;
                            m_sub <= 4'd0;
                        end
                    end
                end
                default: state <= ST_STREAM;
            endcase
        end
    end

endmodule
