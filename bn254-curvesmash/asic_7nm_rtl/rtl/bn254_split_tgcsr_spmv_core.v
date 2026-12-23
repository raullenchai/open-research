`timescale 1ns / 1ps
/*
 * bn254_split_tgcsr_spmv_core.v
 * =============================
 * Dual-Stream `Split-TG-CSR` + 6-Axis Eisenstein Epilogue-Folded SpMV Core for BN254.
 *
 * Upgrades over Core B2 (`bn254_tgcsr_spmv_core.v`):
 * 1. Dual-Stream Heavy/Light Address & Scratchpad Mux (`Split-TG-CSR`):
 *    - Heavy stream (`entry_is_heavy = 1`): issues 16-bit `uint16` index (`x_heavy_addr[13:0]`)
 *      into a dedicated 512 KB Panel-SRAM bank holding the top 16,384 heavy orbit columns
 *      with ZERO cross-panel replication (`2.0 B/slot`).
 *    - Light stream (`entry_is_heavy = 0`): issues 24-bit `uint24` intra-panel index
 *      (`x_panel_addr[23:0]`) into the active Panel-SRAM bank (`3.0 B/slot`).
 *    - 1-cycle pipelined SRAM read alignment sustaining strict II = 1 (1 slot/cycle).
 * 2. 6-Axis Eisenstein Single-Write Accumulators + 1-Cycle 4-Add Row-Epilogue Folder:
 *    - Inner loop routes each incoming tag in 0..11 (`+-1, +-w, ..., +-w^5` produced by
 *      dual-Eisenstein median min-L1 decomposition) to a SINGLE 5x64-bit redundant-limb
 *      accumulator `A[axis]` (`axis in 0..5`), eliminating dual-accumulator inner-loop writes.
 *    - In the 1-cycle `ST_FOLD6` row epilogue, folds `(A[4], A[5])` into `(A[0..3])` via
 *      `Phi_12(w) = w^4 - w^2 + 1 = 0` (`A0 -= A4, A2 += A4, A1 -= A5, A3 += A5`: 4 signed
 *      redundant additions, ZERO extra multipliers), then runs the shared 1-DSP Horner collapse.
 */
module bn254_split_tgcsr_spmv_core (
    input  wire         clk,
    input  wire         rst_n,
    input  wire         row_start,
    input  wire         entry_valid,
    input  wire         entry_last,
    input  wire         entry_is_heavy,
    input  wire [15:0]  heavy_col_idx,
    input  wire [23:0]  light_col_idx,
    input  wire [3:0]   entry_tag,
    output wire         in_ready,

    /* Tightly-coupled Panel-SRAM Dual Read Ports (1-cycle synchronous 6T-SRAM read latency) */
    output wire         x_heavy_ren,
    output wire [13:0]  x_heavy_addr,
    input  wire [255:0] x_heavy_rdata,

    output wire         x_panel_ren,
    output wire [23:0]  x_panel_addr,
    input  wire [255:0] x_panel_rdata,

    /* BN254 F_r Constants */
    input  wire [255:0] r_mod,
    input  wire [255:0] omega12_mont,
    input  wire [63:0]  r_inv_neg64,

    output reg          row_out_valid,
    output reg  [255:0] row_out_data
);

    localparam ST_STREAM   = 3'd0;
    localparam ST_DRAIN1   = 3'd1;
    localparam ST_FOLD6    = 3'd2;
    localparam ST_CARRY    = 3'd3;
    localparam ST_MODSHIFT = 3'd4;
    localparam ST_ADD_ACC  = 3'd5;
    localparam ST_MONT     = 3'd6;

    reg [2:0] state;
    assign in_ready     = (state == ST_STREAM);
    assign x_heavy_ren  = in_ready && entry_valid && entry_is_heavy;
    assign x_heavy_addr = heavy_col_idx[13:0];
    assign x_panel_ren  = in_ready && entry_valid && (!entry_is_heavy);
    assign x_panel_addr = light_col_idx;

    /* 1-stage pipeline registers aligning synchronous Panel-SRAM read data with tag/control */
    reg       s1_valid;
    reg       s1_row_start;
    reg       s1_last;
    reg       s1_is_heavy;
    reg [3:0] s1_tag;

    wire [255:0] vec_mux = s1_is_heavy ? x_heavy_rdata : x_panel_rdata;

    /* Zero-gate 5x51-bit limb slicing of muxed 254-bit F_r vector entry */
    wire signed [63:0] v_limb [0:4];
    assign v_limb[0] = {13'd0, vec_mux[50:0]};
    assign v_limb[1] = {13'd0, vec_mux[101:51]};
    assign v_limb[2] = {13'd0, vec_mux[152:102]};
    assign v_limb[3] = {13'd0, vec_mux[203:153]};
    assign v_limb[4] = {14'd0, vec_mux[253:204]};

    /* Six 5x64-bit signed redundant-limb accumulators A[0..5][0..4] for {1, w, w^2, w^3, w^4, w^5} */
    reg signed [63:0] acc [0:5][0:4];

    /* Single-axis tag decode: tag in 0..5 -> +w^axis; tag in 6..11 -> -w^(tag-6) */
    wire [2:0] tag_axis = (s1_tag >= 4'd6) ? (s1_tag[2:0] - 3'd6) : s1_tag[2:0];
    wire       tag_neg  = (s1_tag >= 4'd6);

    /* Epilogue & shared 1-DSP CIOS Montgomery Horner state */
    reg [1:0]   h_idx;
    reg         cur_neg;
    reg [267:0] cur_mag;
    reg [255:0] cur_rem;
    reg [13:0]  cur_lsb;
    reg [3:0]   sh_cnt;
    reg [255:0] horner_acc;

    reg [1:0]   m_i;
    reg [3:0]   m_sub;
    reg [63:0]  t_buf [0:5];
    reg [63:0]  m_factor;
    reg [64:0]  m_carry;

    reg  [63:0]  mul_a, mul_b;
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

    reg signed [63:0]  c_t0, c_t1, c_t2, c_t3, c_t4;
    reg signed [268:0] c_full;
    always @(*) begin
        c_t0 = acc[{1'b0, h_idx}][0];
        c_t1 = acc[{1'b0, h_idx}][1] + (c_t0 >>> 51);
        c_t0 = c_t0 & 64'h0007FFFFFFFFFFFF;
        c_t2 = acc[{1'b0, h_idx}][2] + (c_t1 >>> 51);
        c_t1 = c_t1 & 64'h0007FFFFFFFFFFFF;
        c_t3 = acc[{1'b0, h_idx}][3] + (c_t2 >>> 51);
        c_t2 = c_t2 & 64'h0007FFFFFFFFFFFF;
        c_t4 = acc[{1'b0, h_idx}][4] + (c_t3 >>> 51);
        c_t3 = c_t3 & 64'h0007FFFFFFFFFFFF;
        c_full = $signed({205'd0, c_t0})
               + $signed({154'd0, c_t1, 51'd0})
               + $signed({103'd0, c_t2, 102'd0})
               + $signed({52'd0,  c_t3, 153'd0})
               + $signed({{1{c_t4[63]}}, c_t4, 204'd0});
    end

    wire [268:0] c_abs      = (c_full < 0) ? (-c_full) : c_full;
    wire [255:0] c_top254   = {2'b00, c_abs[267:14]};
    wire [255:0] c_init_rem = (c_top254 >= r_mod) ? (c_top254 - r_mod) : c_top254;
    wire [256:0] sh_next    = {cur_rem[255:0], cur_lsb[13]};
    wire [256:0] sh_red     = (sh_next >= {1'b0, r_mod}) ? (sh_next - {1'b0, r_mod}) : sh_next;

    wire [255:0] signed_rem = (cur_neg && (cur_rem != 256'd0)) ? (r_mod - cur_rem) : cur_rem;
    wire [256:0] sum_acc    = {1'b0, horner_acc} + {1'b0, signed_rem};
    wire [255:0] sum_acc_mod= (sum_acc >= {1'b0, r_mod}) ? sum_acc[255:0] - r_mod : sum_acc[255:0];

    wire [2:0]   mac_idx  = {1'b0, m_sub[1:0]};
    wire [128:0] mac_sum  = {1'b0, mul_p} + {65'd0, t_buf[mac_idx]} + {64'd0, m_carry};
    wire [128:0] redc_sum = {1'b0, mul_p} + {65'd0, t_buf[redc_idx[2:0]]} + {64'd0, m_carry};
    wire [65:0]  top_sum  = {2'd0, t_buf[4]} + {1'd0, m_carry};

    integer b, l;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            state         <= ST_STREAM;
            s1_valid      <= 1'b0;
            s1_row_start  <= 1'b0;
            s1_last       <= 1'b0;
            s1_is_heavy   <= 1'b0;
            s1_tag        <= 4'd0;
            row_out_valid <= 1'b0;
            row_out_data  <= 256'd0;
            h_idx         <= 2'd3;
            cur_neg       <= 1'b0;
            cur_mag       <= 268'd0;
            cur_rem       <= 256'd0;
            cur_lsb       <= 14'd0;
            sh_cnt        <= 4'd0;
            horner_acc    <= 256'd0;
            m_i           <= 2'd0;
            m_sub         <= 4'd0;
            m_factor      <= 64'd0;
            m_carry       <= 65'd0;
            for (b = 0; b < 6; b = b + 1) t_buf[b] <= 64'd0;
            for (b = 0; b < 6; b = b + 1)
                for (l = 0; l < 5; l = l + 1)
                    acc[b][l] <= 64'sd0;
        end else begin
            row_out_valid <= 1'b0;

            /* Accumulate Stage-1 SRAM output whenever s1_valid is asserted */
            if (s1_valid) begin
                for (b = 0; b < 6; b = b + 1) begin
                    for (l = 0; l < 5; l = l + 1) begin
                        if (tag_axis == b[2:0]) begin
                            acc[b][l] <= (s1_row_start ? 64'sd0 : acc[b][l]) + (tag_neg ? -v_limb[l] : v_limb[l]);
                        end else if (s1_row_start) begin
                            acc[b][l] <= 64'sd0;
                        end
                    end
                end
            end

            case (state)
                ST_STREAM: begin
                    if (row_start && !entry_valid) begin
                        s1_valid <= 1'b0;
                        for (b = 0; b < 6; b = b + 1)
                            for (l = 0; l < 5; l = l + 1)
                                acc[b][l] <= 64'sd0;
                    end else if (entry_valid) begin
                        s1_valid     <= 1'b1;
                        s1_row_start <= row_start;
                        s1_last      <= entry_last;
                        s1_is_heavy  <= entry_is_heavy;
                        s1_tag       <= entry_tag;
                        if (entry_last) begin
                            state <= ST_DRAIN1;
                        end
                    end else begin
                        s1_valid <= 1'b0;
                    end
                end

                /* Wait 1 cycle for the last SRAM read & s1 accumulation to commit */
                ST_DRAIN1: begin
                    s1_valid <= 1'b0;
                    state    <= ST_FOLD6;
                end

                /* 1-Cycle 4-Add Row-Epilogue Fold: w^4 = w^2 - 1, w^5 = w^3 - w (0 multipliers!) */
                ST_FOLD6: begin
                    for (l = 0; l < 5; l = l + 1) begin
                        acc[0][l] <= acc[0][l] - acc[4][l];
                        acc[2][l] <= acc[2][l] + acc[4][l];
                        acc[1][l] <= acc[1][l] - acc[5][l];
                        acc[3][l] <= acc[3][l] + acc[5][l];
                    end
                    h_idx      <= 2'd3;
                    horner_acc <= 256'd0;
                    state      <= ST_CARRY;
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
                        for (b = 0; b < 6; b = b + 1)
                            for (l = 0; l < 5; l = l + 1)
                                acc[b][l] <= 64'sd0;
                        state <= ST_STREAM;
                    end else begin
                        for (b = 0; b < 6; b = b + 1) t_buf[b] <= 64'd0;
                        m_i     <= 2'd0;
                        m_sub   <= 4'd0;
                        m_carry <= 65'd0;
                        state   <= ST_MONT;
                    end
                end

                ST_MONT: begin
                    if (m_sub <= 4'd3) begin
                        t_buf[mac_idx] <= mac_sum[63:0];
                        if (m_sub == 4'd3) begin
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
                        t_buf[3] <= top_sum[63:0];
                        t_buf[4] <= t_buf[5] + {62'd0, top_sum[65:64]};
                        t_buf[5] <= 64'd0;
                        m_carry  <= 65'd0;
                        if (m_i == 2'd3) begin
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
