`timescale 1ns / 1ps
/*
 * sram_4096x8.v & bn254_gfirst_sieve_tile.v
 * =========================================
 * 4-Bank Interleaved L1d SRAM Sieve Tile (16,384 B = 4 x 4096 x 8-bit) for BN254 K_{6,35}^+.
 * - Phase 1 (Wheel Init): Initializes all 4 banks at 4 bytes/cycle from 64-byte periodic wheel.
 * - Phase 2 (4-Lane Bank-Conflict-Buffered Scatter): Accepts up to 4 {logp[7:0], addr[13:0]}
 *   hits/cycle, routes via 4x4 crossbar into per-bank 32-entry conflict FIFOs, and runs
 *   1R1W saturating add `min(255, mem + logp)` with 1-cycle & 2-cycle write-to-read hazard
 *   bypass forwarding so back-to-back hits to the exact same address NEVER lose updates!
 * - Phase 3 (4-Byte/Cycle Survivor Scan): Streams exact survivor 14-bit addresses >= thresh.
 */
module sram_4096x8 (
    input  wire        clk,
    input  wire        re,
    input  wire [11:0] raddr,
    output reg  [7:0]  rdata,
    input  wire        we,
    input  wire [11:0] waddr,
    input  wire [7:0]  wdata
);
    reg [7:0] mem [0:4095];
    always @(posedge clk) begin
        if (we) mem[waddr] <= wdata;
        if (re) begin
            /* Write-first / same-cycle read-during-write forwarding inside macro */
            if (we && (waddr == raddr))
                rdata <= wdata;
            else
                rdata <= mem[raddr];
        end
    end
endmodule


module bn254_gfirst_sieve_tile (
    input  wire        clk,
    input  wire        rst_n,

    /* Wheel load & control */
    input  wire        wheel_we,
    input  wire [5:0]  wheel_addr,
    input  wire [7:0]  wheel_wdata,

    input  wire        start_init,
    input  wire        hits_done,   /* Asserted when all bucket hits have been submitted */
    input  wire [7:0]  thresh,

    /* 4-lane medium-prime bucket hit input: each hit is {logp[7:0], addr[13:0]} (22 bits) */
    input  wire [3:0]  hit_valid,
    input  wire [21:0] hit_0,
    input  wire [21:0] hit_1,
    input  wire [21:0] hit_2,
    input  wire [21:0] hit_3,
    output wire        hit_ready,

    /* Survivor stream output (1 survivor/cycle in exact ascending address order) */
    output reg         surv_valid,
    output reg  [13:0] surv_addr,
    output reg         tile_done
);

    localparam ST_IDLE   = 3'd0;
    localparam ST_INIT   = 3'd1;
    localparam ST_SIEVE  = 3'd2;
    localparam ST_DRAIN  = 3'd3;
    localparam ST_SCAN   = 3'd4;

    reg [2:0] state;
    reg [7:0] wheel [0:63];

    /* Per-bank 64-entry conflict FIFO (stores {logp[7:0], row[11:0]} = 20 bits) */
    reg [19:0] bfifo [0:3][0:63];
    reg [5:0]  bf_head [0:3];
    reg [5:0]  bf_tail [0:3];
    reg [6:0]  bf_cnt  [0:3];

    /* Ready when all 4 bank FIFOs have at least 8 free slots (can absorb up to 4 hits targeting same bank!) */
    assign hit_ready = (state == ST_SIEVE)
                    && (bf_cnt[0] <= 7'd56) && (bf_cnt[1] <= 7'd56)
                    && (bf_cnt[2] <= 7'd56) && (bf_cnt[3] <= 7'd56);

    wire [21:0] in_hits [0:3];
    assign in_hits[0] = hit_0;
    assign in_hits[1] = hit_1;
    assign in_hits[2] = hit_2;
    assign in_hits[3] = hit_3;

    /* 4 interleaved 4096x8 SRAM banks */
    reg         bank_re    [0:3];
    reg  [11:0] bank_raddr [0:3];
    wire [7:0]  bank_rdata [0:3];
    reg         bank_we    [0:3];
    reg  [11:0] bank_waddr [0:3];
    reg  [7:0]  bank_wdata [0:3];

    genvar g;
    generate
        for (g = 0; g < 4; g = g + 1) begin : gen_sram
            sram_4096x8 u_bank (
                .clk   (clk),
                .re    (bank_re[g]),
                .raddr (bank_raddr[g]),
                .rdata (bank_rdata[g]),
                .we    (bank_we[g]),
                .waddr (bank_waddr[g]),
                .wdata (bank_wdata[g])
            );
        end
    endgenerate

    /* 1-stage RMW pipeline per bank with exact same-row hazard bypass */
    reg        rmw_valid [0:3];
    reg [11:0] rmw_row   [0:3];
    reg [7:0]  rmw_logp  [0:3];

    reg        wb_valid  [0:3];
    reg [11:0] wb_row    [0:3];
    reg [7:0]  wb_val    [0:3];

    reg [11:0] row_cnt;
    reg [2:0]  drain_wait;

    /* Scan staging buffer (up to 4 survivors read in one row, emitted 1/cycle in ascending bank order!) */
    reg        scan_rd_valid;
    reg [11:0] scan_rd_row;
    reg [13:0] sq_buf [0:15];
    reg [3:0]  sq_head, sq_tail;
    reg [4:0]  sq_cnt;
    reg        scan_issued_all;

    /* Combinational RMW values + SRAM port muxing */
    reg [7:0] base_val [0:3];
    reg [8:0] sum_val  [0:3];
    reg [7:0] sat_val  [0:3];

    integer b;
    always @(*) begin
        for (b = 0; b < 4; b = b + 1) begin
            /* Forward from wb stage if previous cycle updated the EXACT same row! */
            if (wb_valid[b] && (wb_row[b] == rmw_row[b]))
                base_val[b] = wb_val[b];
            else
                base_val[b] = bank_rdata[b];
            sum_val[b] = {1'b0, base_val[b]} + {1'b0, rmw_logp[b]};
            sat_val[b] = sum_val[b][8] ? 8'd255 : sum_val[b][7:0];

            /* SRAM Write port */
            if (state == ST_INIT) begin
                bank_we[b]    = 1'b1;
                bank_waddr[b] = row_cnt;
                bank_wdata[b] = wheel[{row_cnt[3:0], b[1:0]}];
            end else begin
                bank_we[b]    = rmw_valid[b];
                bank_waddr[b] = rmw_row[b];
                bank_wdata[b] = sat_val[b];
            end

            /* SRAM Read port */
            if ((state == ST_SIEVE || state == ST_DRAIN) && (bf_cnt[b] > 7'd0)) begin
                bank_re[b]    = 1'b1;
                bank_raddr[b] = bfifo[b][bf_head[b]][11:0];
            end else if ((state == ST_SCAN) && !scan_issued_all && (sq_cnt <= 5'd10)) begin
                bank_re[b]    = 1'b1;
                bank_raddr[b] = row_cnt;
            end else begin
                bank_re[b]    = 1'b0;
                bank_raddr[b] = 12'd0;
            end
        end
    end

    integer k;
    reg [5:0] next_tail [0:3];
    reg [6:0] add_cnt   [0:3];
    reg [3:0] next_sq_tail;
    reg [4:0] add_sq;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            state <= ST_IDLE;
            row_cnt <= 12'd0;
            drain_wait <= 3'd0;
            surv_valid <= 1'b0;
            surv_addr  <= 14'd0;
            tile_done  <= 1'b0;
            scan_rd_valid <= 1'b0;
            scan_rd_row   <= 12'd0;
            sq_head <= 4'd0; sq_tail <= 4'd0; sq_cnt <= 5'd0;
            scan_issued_all <= 1'b0;
            for (b = 0; b < 4; b = b + 1) begin
                bf_head[b] <= 6'd0; bf_tail[b] <= 6'd0; bf_cnt[b] <= 7'd0;
                rmw_valid[b] <= 1'b0; rmw_row[b] <= 12'd0; rmw_logp[b] <= 8'd0;
                wb_valid[b]  <= 1'b0; wb_row[b]  <= 12'd0; wb_val[b]   <= 8'd0;
            end
        end else begin
            if (wheel_we) wheel[wheel_addr] <= wheel_wdata;
            surv_valid <= 1'b0;
            tile_done  <= 1'b0;

            /* Advance RMW -> WB hazard register for each bank */
            for (b = 0; b < 4; b = b + 1) begin
                wb_valid[b] <= rmw_valid[b];
                wb_row[b]   <= rmw_row[b];
                wb_val[b]   <= sat_val[b];
            end

            case (state)
                ST_IDLE: begin
                    for (b = 0; b < 4; b = b + 1) rmw_valid[b] <= 1'b0;
                    if (start_init) begin
                        row_cnt <= 12'd0;
                        state   <= ST_INIT;
                    end
                end

                ST_INIT: begin
                    if (row_cnt == 12'd4095) begin
                        row_cnt <= 12'd0;
                        state   <= ST_SIEVE;
                    end else begin
                        row_cnt <= row_cnt + 12'd1;
                    end
                end

                ST_SIEVE, ST_DRAIN: begin
                    for (b = 0; b < 4; b = b + 1) begin
                        next_tail[b] = bf_tail[b];
                        add_cnt[b]   = 7'd0;
                    end

                    /* Push up to 4 incoming hits via 4x4 bank crossbar */
                    if ((state == ST_SIEVE) && hit_ready) begin
                        for (k = 0; k < 4; k = k + 1) begin
                            if (hit_valid[k]) begin
                                b = in_hits[k][1:0];
                                bfifo[b][next_tail[b]] <= {in_hits[k][21:14], in_hits[k][13:2]};
                                next_tail[b] = next_tail[b] + 6'd1;
                                add_cnt[b]   = add_cnt[b] + 7'd1;
                            end
                        end
                    end

                    /* Pop 1 entry per bank into SRAM read -> RMW stage */
                    for (b = 0; b < 4; b = b + 1) begin
                        bf_tail[b] <= next_tail[b];
                        if (bf_cnt[b] > 7'd0) begin
                            rmw_valid[b] <= 1'b1;
                            rmw_row[b]   <= bfifo[b][bf_head[b]][11:0];
                            rmw_logp[b]  <= bfifo[b][bf_head[b]][19:12];
                            bf_head[b]   <= bf_head[b] + 6'd1;
                            bf_cnt[b]    <= bf_cnt[b] + add_cnt[b] - 7'd1;
                        end else begin
                            rmw_valid[b] <= 1'b0;
                            bf_cnt[b]    <= bf_cnt[b] + add_cnt[b];
                        end
                    end

                    if ((state == ST_SIEVE) && hits_done && !(hit_ready && (|hit_valid))) begin
                        drain_wait <= 3'd3;
                        state <= ST_DRAIN;
                    end else if (state == ST_DRAIN) begin
                        if ((bf_cnt[0] == 7'd0) && (bf_cnt[1] == 7'd0) &&
                            (bf_cnt[2] == 7'd0) && (bf_cnt[3] == 7'd0) &&
                            !rmw_valid[0] && !rmw_valid[1] && !rmw_valid[2] && !rmw_valid[3]) begin
                            if (drain_wait == 3'd0) begin
                                row_cnt <= 12'd0;
                                sq_head <= 4'd0; sq_tail <= 4'd0; sq_cnt <= 5'd0;
                                scan_rd_valid   <= 1'b0;
                                scan_issued_all <= 1'b0;
                                state <= ST_SCAN;
                            end else begin
                                drain_wait <= drain_wait - 3'd1;
                            end
                        end
                    end
                end

                ST_SCAN: begin
                    for (b = 0; b < 4; b = b + 1) rmw_valid[b] <= 1'b0;

                    /* Issue SRAM reads for row_cnt if queue has space */
                    if (!scan_issued_all && (sq_cnt <= 5'd10)) begin
                        scan_rd_valid <= 1'b1;
                        scan_rd_row   <= row_cnt;
                        if (row_cnt == 12'd4095)
                            scan_issued_all <= 1'b1;
                        else
                            row_cnt <= row_cnt + 12'd1;
                    end else begin
                        scan_rd_valid <= 1'b0;
                    end

                    /* Compare 4 returning bank bytes >= thresh and enqueue ascending addresses */
                    next_sq_tail = sq_tail;
                    add_sq       = 5'd0;
                    if (scan_rd_valid) begin
                        for (b = 0; b < 4; b = b + 1) begin
                            if (bank_rdata[b] >= thresh) begin
                                sq_buf[next_sq_tail] <= {scan_rd_row, b[1:0]};
                                next_sq_tail = next_sq_tail + 4'd1;
                                add_sq       = add_sq + 5'd1;
                            end
                        end
                    end
                    sq_tail <= next_sq_tail;

                    /* Emit 1 survivor per cycle from sq_buf */
                    if (sq_cnt > 5'd0) begin
                        surv_valid <= 1'b1;
                        surv_addr  <= sq_buf[sq_head];
                        sq_head    <= sq_head + 4'd1;
                        sq_cnt     <= sq_cnt + add_sq - 5'd1;
                    end else begin
                        sq_cnt     <= sq_cnt + add_sq;
                        if (scan_issued_all && !scan_rd_valid && (add_sq == 5'd0)) begin
                            tile_done <= 1'b1;
                            state     <= ST_IDLE;
                        end
                    end
                end

                default: state <= ST_IDLE;
            endcase
        end
    end

endmodule
