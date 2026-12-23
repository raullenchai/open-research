(* blackbox *)
module sram_4096x8 (
    input  wire        clk,
    input  wire        re,
    input  wire [11:0] raddr,
    output wire [7:0]  rdata,
    input  wire        we,
    input  wire [11:0] waddr,
    input  wire [7:0]  wdata
);
endmodule
