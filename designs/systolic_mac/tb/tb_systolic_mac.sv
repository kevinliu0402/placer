// Self-checking testbench for systolic_mac: random and corner-case tiles,
// C = A * B checked element by element against a reference computed here.
//   iverilog -g2012 -o sim tb/tb_systolic_mac.sv rtl/systolic_mac.v rtl/mac_pe.v && vvp sim
// +TILES=<n> sets the number of random tiles (default 200), +SEED=<s> the seed.
// Define GATE to run on a synthesized netlist (default parameters only).
// Define SAIF="file" (VCS, with GATE) to write the DUT's net toggle counts for
// power analysis; HALF_PERIOD sets the clock half period in ns (default 5).
`timescale 1ns/1ps

module tb_systolic_mac;
    localparam N = 8, W = 8, ACC = 24, AW = 6, KMAX = 256;

    reg              clk = 0, rst_n = 0, clear = 0, in_valid = 0;
    reg  [N*W-1:0]   a_col = 0, b_row = 0;
    reg  [AW-1:0]    rd_addr = 0;
    wire [ACC-1:0]   rd_data;

`ifdef GATE   // synthesized netlist: parameters are already fixed
    systolic_mac dut (
`else
    systolic_mac #(.N(N), .W(W), .ACC(ACC), .AW(AW)) dut (
`endif
        .clk(clk), .rst_n(rst_n), .clear(clear), .in_valid(in_valid),
        .a_col(a_col), .b_row(b_row), .rd_addr(rd_addr), .rd_data(rd_data));

`ifndef HALF_PERIOD
`define HALF_PERIOD 5
`endif
    always #(`HALF_PERIOD) clk = ~clk;

    integer A [0:N-1][0:KMAX-1];
    integer B [0:KMAX-1][0:N-1];
    integer seed, seed0, tiles, t, k, i, j, K, mode, errors = 0, checks = 0;
    reg signed [ACC-1:0] expect_v, got;

    // operand for a corner/random mode
    function integer pick(input integer m, input integer r, input integer c);
        case (m)
            1: pick = -128;
            2: pick = 127;
            3: pick = ((r + c) % 2) ? -128 : 127;
            4: pick = 0;
            default: pick = $random(seed) % 128 - (($random(seed) & 1) ? 1 : 0);
        endcase
    endfunction

    task run_tile(input integer Kt, input integer ma, input integer mb, input integer bubbles);
        integer kk, ii, jj, s;
        begin
            for (ii = 0; ii < N; ii = ii + 1)
                for (kk = 0; kk < Kt; kk = kk + 1) A[ii][kk] = pick(ma, ii, kk);
            for (kk = 0; kk < Kt; kk = kk + 1)
                for (jj = 0; jj < N; jj = jj + 1) B[kk][jj] = pick(mb, kk, jj);
            // clear the accumulators
            @(negedge clk); clear = 1;
            @(negedge clk); clear = 0;
            // stream the K steps, with optional idle cycles in between
            for (kk = 0; kk < Kt; kk = kk + 1) begin
                if (bubbles && ($random(seed) & 3) == 0) begin
                    in_valid = 0;
                    a_col = {$random(seed), $random(seed)};   // garbage must be ignored
                    b_row = {$random(seed), $random(seed)};
                    @(negedge clk);
                end
                for (ii = 0; ii < N; ii = ii + 1) a_col[ii*W +: W] = A[ii][kk];
                for (jj = 0; jj < N; jj = jj + 1) b_row[jj*W +: W] = B[kk][jj];
                in_valid = 1;
                @(negedge clk);
            end
            in_valid = 0;
            a_col = {$random(seed), $random(seed)};
            b_row = {$random(seed), $random(seed)};
            repeat (2 * N + 1) @(negedge clk);
            // read and check every element
            for (ii = 0; ii < N; ii = ii + 1)
                for (jj = 0; jj < N; jj = jj + 1) begin
                    expect_v = 0;
                    for (kk = 0; kk < Kt; kk = kk + 1) expect_v = expect_v + A[ii][kk] * B[kk][jj];
                    rd_addr = ii * N + jj;
                    @(negedge clk);
                    got = rd_data;
                    checks = checks + 1;
                    if (got !== expect_v) begin
                        errors = errors + 1;
                        if (errors <= 10)
                            $display("MISMATCH K=%0d C[%0d][%0d] got %0d expected %0d", Kt, ii, jj, got, expect_v);
                    end
                end
        end
    endtask

    initial begin
        if (!$value$plusargs("SEED=%d", seed)) seed = 1;
        if (!$value$plusargs("TILES=%d", tiles)) tiles = 200;
        seed0 = seed;
`ifdef SAIF
        $set_gate_level_monitoring("on");
        $set_toggle_region(dut);
        $toggle_start;
`endif
        repeat (3) @(negedge clk);
        rst_n = 1;
        // corner tiles: extremes, mixed signs, zeros, K = 1 and K = KMAX
        run_tile(1, 0, 0, 0);
        run_tile(KMAX, 1, 1, 0);      // (-128)(-128) * 256 = 2^22, largest positive
        run_tile(KMAX, 1, 2, 0);      // (-128)(127) * 256, most negative
        run_tile(KMAX, 3, 3, 1);
        run_tile(17, 4, 0, 1);
        run_tile(N, 0, 4, 0);
        // random tiles
        for (t = 0; t < tiles; t = t + 1) begin
            K = 1 + ({$random(seed)} % 64);
            run_tile(K, 0, 0, t % 2);
        end
        // reset in the middle of a tile, then a clean tile
        in_valid = 1; repeat (5) @(negedge clk);
        rst_n = 0; @(negedge clk); rst_n = 1; in_valid = 0;
        run_tile(33, 0, 0, 0);
        $display("%s: %0d checks, %0d mismatches (%0d random tiles, seed %0d)",
                 errors ? "FAIL" : "PASS", checks, errors, tiles, seed0);
`ifdef SAIF
        $toggle_stop;
        $toggle_report(`SAIF, 1.0e-9, "tb_systolic_mac.dut");
`endif
        $finish;
    end
endmodule
