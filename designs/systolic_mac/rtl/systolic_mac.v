// ============================================================================
// Output-stationary systolic MAC array (N x N), signed W-bit operands
// ============================================================================
// Computes C = A * B for A (N x K) and B (K x N), any K >= 1.
//
// Feeding: on each cycle with in_valid = 1, drive a_col = column k of A
// (a_col[i] = A[i][k]) and b_row = row k of B (b_row[j] = B[k][j]), k = 0..K-1,
// back to back or with gaps. The array skews the inputs internally: row i of
// A and column j of B are delayed by i and j cycles, so A[i][k] and B[k][j]
// meet in PE (i, j). Operands move one PE east (A) or south (B) per cycle.
//
// Each PE registers its product, then adds it into its accumulator
// (two-stage MAC). clear zeroes every accumulator; it takes priority over a
// product arriving in the same cycle.
//
// Result: C[i][j] is final DONE_LAT cycles after the last in_valid cycle.
// Read it with rd_addr = i * N + j; rd_data is registered (one cycle later).
// Accumulators are ACC bits and wrap on overflow (K * 2^(2W-2) must fit).
// Reset is synchronous, active low.
// ============================================================================

`timescale 1ns/1ps

module systolic_mac #(
    parameter N   = 8,   // array is N x N
    parameter W   = 8,   // operand width (signed)
    parameter ACC = 24,  // accumulator width (signed)
    parameter AW  = 6    // rd_addr width, 2^AW >= N*N
)(
    input  wire                clk,
    input  wire                rst_n,
    input  wire                clear,
    input  wire                in_valid,
    input  wire [N*W-1:0]      a_col,    // a_col[i*W +: W] = A[i][k]
    input  wire [N*W-1:0]      b_row,    // b_row[j*W +: W] = B[k][j]
    input  wire [AW-1:0]       rd_addr,
    output reg  [ACC-1:0]      rd_data
);

    // ------------------------------------------------------------------------
    // Input skew: row i of A (and its valid) waits i cycles, column j of B
    // waits j cycles. Lane 0 has no delay.
    // ------------------------------------------------------------------------
    wire [W-1:0] a_west [0:N-1];   // into PE (i, 0)
    wire         v_west [0:N-1];
    wire [W-1:0] b_north[0:N-1];   // into PE (0, j)

    genvar i, j, d;
    generate
        for (i = 0; i < N; i = i + 1) begin : g_skew
            if (i == 0) begin : g_nodelay
                assign a_west[0]  = a_col[W-1:0];
                assign v_west[0]  = in_valid;
                assign b_north[0] = b_row[W-1:0];
            end else begin : g_delay
                reg [W-1:0] a_sr [0:i-1];
                reg [W-1:0] b_sr [0:i-1];
                reg         v_sr [0:i-1];
                for (d = 0; d < i; d = d + 1) begin : g_stage
                    always @(posedge clk) begin
                        if (!rst_n) begin
                            a_sr[d] <= {W{1'b0}};
                            b_sr[d] <= {W{1'b0}};
                            v_sr[d] <= 1'b0;
                        end else if (d == 0) begin
                            a_sr[d] <= a_col[i*W +: W];
                            b_sr[d] <= b_row[i*W +: W];
                            v_sr[d] <= in_valid;
                        end else begin
                            a_sr[d] <= a_sr[d-1];
                            b_sr[d] <= b_sr[d-1];
                            v_sr[d] <= v_sr[d-1];
                        end
                    end
                end
                assign a_west[i]  = a_sr[i-1];
                assign v_west[i]  = v_sr[i-1];
                assign b_north[i] = b_sr[i-1];
            end
        end
    endgenerate

    // ------------------------------------------------------------------------
    // PE grid. A and its valid flow east, B flows south.
    // ------------------------------------------------------------------------
    wire [W-1:0]   a_h [0:N-1][0:N];   // a_h[i][j] enters PE (i, j)
    wire           v_h [0:N-1][0:N];
    wire [W-1:0]   b_v [0:N][0:N-1];   // b_v[i][j] enters PE (i, j)
    wire [ACC-1:0] acc [0:N*N-1];

    generate
        for (i = 0; i < N; i = i + 1) begin : g_row
            assign a_h[i][0] = a_west[i];
            assign v_h[i][0] = v_west[i];
            for (j = 0; j < N; j = j + 1) begin : g_col
                if (i == 0) begin : g_top
                    assign b_v[0][j] = b_north[j];
                end
                mac_pe #(.W(W), .ACC(ACC)) u_pe (
                    .clk   (clk),
                    .rst_n (rst_n),
                    .clear (clear),
                    .a_in  (a_h[i][j]),
                    .b_in  (b_v[i][j]),
                    .v_in  (v_h[i][j]),
                    .a_out (a_h[i][j+1]),
                    .b_out (b_v[i+1][j]),
                    .v_out (v_h[i][j+1]),
                    .acc   (acc[i*N+j])
                );
            end
        end
    endgenerate

    // ------------------------------------------------------------------------
    // Result read port
    // ------------------------------------------------------------------------
    always @(posedge clk) begin
        if (!rst_n)
            rd_data <= {ACC{1'b0}};
        else
            rd_data <= (rd_addr < N*N) ? acc[rd_addr] : {ACC{1'b0}};
    end

endmodule
