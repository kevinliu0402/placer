`timescale 1ns/1ps

// ----------------------------------------------------------------------------
// One processing element: pass operands on, product register, accumulator.
// ----------------------------------------------------------------------------
module mac_pe #(
    parameter W   = 8,
    parameter ACC = 24
)(
    input  wire           clk,
    input  wire           rst_n,
    input  wire           clear,
    input  wire [W-1:0]   a_in,
    input  wire [W-1:0]   b_in,
    input  wire           v_in,
    output reg  [W-1:0]   a_out,
    output reg  [W-1:0]   b_out,
    output reg            v_out,
    output reg  [ACC-1:0] acc
);

    reg  signed [2*W-1:0] prod;
    reg                   prod_v;
    wire signed [2*W-1:0] mul = $signed(a_in) * $signed(b_in);

    always @(posedge clk) begin
        if (!rst_n) begin
            a_out  <= {W{1'b0}};
            b_out  <= {W{1'b0}};
            v_out  <= 1'b0;
            prod   <= {2*W{1'b0}};
            prod_v <= 1'b0;
            acc    <= {ACC{1'b0}};
        end else begin
            a_out  <= a_in;
            b_out  <= b_in;
            v_out  <= v_in;
            prod   <= mul;
            prod_v <= v_in;
            if (clear)
                acc <= {ACC{1'b0}};
            else if (prod_v)
                acc <= acc + {{(ACC-2*W){prod[2*W-1]}}, prod};
        end
    end

endmodule
