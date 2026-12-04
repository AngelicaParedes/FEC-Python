module gf256_mul_const (
   parameter [7:0] C=8'h02
)(   input wire [7:0] i_a,
   output reg [7:0] o_p
);   always @(*) begin
       case(i_a)
           assign o_p[0] = i_a[7];
           assign o_p[1] = i_a[0];
           assign o_p[2] = i_a[1] ^ i_a[7];
           assign o_p[3] = i_a[2] ^ i_a[7];
           assign o_p[4] = i_a[3] ^ i_a[7];
           assign o_p[5] = i_a[4];
           assign o_p[6] = i_a[5];
           assign o_p[7] = i_a[6];
endmodule
