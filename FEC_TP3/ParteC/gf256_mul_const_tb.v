`timescale 1ns/1ps

module tb_gf256_mul_const;
    reg  [7:0] i_a;
    wire [7:0] o_p_02;
    wire [7:0] o_p_03;

    integer x;
    integer errores;

    // Instancia con C = 8'h02
    gf256_mul_const #(.C(8'h02)) dut_02 (
        .i_a(i_a),
        .o_p(o_p_02)
    );

    // Instancia con C = 8'h03
    gf256_mul_const #(.C(8'h03)) dut_03 (
        .i_a(i_a),
        .o_p(o_p_03)
    );

    initial begin
        errores = 0;
        i_a = 8'h00;
        #5;

        // Casos puntuales rápidos
        i_a = 8'h00; #5;
        if (o_p_02 !== 8'h00 || o_p_03 !== 8'h00) begin
            $display("ERROR en i_a=00: p02=%h p03=%h", o_p_02, o_p_03);
            errores = errores + 1;
        end

        i_a = 8'h01; #5;
        if (o_p_02 !== 8'h02 || o_p_03 !== 8'h03) begin
            $display("ERROR en i_a=01: p02=%h (esp 02) p03=%h (esp 03)", o_p_02, o_p_03);
            errores = errores + 1;
        end

        // Barrido de todos los valores de i_a (0..255)
        for (x = 0; x < 256; x = x + 1) begin
            i_a = x[7:0];
            #5;
            if (o_p_02 === 8'hxx || o_p_03 === 8'hxx) begin
                $display("ERROR: salida indefinida (xx) para i_a=%h", i_a);
                errores = errores + 1;
            end
        end

        if (errores == 0)
            $display("OK: gf256_mul_const paso las verificaciones.");
        else
            $display("FALLO: hubo %0d errores en gf256_mul_const.", errores);

        $finish;
    end
endmodule