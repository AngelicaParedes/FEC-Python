`timescale 1ns/1ps

module gf256_mul_tb;
    reg  [7:0] i_a;
    reg  [7:0] i_b;
    wire [7:0] o_p;

    integer a, b,errores;

    gf256_mul mul_inst (
        .i_a(i_a),
        .i_b(i_b),
        .o_p(o_p)
    );

    initial begin
        errores = 0;
        i_a = 8'h00;
        i_b = 8'h00;
        #5;

        // Casos con 0 y con 1 para todo i_a
        for (a = 0; a < 256; a = a + 1) begin
            i_a = a[7:0];

            i_b = 8'h00;
            #5;
            if (o_p === 8'hxx || o_p !== 8'h00) begin
                $display("\nERROR: %h * 00 = %h (esperado 00)", i_a, o_p);
                errores = errores + 1;
            end

            i_b = 8'h01;
            #5;
            if (o_p === 8'hxx || o_p !== i_a) begin
                $display("\nERROR: %h * 01 = %h (esperado %h)", i_a, o_p, i_a);
                errores = errores + 1;
            end
        end

        // Barrido de pares (a, b) para revisar que o_p no quede indefinido
        for (a = 0; a < 256; a = a + 16) begin
            for (b = 0; b < 256; b = b + 16) begin
                i_a = a[7:0];
                i_b = b[7:0];
                #5;

                if (o_p === 8'hxx) begin
                    $display("ERROR: a=%h, b=%h -> o_p quedo indefinido", i_a, i_b);
                    errores = errores + 1;
                end
            end
        end

        if (errores == 0)
            $display("OK: gf256_mul paso las pruebas.");
        else
            $display("FALLO: hubo %0d errores en gf256_mul.", errores);

        $finish;
    end
endmodule