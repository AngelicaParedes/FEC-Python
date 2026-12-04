`timescale 1ns/1ps

module gf256_inv_tb;
    reg  [7:0] i_a;
    wire [7:0] o_inv;

    integer x;
    integer errores;

    gf256_inv inv_inst (
        .i_a(i_a),
        .o_inv(o_inv)
    );


    initial begin
        errores = 0;
        i_a = 8'h00;
        #5;

        $display("\nEjecutando pruebas de gf256_inv para todos los valores de x");

        for (x = 0; x < 256; x = x + 1) begin
            i_a = x[7:0];
            #5;

            if (x==8'h00 || x==8'h01 || x==8'h02 || x== 8'hff) begin
                $display("\nINFO: x=%h , inv=%h", x[7:0], o_inv);
            end

            if (x == 0 && o_inv !== 8'h00) begin
                $display("\nERROR: inv(00) = %h (esperado 00)", o_inv);
                errores = errores + 1;
            end
            else if(o_inv === 8'hxx) begin
                    $display("\nERROR: x=%h, inv=%h quedo indefinido", x[7:0], o_inv);
                    errores = errores + 1;
            end
        end

        if (errores == 0)
            $display("\nOK: gf256_inv paso los 256 casos.\n");
        else
            $display("\nFALLO: hubo %0d errores en gf256_inv.\n", errores);

        $finish;
    end
endmodule