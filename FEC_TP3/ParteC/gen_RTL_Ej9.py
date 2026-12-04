import os, sys
sys.path.insert(0, r"C:\Users\angie\GitHub\FEC26\FEC_TP3\ParteB")
from GF import GF

carpeta= os.path.dirname(os.path.abspath(__file__))

def guardar_archivo(nombre_archivo, lineas):

    ruta_archivo = os.path.join(carpeta, nombre_archivo)

    with open(ruta_archivo, "w", encoding="utf-8") as f:
        f.write("\n".join(lineas) + "\n")

    print("Listo: se generó el archivo", nombre_archivo)



def generar_mul_const(gf,c=0x02):

    matriz=gf.matriz_mul_cte(c)

    lineas=[
        "module gf256_mul_const (",
        "   parameter [7:0] C=8'h02",
        ")""("
        "   input wire [7:0] i_a,",
        "   output reg [7:0] o_p",
        ");"
        "   always @(*) begin",
        "       case(i_a)"
    ]

    for i in range(gf.m):

        terminos = [f"i_a[{j}]" for j in range(gf.m) if matriz[i][j] == 1]

        expr = " ^ ".join(terminos) if terminos else "1'b0"

        lineas.append(f"           assign o_p[{i}] = {expr};")

    lineas.append("endmodule")

    guardar_archivo("gf256_mul_const.v", lineas)


def generar_mul(gf):

    lineas=[
        "module gf256_mul(",
        "   input wire[7:0] i_a,i_b,",
        "   output reg [7:0] o_p",
        ");"
        "   always @(*) begin",
        "       case({i_a,i_b})"
    ]

    for x in range(256):
        for y in range(256):
            p=gf.mul(x,y)
            lineas.append(f"           16'h{x:02X}{y:02X}: o_p = 8'h{p:02X};")

    lineas.extend([
        "           default: o_p = 8'h00;",
        "       endcase",
        "   end",
        "endmodule"
    ])

    guardar_archivo("gf256_mul.v", lineas)



def generar_inv(gf):
    lineas=[
        "module gf256_inv(",
        "   input wire [7:0] i_a,",
        "   output reg [7:0] o_inv",
        ");"
        "   always @(*) begin",
        "       case(i_a)"
    ]

    for x in range(256):
        if x==0:
            inv_x=0              #El inverso de 0 se le asigna 0.
        else:
            inv_x=gf.inv(x)

        lineas.append(f"           8'h{x:02X}: o_inv = 8'h{inv_x:02X};")

    lineas.extend([
        "           default: o_inv = 8'h00;",
        "       endcase",
        "   end",
        "endmodule"
    ])

    guardar_archivo("gf256_inv.v", lineas)


def main():
    pol_pri_gf8_bin="00011101"
    primitivo_gf8=int(pol_pri_gf8_bin,2)
    
    gf8=GF(m=8,p_x=primitivo_gf8)

    generar_inv(gf8)
    generar_mul(gf8)
    generar_mul_const(gf8)
  


if __name__ == "__main__":
    main()