from GF import *
from ReedSolomon import ReedSolomon


pol_pri_gf4_bin="0011"
primitivo_gf4=int(pol_pri_gf4_bin,2)

gf4=GF(m=4,p_x=3) 

rs=ReedSolomon(gf4, 15, 9,0,2)
rs_1=ReedSolomon(gf4,15,9,1,2)

rx=ReedSolomon(gf4,15,9,0,2)
#rx_1=ReedSolomon(gf4,15,9,1,2)



a=rs.generador() 
#b=rs_1.generador()

#---------------------------------------Ejericio 7------------------------------------------------
print("\n================== Probando Ejercicio 7 ==================\n")

#Palabra recibida:
rx_coeff=[0x5,0X2,0XD,0x0, 0xA , 0xF, 0X1, 0X7, 0xC, 0XB, 0x1, 0XE,0xE, 0x6,0x4]



a7=rs.syndrom(rx_coeff)

rx_coeff1=[0,3,0,0,0,0,0,8,0, 0,11,0,0,0,]
print("\n\n",GFPoly(gf4,rx_coeff1))
b7=rs_1.syndrom(rx_coeff1)
