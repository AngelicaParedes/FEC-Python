from GF import *
from ReedSolomon import *


def prueba_Ej5 ():
    print("\n================== Probando Ejercicio 5 ==================\n")
    """
    Cuerpo de Galois 2^8
    Polinomio primitivo: 
        P(x) = X^8+X^4+1 -> bin: 1|00011101 -> dec=17 (sin el término X^m)
    """
    #Polinomio primitivo
    pol_pri_gf8_bin="00011101"                  
    primitivo_gf8=int(pol_pri_gf8_bin,2)

    #Campo de Galois:
    gf8=GF(m=8,p_x=primitivo_gf8) 
    print (f"-----------Cuerpo de Galois (2^{gf8.m})-----------")
    print(f"""Polinomio primitivo: 
            P(x) = X^8+X^4+X^3+X^2+1 
            p={gf8.p_x} (binario:{bin(gf8.p_x)}) sin el termino x^{gf8.m}""")
    
    print(f"Los elementos van de 0 a {gf8.mask}\n")

    
    """
    Cuerpo de Galois 2^4
    Polinomio primitivo: 
        P(x)=X^4+X+1 -> bin:1|0011 -> dec=3 (sin el término X^m)
    """
    pol_pri_gf4_bin="0011"
    primitivo_gf4=int(pol_pri_gf4_bin,2)
    
    gf4=GF(m=4,p_x=primitivo_gf4) 
    print (f"-----------Cuerpo de Galois (2^{gf4.m})-----------")
    print (f"""Polinomio primitivo: 
           P(x)=X^4+X+1 
           p={gf4.p_x} (binario:{bin(gf4.p_x)}) sin el termino x^{gf4.m}""")
    
    print(f"Los elementos van de 0 a {gf4.mask}\n")


    """
    1) Verificación de que la función orden_de_elemento() me devuelva el orden de los elementos
    
    2) Verificación de que alfa es de orden 2^m-1 en ambos cuerpos de Galois
    
    """
    #Verificacion 1:
    print("\n1)Verificación de que la función orden_de_elemento() me devuelva el orden de los elementos:\n")
    
    alfa_5_bin="0110" #alfa^5
    alfa_5=int(alfa_5_bin,2)
    
    print(f"Para el cuerpo de Galois GF(2^{gf4.m}):")
    print(f"\tEl orden de elemento α^5=α^2 +α : {gf4.orden_de_elemento(alfa_5)}\n")
    
    #Verificación 2:
    print("2)Verificación de que α es de orden 2^m-1 en ambos cuerpos de Galois:\n")
    
    print (f"-----------Cuerpo de Galois (2^{gf8.m})-----------")
    print(f"\tOrden de elemento α: {gf8.orden_de_elemento(2)}\n")
    
    
    print (f"-----------Cuerpo de Galois (2^{gf4.m})-----------")
    print(f"\tOrden de elemento α: {gf4.orden_de_elemento(2)}\n")


    """    
    Derivada formal de polinomios sobre GF(2^m)
    """
    print(f"\nPruebas de la derivada formal de polinomios en GF(2^{gf4.m}):\n")
    F=[1,13,1]  
    G=[15,3,1]   
    H=[3,2,1]
    K=[1,1,0,1,1]
    
    poly1=GFPoly(gf4,F)
    poly2=GFPoly(gf4,G)
    poly3=GFPoly(gf4,H)
    poly4=GFPoly(gf4,K)
    
    derivada_poly1 = poly1.derivada_formal()
    print(f"F'(X)= {poly1} \nSu derivada formal es: {derivada_poly1}")
    
    derivada_poly2 = poly2.derivada_formal()
    print(f"\nG'(X)= {poly2} \nSu derivada formal es: {derivada_poly2}")
    
    derivada_poly3 = poly3.derivada_formal()
    print(f"\nH'(X)= {poly3} \nSu derivada formal es: {derivada_poly3}")
    
    derivada_poly4 = poly4.derivada_formal()
    print(f"\nK'(X)= {poly4} \nSu derivada formal es: {derivada_poly4}")

    


    """
    Matriz Binaria de 8x8 que realiza la multiplicacion por c, para c cualquiera
    """
    c1=0x01
    c2=0x02
    c3=0x04

    M1=gf8.matriz_mul_cte(c1)
    M2=gf8.matriz_mul_cte(c2)
    M3=gf8.matriz_mul_cte(c3)

    print(f"\n\nc={c1} * Matriz 8x8")
    for i,fila in enumerate(M1):
        print(f"y[{i}]",fila)

    print(f"\n\nc={c2} * Matriz 8x8")
    for i,fila in enumerate(M2):
        print(f"y[{i}]",fila)

    print(f"\n\nc={c3} * Matriz 8x8")
    for i,fila in enumerate(M3):
        print(f"y[{i}]",fila)



"""
Pruebas del Ejercicio 6
"""

def prueba_Ej6():
    print("\n================== Probando Ejercicio 6 ==================\n")
    pol_pri_gf8_bin="00011101"
    primitivo_gf8=int(pol_pri_gf8_bin,2)
    gf8=GF(m=8,p_x=primitivo_gf8) 

    """
    Reed Solomon:
        gf8: GF(2^8)
        n: 44
        k: 28
        L0: 0
        Elemento primitivo: 02 ≡ α
    """

    rs=ReedSolomon(gf8,44, 28,0,2)
    
    """
    1) Construccion del polinomio generador del código Reed-Solomon (44,28) sobre GF(2^8)
    
    """
    print(f"▷ Código Reed-Solomon ({rs.n}, {rs.k}) sobre GF(2^{gf8.m})")
    print(f"t={rs.t} , L0={rs.L0} , Elemento primitivo : {rs.elemento_primitivo} = α^{gf8.buscar_exponente(rs.elemento_primitivo)}")

    #Raices del Generador:
    raices_prescriptas=rs.raiz_prescripta() 

    print("\n1. Las raíces prescriptas son:")
    for c in raices_prescriptas:
          print (f"\t*α^{gf8.buscar_exponente(c)} = {c}")

    #Generador:
    gx_coeffs= rs.generador()

    print(f"\n2. Coeficientes del generador(hexadecimal): \n\t", 
          " ".join(f"{c:02X}" for c in gx_coeffs))

    print(f"\n▷ El Polinomio Generador es: \n\tg(X)={GFPoly(gf8,gx_coeffs)}")
    print("\n▷ Los coeficientes g_i expresados como potencias de alfa:", 
        " ".join(f"\n\t*g_{j} = α^{gf8.buscar_exponente(c)} = {c:02X}"
        for j, c in enumerate(reversed(gx_coeffs))))

   

    """
     2) Comparación con el polinomio generador del Anexo A (comparamos los exponentes de los α) 

     
    Anexo A (x)= α^0 x^16 + α^120 x^15 + α^104 x^14 + α^107 x^13 + α^109 x^12 + α^102 x^11 + α^161 x^10 + α^76 x^9 
                + α^3 x^8 + α^91 x^7 + α^191 x^6 + α^147 x^5 + α^169 x^4 + α^182 x^3 + α^194 x^2 + α^225 x + α^120
    
                
    El polinomio generador del Anexo A en terminos de enteros:
    
    Anexo A (x)= 1 x^16 + 59 x^15 + 13 x^14 + 104 x^13 + 189 x^12 + 68 x^11 + 209 x^10 + 30 x^9
                + 8 x^8 + 163 x^7 + 65 x^6 + 41 x^5 + 229 x^4 + 98 x^3 + 50 x^2 + 36 x + 59
    
    """
    
    #Exponente de los α del polinomio generador del Anexo A
    anexoA_exp=[0,120,104,107,109,102,161,76,3,
                91,191,147,169,182,194,225,120] 
    
    #Coeficientes del polinomio generador del Anexo A en terminos de enteros
    anexoA_coeffs= []
    for k in range (len(anexoA_exp)):
        anexoA_coeffs.append(gf8.buscar_entero(anexoA_exp[k]))

    print(f"\n3. Coeficientes del polinomio del Anexo A(hexadecimal): \n\t", 
              " ".join(f"{c:02X}" for c in gx_coeffs))
    print(f"\n▷ Polinomio generador del Anexo A: \n\tP_anexoA(x)= {GFPoly(gf8, anexoA_coeffs)}\n")
    
    
    #2) Comparación:
    print(f"\n4. ¿El polinomio generador obtenido es igual al polinomio generador del Anexo A?")

    if len(anexoA_coeffs) != len(gx_coeffs):
        print("¡Hay algun error en el polinomio generador!\n No son iguales")
    else:
        if anexoA_coeffs != gx_coeffs:
            print("¡Hay algun error en el polinomio generador!\n No son iguales")   
        else:
            print(f"Si, el polinomio generador calculado coincide con el polinomio generador del Anexo A")


    
    """
    Codificación de un mensaje de 28 símbolos en GF(2^8) usando el código Reed-Solomon (44,28)
    """
    #Mensaje:
    mensaje=[ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07,
             0x08, 0x09, 0x0A, 0x0B, 0x0C, 0x0D, 0x0E, 0x0F,
             0x10, 0x11, 0x12, 0x13, 0x14, 0x15, 0x16, 0x17,
             0x18, 0x19, 0x1A, 0x1B ]
    
    print(f"\n\n▷ Mensaje: \n\t", " ".join(f"{c:02X}" for c in mensaje[:28]))
    
    #Codeword
    codeword=rs.codificador(mensaje)

    print(f"\n1. Codeword: \n\t", " ".join(f"{c:02X}" for c in codeword[:]))
    
    print("\n2. Paridad Obtenida: \n\t"," ".join(f"{c:02X}" for c in codeword[28:]))


    #Comparación de la paridad obtenida con la paridad esperada
    
    #Paridad Esperada (del TP3):
    paridad_esperada=[ 0XE8, 0X9B, 0XBB, 0X6A, 0X6F, 0X00, 0X3E, 0X3E,
                      0XC9, 0X7B, 0XC7, 0X1E, 0X8E, 0X75, 0X65, 0X38]
    
    print("\n3. Paridad Esperada del TP3:\n\t", " ".join(f"{c:02X}" for c in paridad_esperada))
    
    #Comparación:
    print("\n¿La paridad obtenida coincide con la paridad esperada?")

    if len(codeword[28:]) != len(paridad_esperada):
        print("""Hay un error en la paridad de la codeword,
                hay menos elementos en la codeword""")
    else:
        if codeword[28:] != paridad_esperada:
            print("Hay un error en la paridad de la codeword, un elemento no coincide")
        else:
            print("* Si, la paridad obtenida coincide con la paridad esperada.\n")
    

    """
    Matriz Binaria de 224x128:
    """
    M=rs.matriz_paridad()

    unos=sum(sum(fila) for fila in M)
    xors=sum(max(sum(M[b][j] for b in range (len (M)))-1,0) for j in range (len(M[0])))

    print("\n▷ Matriz Binaria 224x128")
    print(f"1. Tamaño de la matriz generada: {len (M)} x {len(M[0])}")
    print(f"2. Cantidad de 1s: {unos} ({100*unos/(len(M)*len(M[0])):.1f}% del total)")
    print(f"3. XOR de 2 entradas sin compartir terminos: {xors} \n")
    


def prueba_Ej7():
    print("\n================== Probando Ejercicio 7 ==================\n")
    
    pol_pri_gf8_bin="00011101"
    primitivo_gf8=int(pol_pri_gf8_bin,2)
    gf8=GF(m=8,p_x=primitivo_gf8) 

    rs=ReedSolomon(gf8,44, 28,0,2)

    """
    Mensaje del Ejercicio 6, 
        A) Sin Errores
        B) Con dos errores en la posicion 17 y 10
        C) Con dos errores en la posicion 17 y 10, y dos borrados en las posiciones 5 y 12
    """

    #A) Sin Errores:
    rx=[ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09,
         0x0A, 0x0B, 0x0C, 0x0D, 0x0E, 0x0F,0x10, 0x11, 0x12, 0x13, 
         0x14, 0x15, 0x16, 0x17,0x18, 0x19, 0x1A, 0x1B, 0XE8, 0X9B,
         0XBB, 0X6A, 0X6F, 0X00, 0X3E, 0X3E,0XC9, 0X7B, 0XC7, 0X1E, 
         0X8E, 0X75, 0X65, 0X38]

    """
    1. Calculo de Sindromes:
    """
    sindrome=rs.sindrome(rx)
    
    print(f"▷ Polinomio Sindrome: \n\tS(x)={GFPoly(gf8, sindrome)}")
    print("\nLos sindromes son:", 
            " ".join(f"\n\t*S{i} = α^{gf8.buscar_exponente(c)} = {c}" 
            for i,c in enumerate(reversed(sindrome))))

    msg, patron, correccion, no_corregible= rs.decodificador(rx)

    
    if correccion:
        print("\nLa palabra recibida presento errores!")
        print("PALABRA RECIBIDA CORREGIDA")
        
    if no_corregible:
        print("NO_CORREGIBLE: La palabra recibida no se puede corregir")
        print("Presento algun problema de capacidad de correccion")

    print(f"\n▷ El patron de error es e(x)= {GFPoly(gf8,patron)}")
    print("\nLos coeficientes del patron de error son:",
            " ".join(f"\n\t *e_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(patron)) if c!=0))
        
    print("\n========== MENSAJE DECODIFICADO =========")
    print(f"\n▷ El mensaje decodificado es: \nm(x)= {GFPoly(gf8,msg)}")
    print("\nLos coeficientes son:",
            " ".join(f"\n\t *m_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(msg))))

    

    #B) Con dos errores en las posiciones 17 y 10

    print("\n\n================== CON DOS ERRORES ==================")
    rx1=[ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09,
         0x0A, 0x0B, 0x0C, 0x0D, 0x0E, 0x0F,0x10, 0x11, 0x12, 0x13, 
         0x14, 0x15, 0x16, 0x17,0x18, 0x19, 0x1B, 0x1B, 0XE8, 0X9B,
         0XBB, 0X6A, 0X6F, 0X05, 0X3E, 0X3E,0XC9, 0X7B, 0XC7, 0X1E, 
         0X8E, 0X75, 0X65, 0X38]
    
         
    """
    1. Calculo de Sindromes:
    """
    sindrome1=rs.sindrome(rx1)

    print(f"\n▷ Polinomio Sindrome: \n\tS(x)={GFPoly(gf8, sindrome1)}")
    print("\nLos sindromes son:", 
            " ".join(f"\n\t*S{i} = α^{gf8.buscar_exponente(c)} = {c}" 
            for i,c in enumerate(reversed(sindrome1))))

    """
    2. Algoritmo de Euclides:
        * Polinomio Localizador de Errores
        * Polinomio Evaluador de Errores
    """
    zo1, sigma1= rs.euclides(sindrome1)

    print(f"\n▷ Polinomio Localizador de Errores: \n\tSigma(x)={GFPoly(gf8, sigma1)}")
    print("\nLos coeficiente σ_i son:",
            " ".join (f"\n\tσ_{j} = α^{gf8.buscar_exponente(c)} = {c} "
            for j,c in enumerate(reversed(sigma1))))
    
    print(f"\n▷ Polinomio Evaluador de Errores: \n\tZo(x)={GFPoly(gf8,zo1)}")
    print("\nLos coeficiente Zo_i son:",
            " ".join (f"\n\t Zo_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(zo1))))


    """
    3. Busqueda de Chien:
    """
    posicion_alfa_exp1,raiz_sigma1= rs.busq_chien(sigma1)

    print("\n▷ Las Raices de Sigma (x) son :", 
        " ".join(f"\n\t*α^{gf8.buscar_exponente(c)} = {c} " 
        for c in raiz_sigma1))
                
    print("\n▷ Determinamos las posiciones: ", 
            " ".join (
            f"\n\t * 1/α^{gf8.buscar_exponente(raiz_sigma1[k])} = α^{c} "
            f"=> Posicion {posicion_alfa_exp1[k]}" 
            for k,c in enumerate(posicion_alfa_exp1)))

    """
    4. Forney:
    """
    patron_de_error1= rs.forney_borrados_errores (sigma1, zo1)

    print(f"\n▷ El patron de error es e(x)= {GFPoly(gf8,patron_de_error1)}")
    print("\nLos coeficientes del patron de error son:",
            " ".join(f"\n\t *e_{j} = α^{gf8.buscar_exponente(c)} = {c}"
          for j,c in enumerate(reversed(patron_de_error1)) if c!=0))

    """
    5. Decodificador
    """
    msg1, patron1, correccion1, no_corregible1= rs.decodificador(rx1)

    if correccion1:
        print("\nLa palabra recibida presento errores!")
        print("PALABRA RECIBIDA CORREGIDA")
    
    if no_corregible1:
        print("NO_CORREGIBLE: La palabra recibida no se puede corregir")
        print("Presento algun problema de capacidad de correccion")

    
    print("\n========== MENSAJE DECODIFICADO =========")
    print(f"\n▷ El mensaje decodificado es: \nm(x)= {GFPoly(gf8,msg1)}")
    print("\nLos coeficientes son:",
            " ".join(f"\n\t *m_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(msg1))))
    


    #========================= BORRADOS ============================

    #C) Borrados en las posiciones 5 y 12
    print("\n========================= BORRADOS ============================")

    rx2=[ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09,
          0x0A, 0x0B, 0x0C, 0x0D, 0x0E, 0x0F,0x10, 0x11, 0x12, 0x13, 
          0x14, 0x15, 0x16, 0x17,0x18, 0x19, 0x1B, 0x1B, 0XE8, 0X9B,
          0XBB, 0X00, 0X6F, 0X05, 0X3E, 0X3E,0XC9, 0X7B, 0X00, 0X1E, 
          0X8E, 0X75, 0X65, 0X38]
    
    posiciones_borrados=[5,12]

    """
    1. Calculo de Sindromes:
    """
    sindrome2=rs.sindrome(rx2)
        
    print(f"\n1. Polinomio Sindrome: \n\tS(x)={GFPoly(gf8, sindrome2)}")
    print("\n▷ Los sindromes son:", 
            " ".join(f"\n\t*S{i} = α^{gf8.buscar_exponente(c)} = {c}" 
            for i,c in enumerate(reversed(sindrome2))))

    """
    2. Polinomio Localizador de Borrados:
    """

    loc_borrados=rs.localizador_borrados(posiciones_borrados)
    print(f"\n2. Polinomio Localizador de borrados: \n\tΓ(x)={GFPoly(gf8,loc_borrados)}")
    print("\n▷ Los coeficientes son:", 
          " ". join(f"\n\tΓ_{j} = α^{gf8.buscar_exponente(c)} = {c}" 
            for j,c in enumerate(reversed(loc_borrados))))
    
    """
    3. Sindrome Modificado:
    """
    
    sindrome_modificado=rs.sindrome_mod(sindrome2,loc_borrados)

    print(f"\n3. Polinomio Sindrome Modificado: \n\tS(x)={GFPoly(gf8, sindrome_modificado)}")
    print("\n▷ Los coeficientes son:", 
                " ".join(f"\n\t*T{i} = α^{gf8.buscar_exponente(c)} = {c}" 
                for i,c in enumerate(reversed(sindrome_modificado))))
    

    """
    4. Algoritmo de Euclides:
        #* Polinomio Localizador de Errores
        #* Polinomio Evaluador de Errores
    """
    
    zo2, sigma2= rs.euclides(sindrome_modificado,2)
    
    print(f"\n4. Polinomio Localizador de Errores: \n\tSigma(x)={GFPoly(gf8, sigma2)}")
    print("\n▷ Los coeficiente σ_i son:",
            " ".join (f"\n\tσ{j} = α^{gf8.buscar_exponente(c)} = {c} "
            for j,c in enumerate(reversed(sigma2))))
        
    print(f"\n5. Polinomio Evaluador de Errores: \n\tZo(x)={GFPoly(gf8,zo2)}")
    print("\n▷ Los coeficiente Zo_i son:",
            " ".join (
            f"\n\t Zo_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(zo2))))
    
    
    """
    5. Busqueda de Chien:
    """
    
    posicion_alfa_exp2,raiz_sigma2= rs.busq_chien(sigma2)
    
    print("\n6. Las Raices de Sigma (x) son :", 
        " ".join( f"\n\t*α^{gf8.buscar_exponente(c)} = {c} " 
        for c in raiz_sigma2))
                    
    print("\n7. Determinamos las posiciones: ", 
            " ".join (
            f"\n\t * 1/α^{gf8.buscar_exponente(raiz_sigma2[k])} = α^{c} "
            f"=> Posicion {posicion_alfa_exp2[k]}" 
            for k,c in enumerate(posicion_alfa_exp2)))
    
    """
    6. Polinomio Localizador Combinado:
    """
    
    gamma=rs.localizador_comb(sigma2,loc_borrados)
    print(f"\n8. Polinomio Localizador combinado es: \n\tψ(x)={GFPoly(gf8,gamma)}")
    print("\n▷ Los coeficientes son:",
          " ".join(
            f"\n\t* ψ_{j} = α^{gf8.buscar_exponente(c)} = {c}" 
             for j,c in enumerate(reversed(gamma))))

    
    """
    # 7. Forney:
    """
    patron_de_error= rs.forney_borrados_errores (gamma, zo2)
    
    print(f"\n9. El patron de error es e(x)= {GFPoly(gf8,patron_de_error)}")
    print("\n▷ Los coeficientes del patron de error son:",
            " ".join(f"\n\t *e_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(patron_de_error)) if c!=0))
    
    """
    8. Clasificacion de borrados y errores:
    """
    rs.clasificacion(patron_de_error,posiciones_borrados)

    """
    9. Decodificador
    """
    
    msg2, patron2, correccion2, no_corregible2= rs.decodificador(rx2,posiciones_borrados)

    if correccion2:
        print("\nLa palabra recibida presento errores!")
        print("PALABRA RECIBIDA CORREGIDA")
        
    if no_corregible2:
        print("\nLa palabra recibida no se puede corregir")
        print("Presento algun problema de capacidad de correccion")

    print("\n========== MENSAJE DECODIFICADO =========")
    print(f"\n▷ El mensaje decodificado es: \nm(x)= {GFPoly(gf8,msg2)}")
    print("Los coeficientes son:",
           " ".join(f"\n\t *m_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(msg2))))

    # ================ MAS DE 8 ERRORES =====================

    print("\n ========================= MAS DE 8 ERRORES =======================")

    #D) Con mas de 8 errores:
    rx3=[ 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09,
              0x0A, 0x0B, 0x0C, 0x0D, 0x0E, 0x0F,0x10, 0x11, 0x12, 0x13, 
              0x13, 0x14, 0x15, 0x17,0x18, 0x19, 0x1B, 0x1B, 0XE8, 0X9B,
              0X1B, 0X07, 0X6F, 0X05, 0XE0, 0X3E,0XC9, 0X7B, 0X06, 0X1E, 
              0X8E, 0X75, 0X65, 0X38]
    
    msg3, patron3, correccion3, no_corregible3= rs.decodificador(rx3)

    if correccion3:
        print("\nLa palabra recibida presento errores!")
        print("PALABRA RECIBIDA CORREGIDA")
            
    if no_corregible3:
        print("\nNO_CORREGIBLE: La palabra recibida no se puede corregir")
        print("Presento algun problema de capacidad de correccion")
        
    print(f"\n9. El patron de error es e(x)= {GFPoly(gf8,patron3) if patron3 is not None else 'No disponible'}")
    if patron3 is not None:
        print("\n▷ Los coeficientes del patron de error son:",
            " ".join(f"\n\t *e_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(patron3)) if c!=0 ))
    else:
        print("\n▷ No se dispone de los coeficientes ")
    
    print("\n========== MENSAJE DECODIFICADO =========")
    print(f"\n▷ El mensaje decodificado es: \nm(x)= {GFPoly(gf8,msg3) if msg3 is not None else 'No disponible'}")
    if msg3 is not None:
         print("Los coeficientes son:",
            " ".join(f"\n\t *m_{j} = α^{gf8.buscar_exponente(c)} = {c}"
            for j,c in enumerate(reversed(msg3))))
    else:
        print("\n▷ No se dispone de los coeficientes del mensaje")


def generar_vectores_prueba_rtl(rs,nombre_archivo="vectores_prueba_rtl.txt"):

    # mensajes de prueba (28 símbolos cada uno)
    mensajes_test = [[0x00] * 28,
                     list(range(28)),     # Ejercicio 6
                     [0xFF] * 28,
                     [(7 * i + 3) % 256 for i in range(28)],
                     [(29 * i + 11) % 256 for i in range(28)]]

    # cada caso = {posición: valor del error}; la posición i es el coeficiente de x^i
    casos = {
        1: {},                                                        # sin errores
        2: {17: 0x5A},                                                # 1 error
        3: {0: 0x01, 43: 0xFF},                                       # errores en los extremos
        4: {1: 0x11, 6: 0x22, 12: 0x33, 19: 0x44,
            25: 0x55, 31: 0x66, 38: 0x77, 42: 0x88},                  # 8 errores (máxima capacidad)
        5: {1: 0x11, 3: 0x99, 6: 0x22, 12: 0x33, 19: 0x44,
            25: 0x55, 31: 0x66, 38: 0x77, 42: 0x88},                  # 9 errores (no corregible)
        6: {0: 0x0A, 3: 0x0B, 7: 0x0C, 15: 0x0D},                     # 4 errores solo en la paridad
    }

    vectores = []
    for msg in mensajes_test:

        cw = rs.codificador(msg)        #Codificador

        for caso, errores in casos.items():

            rx = list(cw)

            for pos, valor in errores.items():
                rx[43 - pos] ^= valor                                 # inyecto el error

            S = rs.sindrome(rx)         #Sindrome

            m, patron, corregido, no_corregible = rs.decodificador(rx)      #Decodificador


            if no_corregible:
                lam = om = err_dec = msg_dec = "-"                    # no importan
            else:

                if all(s==0 for s in S):                                     # sin errores: λ = 1, ω = 0
                    lam, om = hex_lista([0] * 8 + [1]), hex_lista([0] * 8)
                else:
                    zo, sigma = rs.euclides(S, 0)

                    lam, om = hex_lista(a_lista(sigma, 9)), hex_lista(a_lista(zo, 8))

                err_dec, msg_dec = hex_lista(patron), hex_lista(m)
           
            vectores.append((hex_lista(rx), msg_dec, err_dec,
                             hex_lista(S), lam, om,
                             int(corregido), int(no_corregible), caso))

    import os

    carpeta = os.path.dirname(os.path.abspath(__file__))
    ruta_archivo = os.path.join(carpeta, "vectores_prueba_rtl.txt")

    with open(ruta_archivo, "w") as archivo:
    #with open(nombre_archivo, "w") as f:

        archivo.write("# formato: rx_352b_hex msg_224b_hex err_352b_hex syn_128b_hex lambda_72b_hex omega_64b_hex "
                "corregido no_corregible caso\n")
        
        for rx, msg, err, syn, lam, om, c, u, caso in vectores:

            archivo.write(f"{rx} {msg} {err} {syn} {lam} {om} {c} {u} {caso}\n")

    print(f"   -> generado el archivo '{nombre_archivo}' con {len(vectores)} vectores para RTL OK\n")


def hex_lista(simbolos):                       # mayor grado primero, 2 dígitos por símbolo
    return "".join(f"{s:02X}" for s in simbolos)

def a_lista(poly, largo):                      # GFPoly -> lista de 'largo' coeficientes
    return [0] * (largo - len(poly)) + poly


if __name__=="__main__":
    #prueba_Ej5()
    #prueba_Ej6()
    #prueba_Ej7()


    pol_pri_gf8_bin="00011101"
    primitivo_gf8=int(pol_pri_gf8_bin,2)
    gf8=GF(m=8,p_x=primitivo_gf8) 
    rs=ReedSolomon(gf8,44, 28,0,2)
    generar_vectores_prueba_rtl(rs)
    