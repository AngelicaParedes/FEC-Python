from GF import *

class ReedSolomon:
    def __init__(self, gf:GF, n:int, k:int, L0:int, elemento_primitivo: int):
        self.gf = gf 
        self.n = n 
        self.k = k
        self.t = (n - k) // 2  # Número máximo de errores corregibles
        self.L0=L0
        self.elemento_primitivo= elemento_primitivo

    
    """
    Raices Prescriptas:     α^(Lo+i) , i=0,1,..., 2t-1

    Si L0=0 => α^i , i=0,1,...,2t-1
    Si L0=1 => α^(Lo+i) i=0,1,...,2t-1  => L0+i= 1,2,..., 2t

    """

    def raiz_prescripta(self) -> tuple[list,list]:
            r=[]
            r_exp=[]

            for i in range (2*self.t):
                r.append(self.gf.pot(self.elemento_primitivo, self.L0+i)) #Calculos los valores enteros 
                r_exp.append(self.gf.buscar_exponente(r[i])) #Calcula los exponentes de alfa

            print("Las raíces prescriptas son:", 
                " ".join(f"\n\t*α^{r_exp[j]} = {r[j]}" 
                for j in range(len(r_exp))))

            return r,r_exp

    

    """
    Generador:
        En la clase GFPoly hay una funcion que calcula el producto de factores
    """

    def generador(self)-> "GFPoly":
        r,_=self.raiz_prescripta()
        g_exp=[]
        
        gx=GFPoly.desde_raices(self.gf,r)
        print(f"Polinomio Generador:  g(x)={gx}")
        print(gx.coeffs)

        for k in range (len(gx.coeffs)):
            g_exp.append(self.gf.buscar_exponente(gx.coeffs[k]))

        print("Los coeficientes g_i son:", 
              " ".join(
                f"\n\t*g_{j} = α^{g_exp[len(g_exp)-j-1]} = {gx.coeffs[len(g_exp)-j-1]}"
                for j in range(len(g_exp))))
        
        return gx



    def codificador(self, msg)-> list[int]:

        nsym = self.n - self.k  # n-k = 16 símbolos de paridad

        if len(msg) != self.k:
            raise ValueError(f"El mensaje debe tener {self.k} símbolos")

        """

        Codificacion sistematica:
        1) Desplazamos el mensaje a la izquierda n-k posiciones (multiplicamos por x^(n-k))
        2) Dividimos el polinomio desplazado por el polinomio generador g(x)
        3) El resto de la división es la paridad, que se agrega al final del mensaje original para formar el código Reed-Solomon

        Nota: Trabajo con polinomios

        """

        # Polinomio desplazado del mensaje (multiplicado por x^(n-k))
        x_msg=GFPoly(self.gf, list(msg)+[0]*nsym)  

        #Polinomio Generador
        poly_g = GFPoly(self.gf, self.generador())  

        #La paridad es el resto de la división del polinomio desplazado del mensaje por el polinomio generador
        _,resto = x_msg.divmod(poly_g) 

        paridad = [0] * (nsym - len(resto.coeffs)) + resto.coeffs

        return list(msg) + paridad   # mensaje + paridad


    def matriz_paridad(self):

        nsym = self.n - self.k
        M = []

        for b in range(8 * self.k):                      # recorre los 224 bits de datos

        #Mensaje de 28 simbolos con solo el bit b de dato en 1
            msg = [0] * self.k
            msg[self.k - 1 - (b // 8)] = 1 << (b % 8) 

        #Paridad de 16 simbolos
            par = self.codificador(msg)[self.k:]         
            par_int = 0

            for s in par:                               #recorre los 16 simbolos de paridad
                par_int = (par_int << 8) | s      # 128 bits, primer símbolo arriba

            M.append([(par_int >> j) & 1 for j in range(8 * nsym)])

        return M



    """
    Calculo de Sindromes:
    """
    def syndrom(self, rx)-> "GFPoly":

        r,r_exp=self.raiz_prescripta()

        sindrome=[]
        sindrome_exp=[]

        poly_rx=GFPoly(self.gf,rx) #Polinomio Recibido

        for j in range (len(r)):
            sindrome.append(poly_rx.eval(r[j]))
            sindrome_exp.append(self.gf.buscar_exponente(sindrome[j]))


        print(f"\nPolinomio Sindrome S(x): {GFPoly(self.gf, sindrome[::-1])}")

        print("Los sindromes son:", 
            " ".join(f"\n\t*S{r_exp[i]} = α^{sindrome_exp[i]} = {sindrome[i]}" 
            for i in range(len(sindrome_exp))))

        return GFPoly(self.gf, sindrome[::-1])



    """
    Búsqueda de Chien:
    """

    def busq_chien(self, sigma: "GFPoly")->tuple[list,list, list]:
        
        alfa=0x02
        raiz_sigma=[] #Raices de sigma
        raiz_sigma_exp=[] #Exponente de alfa
        posicion_alfa_exp=[] # α^j, j es la posicion . Es este vector
        posicion=[] #Vector de las posiciones enteros

        for j in range (self.gf.mask):
            
            alfa_j=self.gf.pot(alfa,j) # α^j , j=0,..., mask
            res=sigma.eval(alfa_j) # σ(α^j) , j=0, ... , mask

            if res==0:
                raiz_sigma.append(alfa_j) # Raices en termino de ENTEROS
                raiz_sigma_exp.append(self.gf.buscar_exponente(alfa_j)) # Exponentes -> α^Exp

                posicion.append(self.gf.inv(alfa_j)) # Posiciones en terminos de ENTEROS
                posicion_alfa_exp.append(self.gf.buscar_exponente(self.gf.inv(alfa_j))) # Exponentes -> α^Exp


        print("\nLas Raices de Sigma (x) son :", 
              " ".join(
                  f"\n\t*α^{raiz_sigma_exp[k]} = {raiz_sigma[k]} "
                  f" => 1/α^{raiz_sigma_exp[k]} = α^{posicion_alfa_exp[k]} = {posicion[k]}"
                  f" => Posicion {posicion_alfa_exp[k]}\n" 
                  for k in range (len(raiz_sigma))))

        return posicion_alfa_exp,posicion, raiz_sigma


    """
    Algoritmo de Forney:
    """

    def forney_error(self, poly_sigma:" GFPoly", poly_z: "GFPoly")-> "GFPoly":

        posicion_alfa_exp, posicion , raiz_sigma= self.busq_chien(poly_sigma)


        poly_sigma_der_formal=poly_sigma.derivada_formal()
        print(f"Derivada formal Sigma'(X) = {poly_sigma_der_formal}\n")

        z_i=[]
        sigma_i=[]
        errores=[]

        for k in range (len(posicion)):
            z_i.append(poly_z.eval(raiz_sigma[k])) # Zo (Xk^(-1))

            sigma_i.append(poly_sigma_der_formal.eval(raiz_sigma[k])) # σ( Xk^(-1) )

            errores.append(self.gf.div(z_i[k], self.gf.mul(sigma_i[k],raiz_sigma[k]))) # e_jk= [Zo (Xk^(-1))] / [ Xk^(-1)  * σ( Xk^(-1) )]

            k+=1

        return self.patron_de_error(posicion_alfa_exp,errores) #Devuelve el polinomio patron de error


    """
    Patron de Error:
    """
    def patron_de_error (self,posicion_alfa_exp,errores) -> "GFPoly":

        patron_error=[0]*self.gf.mask

        for i in range(len(posicion_alfa_exp)):
            patron_error[self.gf.mask-posicion_alfa_exp[i]-1]=errores[i]

        poly_patron_error=GFPoly(self.gf,patron_error)
        print(f"El patron de error es e(x)= {poly_patron_error}\n")

        return poly_patron_error



