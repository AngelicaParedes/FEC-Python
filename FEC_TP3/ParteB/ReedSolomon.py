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
    Raices Prescriptas:    
             α^(Lo+i) , i=0,1,..., 2t-1

    * Si L0=0 => α^i , i=0,1,...,2t-1
    * Si L0=1 => α^(Lo+i) i=0,1,...,2t-1  => L0+i= 1,2,..., 2t

    """
    def raiz_prescripta(self) -> list:
            raices_p=[]

            for i in range (2*self.t):
                raices_p.append(self.gf.pot(self.elemento_primitivo, self.L0+i)) #Calculos los valores enteros 
        
            return raices_p
    

    """
    Polinomio Generador:
        g(X)=∏(x+α^(lo+i)) con i=0,1,...,2t-1 y lo=0
    """

    def generador(self)-> list:
        nsym=self.n-self.k
        raices=self.raiz_prescripta()

        gx=GFPoly.desde_raices(self.gf,raices)

        if gx.grado!= (nsym):
            raise ValueError (f"El grado del polinomio no coincide con n-k={nsym}")
        else:
            return gx.coeffs
        

    """
    Codificacion sistematica:
        1) Desplazamos el mensaje a la izquierda n-k posiciones (multiplicamos por x^(n-k))
        2) Dividimos el polinomio desplazado por el polinomio generador g(x)
        3) El resto de la división es la paridad, que se agrega al final del mensaje original para formar el código Reed-Solomon

     """

    def codificador(self, msg)-> list[int]:

        nsym = self.n - self.k  # n-k = 16 símbolos de paridad

        if len(msg) != self.k:
            raise ValueError(f"El mensaje debe tener {self.k} símbolos")

        # Polinomio desplazado del mensaje (multiplicado por x^(n-k))
        x_msg=GFPoly(self.gf, list(msg)+[0]*nsym)  

        #Polinomio Generador
        poly_g = GFPoly(self.gf, self.generador())  

        print("Polinomio generador:", poly_g.coeffs)
        print("Grado del generador:", poly_g.grado)
        print("Polinomio x_msg:", x_msg.coeffs)

        #La paridad es el resto de la división del polinomio desplazado del mensaje por el polinomio generador
        _,resto = x_msg.divmod(poly_g) 

        paridad = [0] * (nsym - len(resto.coeffs)) + resto.coeffs

        return list(msg) + paridad   # mensaje + paridad


    """
    Matriz Binaria de 224x128
    """

    def matriz_paridad(self):

        nsym = self.n - self.k
        M = []

        for b in range(8 * self.k):               # recorre los 224 bits de datos

        #Mensaje de 28 simbolos con solo el bit b de dato en 1
            msg = [0] * self.k
            msg[self.k - 1 - (b // 8)] = 1 << (b % 8) 

        #Paridad de 16 simbolos
            par = self.codificador(msg)[self.k:]         
            par_int = 0

            for s in par:                         #recorre los 16 simbolos de paridad
                par_int = (par_int << 8) | s      # 128 bits, primer símbolo arriba

            M.append([(par_int >> j) & 1 for j in range(8 * nsym)])

        return M


    def validar_rx (self, rx: list):
            if len(rx)!= self.n:
                raise ValueError (f"La palabra recibida no es de longitud n={self.n}")
        

    """
    1. Calculo de Sindromes:
    """
    def sindrome(self, rx: list):

        # Verifico que la palabra tenga la longitud correcta
        self.validar_rx(rx) 

        #Obtenemos las raices prescriptas
        raices=self.raiz_prescripta()

        sindrome=[]

        #Polinomio de la Palabra Recibida:
        poly_rx=GFPoly(self.gf,rx) 

        for j in range (len(raices)):
            sindrome.append(poly_rx.eval(raices[j]))

        return sindrome[::-1]
       


    """
    2.  Algoritmo de Euclides:
     *Este algoritmo esta definido tanto para errores como para borrados
     * Sindrome: S(x) o Sindrome modificado T(x)

    Obtenemos:
    
     A) Polinomio Localizador de Errores
     B) Polinomio Evaluador
    """
    def euclides(self,sindrome: list, cant_borrados: int = None)-> tuple[list,list]:

        poly_sg=GFPoly(self.gf, sindrome)

        qi=[]           #qi(x)
        zo_i=[]         #Guarda los polinomios Zo^i(x) en cada iteraccion
        sigma_i=[]      #Guarda los polinomios σ^i(x) en cada iteraccion
    
        """
        Iteraccion -1:
                * Zo^(-1)= X^2t
                * σ^(-1)=0
        """
        poly_Zo_m1=GFPoly(self.gf,[1]+[0]*(2*self.t))   #Zo^(-1)=X^2t
        zo_i.append(poly_Zo_m1)         #Guardo en una lista el polinomio
    
        sigma_m1=GFPoly(self.gf,[0])    #σ^(-1)=0
        sigma_i.append(sigma_m1)        #guardo en una lista el polinomio
    
        """
        Iteraccion 0:
            * Zo^(0)= S(x)
            * σ^(0)=1
        """
        i=0 
    
        Zo_0=poly_sg                    #Zo^(0)= S(x) o T(x)
        deg_Zo_p=poly_sg.grado          #Grado de Zo^(0)
        zo_i.append(Zo_0)
            
        sigma_0=GFPoly(self.gf,[1])     #σ^(0)=1
        sigma_i.append(sigma_0)

        if cant_borrados is None or cant_borrados==0:
            limite=self.t                #deg Zo < t
        else:
            limite=self.t+(cant_borrados/2)      #deg Zo < t + ∈/2
        
        """
        Iteraccion i>1:
        """
        while deg_Zo_p >=limite:
    
            #Calculo qi:
            c,_=zo_i[i].divmod(zo_i[i+1])
            qi.append(c) #guardo qi
    
            #Calculo Zo^(i):
            a=qi[i].producto(zo_i[i+1])
            b=zo_i[i].suma(a)
            zo_i.append(b)
    
            deg_Zo_p=b.grado #Grado del polinomio Zo^(i)(X) en i iteraciones
    
            #Calculo σ^(i):
            a1=qi[i].producto(sigma_i[i+1])
            b1=sigma_i[i].suma(a1)
            sigma_i.append(b1)
    
            if deg_Zo_p < limite:
                res=b1.eval(0)
                res1=self.gf.inv(res)

                if res!=1:
                    poly_Zo=b.scale(res1)
                    poly_sigma=b1.scale(res1)
                else:
                    poly_Zo=b
                    poly_sigma=b1
                        
            i=1+i
            
        return poly_Zo.coeffs,poly_sigma.coeffs
    

    """
    3. Búsqueda de Chien:
    """
    def busq_chien(self, sigma: list)->tuple[list, list]:

        poly_sigma= GFPoly(self.gf, sigma)
        
        alfa=0x02               #α 
        raiz_sigma=[]           #Raices de sigma: α^i = ENTERO (guarda el equivalente en Entero) 

        posicion_alfa_exp=[]    # α^j, j es la posicion 

        #for j in range (self.gf.mask):
        
        for j in range (self.gf.mask):
            
            alfa_j=self.gf.pot(alfa,j)      # α^j , j=0,..., mask -> ENTERO
            res=poly_sigma.eval(alfa_j)     # σ(α^j) , j=0, ... , mask 
            
            if res==0:
                posicion=self.gf.buscar_exponente(self.gf.inv(alfa_j))
                """
                Determina la posicion de los errores
                1/α^i => α^(-i)=α^j , j es la posicion del error 

                *Calculo el inverso de 1/α^i = α^(-i) = α^j                
                *Extraigo el exponente de α: α^j, donde j es la posicion

                """
                if 0<=posicion<self.n:
                    raiz_sigma.append(alfa_j)
                    posicion=self.gf.buscar_exponente(self.gf.inv(alfa_j))
                    posicion_alfa_exp.append(posicion)


        return posicion_alfa_exp, raiz_sigma



    """
    4. Algoritmo de Forney:
    """
    def forney_borrados_errores(self, sg_gm: list, zo : list):

        poly_sg=GFPoly(self.gf,sg_gm)    # σ(x) o ψ(x)
        poly_z=GFPoly(self.gf,zo)     # Zo(x)

        posicion_alfa_exp,raiz_sigma=self.busq_chien(sg_gm)
        
        """
        2) Derivada formal de Sigma o Gamma
        """
        poly_der_formal=poly_sg.derivada_formal()
       
    
        z_i=[]
        sg_i=[]
        bor_err=[]
        
        for k in range (len(posicion_alfa_exp)):
            z_i.append(poly_z.eval(raiz_sigma[k])) # Zo (Xk^(-1)) | Zo (Yk^(-1))
        
            sg_i.append(poly_der_formal.eval(raiz_sigma[k])) # σ( Xk^(-1) ) | ψ( Yk^(-1) )
        
            if self.L0==1:
                    bor_err.append(self.gf.div(z_i[k], sg_i[k])) # Xjk o y_jk= [Zo (Yk^(-1))] /  σ( Xk^(-1) )]
            else:
                if self.L0==0:
                    
                    bor_err.append(self.gf.div(z_i[k], self.gf.mul(sg_i[k],raiz_sigma[k]))) # x_jk o y_jk= [Zo (Xk^(-1))] / [ Xk^(-1)  * σ( Xk^(-1) )]  
                else:
                    bor_err.append(self.gf.div(z_i[k], self.gf.mul(sg_i[k],raiz_sigma[k]))) # b_jk o e_jk= [Zo (Xk^(-1))] / [ Xk^(L0-1)  * σ( Xk^(-1) )]
    
            k+=1

        #Creacion del patron de error:
        patron_error=[0]*self.n
        
        for i in range(len(posicion_alfa_exp)):
            patron_error[self.n-posicion_alfa_exp[i]-1]=bor_err[i]

        return patron_error



    """
    ======================= BORRADOS ===========================
    
    """

    """
    1. Posiciones a Enteros:
    ¿Que hace?
    * Se conoce la posicion de los borrados j
    * La escribimos en terminos de alfa: Yj = α^j
    * Necesitamos su equivalencia en numero entero
    """
    def posiciones_a_enteros(self,posicion_borrado:list[int])-> list[int]:
        entero=[]
        for i in range (len(posicion_borrado)):
            entero.append(self.gf.buscar_entero(posicion_borrado[i]))
        return entero
    
    """
    2. Polinomio Localizador de borrados:
    """

    def localizador_borrados(self,posicion_borrado: list):

        #Transformo las posiciones j en α^j=ENTERO:
        posicion_borrado_entero=self.posiciones_a_enteros(posicion_borrado)

        #Calcula el producto ∏(Yl*x + 1)
        poly_loc_b=GFPoly.factor_x(self.gf,posicion_borrado_entero) 

        return poly_loc_b.coeffs


    """
    3. Sindrome Modificado:
        T(x) = Γ(x) * S(x)
    """
    def sindrome_mod(self, sindrome: list, loc_borrados:list):

        poly_sindrome=GFPoly(self.gf, sindrome)
        poly_loc_borrados= GFPoly(self.gf,loc_borrados)

        a=poly_sindrome.producto(poly_loc_borrados)

        T = a.coeffs[-2*self.t:]
        
        return T

    """
    4.Polinomio Localizador Combinado:
        Localizador total de Errores y Borrados
    """
    def localizador_comb(self,sigma: list, Loc_borrados: list):
        poly_sigma=GFPoly(self.gf,sigma)
        poly_loc=GFPoly(self.gf,Loc_borrados)

        gamma=poly_loc.producto(poly_sigma)

        return gamma.coeffs


    """
    5. Clasificacion de borrados y errores
    """
    def clasificacion(self, patron_de_error: list, posicion_de_borrados:list):

        b=[]
        posicion_e=[]
        e=[]

        for k,c in enumerate(reversed(patron_de_error)):
            if c!=0:
                if k in posicion_de_borrados:
                    b.append(c)
                else:
                    posicion_e.append(k)
                    e.append(c)

        print("\n ==== CLASIFICACION DE BORRADOS Y ERRORES ==== ")
        print("Errores:", " ".join(
            f"\n\t* e_{posicion_e[j]}= α^{self.gf.buscar_exponente(a)} = {a}"
            f" | Error " for j,a in enumerate(e)))
        
        print("Borrados:", " ".join(
                    f"\n\t* b_{posicion_de_borrados[j]}= α^{self.gf.buscar_exponente(a)} = {a}"
                    f" | Borrado " for j,a in enumerate(b)))
       


    """
    ====================== DECODIFICADOR ================================
    """
     
    def decodificador(self,rx:list,posiciones_borrados: list = None): 

        self.validar_rx(rx)

        poly_rx=GFPoly(self.gf,rx)
    
        """
        1. SINDROMES:
        """
        sindrome=self.sindrome(rx)
       
        if all(s==0 for s in sindrome):
            msg=rx[:self.k]
            print("\nLa palabra recibida llego BIEN!")
            return msg, [0]*self.n,False, False

        """
        2. TRATAMIENTO DE ERRORES Y BORRADOS
        """

        #Errores (unicamente)
        if posiciones_borrados is None:

            #Algoritmo de Euclides
            zo,sigma=self.euclides(sindrome,None)

            poly_sigma=GFPoly(self.gf, sigma)

            # deg σ > t
            if poly_sigma.grado>self.t:      
                print("\nRECHAZADO: grado sigma superior a t")
                return None, None, False, True
            
            #Busqueda de Chien
            _,raiz_sigma=self.busq_chien(sigma)

            # deg σ ≠ ν
            if poly_sigma.grado!= len(raiz_sigma):
                print("\nRECHAZADO: cantidad de raíces diferente al grado")
                return None, None, False, True

            #Raices repetidas:
            if len(raiz_sigma) != len(set(raiz_sigma)):
                print("\nRECHAZADO: raíces repetidas")
                return None, None, False, True

            #Forney:
            patron_de_error=self.forney_borrados_errores(sigma,zo)

        else:
            #Polinomio Localizador de Borrados
            loc_borrados=self.localizador_borrados(posiciones_borrados)

            #Polinomio Sindrome Modificado
            sindrome_mod=self.sindrome_mod(sindrome,loc_borrados)

            #Algoritmo de Euclides
            zo,sigma=self.euclides(sindrome_mod,len(posiciones_borrados))

            poly_sigma=GFPoly(self.gf, sigma)

            # deg σ > t
            if poly_sigma.grado>self.t:
                return None, None, False, True

            #Busqueda de Chien
            _,raiz_sigma=self.busq_chien(sigma)

            # deg σ ≠ ν
            if poly_sigma.grado!= len(raiz_sigma):
                return None, None, False, True
            
            #Raices repetidas:
            if len(raiz_sigma) != len(set(raiz_sigma)):
                return None, None, False, True

            b_e=(2*poly_sigma.grado) + len(posiciones_borrados)         # 2*ν + ∈

            # 2*ν + ∈ > t
            if b_e> (2*self.t):
                return None, None, False, True

            #Polinomio Localizador Combinado:
            gamma=self.localizador_comb(sigma, loc_borrados)

            #Forney:
            patron_de_error=self.forney_borrados_errores(gamma,zo)


        """
        3. CORRECCION:
        """
        poly_patron=GFPoly(self.gf,patron_de_error)

        #Mensaje Decodificado
        msg_deco=poly_rx.suma(poly_patron)

        rx_deco=[0]*(self.n-len(msg_deco.coeffs))+msg_deco.coeffs
       
        if any(s != 0 for s in self.sindrome(rx_deco)):
            return None, None, False, True

        msg=rx_deco[:self.k]
        
        return msg ,patron_de_error, True, False
