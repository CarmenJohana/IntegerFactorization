import random
from typing import Tuple, Optional

class Fermat_Test_Strong :
    @classmethod
    def _pow_repeated_squaring_mod(cls, a, n, m):
        """
        Implementación Algoritmo 4.8
        Computa a^n mod m usando el algoritmo de exponenciación binaria.
        """
        if m == 0:
            raise ValueError("Módulo diferente de 0.")
        a %= m
        if n < 0:
            raise ValueError("No se manejan exponentes negativos.")
        if n == 0:
            return 1 % m

        res = a
        for bit in bin(n)[3:]:
            res = (res * res) % m
            if bit == '1':
                res = (res * a) % m
        return res

    @classmethod
    def fermat_test_strong(cls, N: int, a=0) -> str | int :
        """
        Implementación Algoritmo 18.5
        """

        if N < 3 :
            return "Posiblemente Primo"
        
        if N % 2 == 0 :
            return "Compuesto"

        if a == 0 :
            a = random.randint(2, N-2)
        d = gcd(a, N)

        if d > 1 :
            return d        # Divisor propio
        
        v = 0
        m = N - 1
        while m % 2 == 0 :
            m = m // 2
            v += 1

        """
        Pow implementa el algoritmo de exponenciación binaria.
        """
        # b = [pow(a, m, N)]
        b = [cls._pow_repeated_squaring_mod(a, m, N)]
        if b[0] == 1:
            return "Posiblemente Primo"
        
        for _ in range(v) :
            #b.append(pow(b[-1], 2, N))
            b.append(cls._pow_repeated_squaring_mod(b[-1], 2, N))
        
        if b[-1] != 1 :
            return "Compuesto"
        
        j = None
        for i in range(v) :
            if b[i + 1] == 1 :
                j = i
                break

        g = gcd(b[j] + 1, N)

        if g == 1 or g == N :
            return "Posiblemente Primo"
        
        return g        # Divisor propio
    
    @classmethod
    def is_probable_prime(cls, N: int, k: int = 8) -> Tuple[bool, Optional[int]]:
        """
        Ejecuta k testigos aleatorios de Miller–Rabin.
        Retorna (es_primo_probable, factor_encontrado_o_None).

        Si en alguna ronda se detecta compuesto o se halla un factor, retorna de inmediato.
        """
        if N in (2, 3):
            return True, None
        if N < 2 or N % 2 == 0:
            return False, None

        for _ in range(k):
            res = cls.fermat_test_strong(N)
            if isinstance(res, int):
                # factor hallado
                return False, res
            if res == "Compuesto":
                return False, None
        return True, None
    