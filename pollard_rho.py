import math
import secrets
from collections import Counter
from typing import Dict, Optional
from fermat_strong import Fermat_Test_Strong

class PollardsRho:
    """
    Wrapper OO de Pollard's ρ (Floyd). Permite:
      - run_once(): una corrida con (x0, c) y límite de pasos
      - find_factor(): múltiples intentos variando (x0, c)
      - factorize(): factorización recursiva usando ρ + Miller–Rabin
    """

    def __init__(self, N: int, x0: Optional[int] = None, max_steps: int = 1_000_000):
        if N <= 1:
            raise ValueError("N debe ser >= 2.")
        self.N = N
        self.x0 = x0
        self.max_steps = max_steps

    def _f(self, x: int) -> int:
        # f(x) = x^2 + c mod N (clásico; la imagen usa c=1)
        return (x * x + 1) % self.N

    def run_once(self) -> Optional[int]:
        """Ejecuta una corrida (Floyd) y devuelve un factor o None si 'failure'."""
        N = self.N
        if N % 2 == 0:
            return 2

        x = self.x0 if self.x0 is not None else secrets.randbelow(N - 2) + 1
        y = x

        for _ in range(self.max_steps):
            x = self._f(x)        # tortuga
            y = self._f(self._f(y))  # liebre
            g = math.gcd(abs(x - y), N)
            if 1 < g < N:
                return g
            if g == N:
                return None  # failure con esta (x0, c)
        return None  # no encontró en max_steps

    def find_factor(self, attempts: int = 32) -> Optional[int]:
        """Reintenta con (x0, c) aleatorios hasta hallar un factor o agotar intentos."""
        N = self.N
        if N % 2 == 0:
            return 2
        for _ in range(attempts):
            self.c = secrets.randbelow(N - 1) + 1
            self.x0 = secrets.randbelow(N - 2) + 1
            g = self.run_once()
            if g is not None:
                return g
        return None

    @staticmethod
    def factorize(N: int, mr_rounds: int = 8) -> Dict[int, int]:
        """
        Factorización recursiva usando:
          - Miller–Rabin para decidir si es primo (y por si aparece un factor)
          - Pollard ρ para dividir cuando no es primo

        Retorna diccionario {primo: exponente}.
        """
        def _factor(m: int, acc: Counter):
            if m == 1:
                return
            isprime, maybe_factor = Fermat_Test_Strong.is_probable_prime(m, k=mr_rounds)
            if isprime:
                acc[m] += 1
                return
            if maybe_factor not in (None, 0, 1, m):
                # raramente MR nos da un factor directo
                _factor(maybe_factor, acc)
                _factor(m // maybe_factor, acc)
                return
            # usa ρ para partir
            g = PollardsRho(m).find_factor()
            if g is None:        # muy raro; puedes subir 'attempts' o cambiar estrategia (Brent/ECM)
                acc[m] += 1      # tratamos m como primo "duro"
                return
            _factor(g, acc)
            _factor(m // g, acc)

        if N < 0:
            factors = Counter({-1: 1})
            N = -N
        else:
            factors = Counter()

        # quita potencias de 2 rápido
        while N % 2 == 0:
            factors[2] += 1
            N //= 2

        if N > 1:
            _factor(N, factors)
        return dict(factors)
    
