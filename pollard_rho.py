import math
import secrets
from collections import Counter
from typing import Dict, Optional
from fermat_strong import Fermat_Test_Strong

class PollardsRho:
    """
    Pollard ρ con dos variantes:
      - Floyd (tortuga–liebre)
      - Brent (menos gcd por iteración; a menudo más rápida)
    Permite elegir método en find_factor(...) y factorize(...).
    """

    def __init__(self, N: int, c: Optional[int] = None, x0: Optional[int] = None, max_steps: int = 1_000_000):
        if N <= 1:
            raise ValueError("N debe ser >= 2.")
        self.N = N
        self.c = (c if c is not None else 1) % N
        self.x0 = x0
        self.max_steps = max_steps

    def _f(self, x: int) -> int:
        # f(x) = x^2 + c mod N
        return (x * x + self.c) % self.N

    # -------- Floyd --------
    def run_once_floyd(self) -> Optional[int]:
        N = self.N
        if N % 2 == 0:
            return 2
        x = self.x0 if self.x0 is not None else secrets.randbelow(N - 2) + 1
        y = x
        for _ in range(self.max_steps):
            x = self._f(x)
            y = self._f(self._f(y))
            g = math.gcd(abs(x - y), N)
            if 1 < g < N:
                return g
            if g == N:
                return None
        return None

    # -------- Brent --------
    def run_once_brent(self, m: int = 128, max_rounds: int = 1_000_000) -> Optional[int]:
        """
        Implementación clásica de Brent:
          Inicializa r=1, y=x0; en bloques de tamaño m acumula
          q = Π |x - y| (mod N) para reducir llamadas a gcd.
        """
        N = self.N
        if N % 2 == 0:
            return 2
        x = self.x0 if self.x0 is not None else secrets.randbelow(N - 2) + 1
        y = x
        r = 1
        q = 1
        g = 1
        rounds = 0
        while g == 1 and rounds < max_rounds:
            x = y
            for _ in range(r):
                y = self._f(y)
            k = 0
            ys = y  # último 'bloque' visto (se actualiza en el inner loop)
            while k < r and g == 1:
                ys = y
                # avanza hasta m pasos o completar r-k
                step = min(m, r - k)
                for _ in range(step):
                    y = self._f(y)
                    diff = x - y
                    if diff < 0:
                        diff = -diff
                    q = (q * diff) % N
                g = math.gcd(q, N)
                k += step
                rounds += 1
            r <<= 1
        if g == 1:
            return None  # no encontró en el presupuesto dado
        if g == N:
            # retrocede paso a paso desde ys para aislar un factor
            while True:
                ys = self._f(ys)
                g = math.gcd(abs(x - ys), N)
                if g > 1:
                    break
            if g == N:
                return None
        return g if 1 < g < N else None

    # -------- Selección y factor completo --------
    def find_factor(self, method: str = "floyd", attempts: int = 32) -> Optional[int]:
        """
        method: "floyd", "brent" o "auto"
        """
        N = self.N
        if N % 2 == 0:
            return 2
        def _run_once():
            if method == "brent":
                return self.run_once_brent()
            if method == "auto":
                # heurística muy simple: usa Brent para N grandes
                return self.run_once_brent() if N > 10**12 else self.run_once_floyd()
            return self.run_once_floyd()

        for _ in range(attempts):
            self.c = secrets.randbelow(N - 1) + 1
            self.x0 = secrets.randbelow(N - 2) + 1
            g = _run_once()
            if g is not None:
                return g
        return None

    @staticmethod
    def factorize(N: int, mr_rounds: int = 8, method: str = "floyd") -> Dict[int, int]:
        """
        Factorización recursiva ρ + Miller–Rabin.
        method: "floyd", "brent" o "auto" (se pasa a find_factor)
        """
        def _factor(m: int, acc: Counter):
            if m == 1:
                return
            isprime, maybe_factor = Fermat_Test_Strong.is_probable_prime(m, k=mr_rounds)
            if isprime:
                acc[m] += 1
                return
            if maybe_factor not in (None, 0, 1, m):
                _factor(maybe_factor, acc)
                _factor(m // maybe_factor, acc)
                return
            g = PollardsRho(m).find_factor(method=method)
            if g is None:
                # Opcional: aquí podrías intentar Brent si venías con Floyd o viceversa
                alt = ("brent" if method == "floyd" else "floyd")
                g = PollardsRho(m).find_factor(method=alt)
                if g is None:
                    acc[m] += 1  # tratar m como primo duro (o agregar ECM)
                    return
            _factor(g, acc)
            _factor(m // g, acc)

        factors = Counter()
        if N < 0:
            factors[-1] += 1
            N = -N
        while N % 2 == 0:
            factors[2] += 1
            N //= 2
        if N > 1:
            _factor(N, factors)
        factors = dict(factors)
        factors = [(e, factors[e]) for e in factors.keys()]
        return factors
