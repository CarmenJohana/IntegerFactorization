import math, secrets, time
from collections import Counter
from typing import Optional, Dict
from core.fermat_strong import Fermat_Test_Strong

class PollardsRho:
    # --- utilidades de coerción ---
    @staticmethod
    def _to_int(x):
        return int(x) if not isinstance(x, int) else x

    def __init__(self, N: int, c: Optional[int] = None, x0: Optional[int] = None, max_steps: int = 1_000_000):
        N = self._to_int(N)
        if N <= 1:
            raise ValueError("N debe ser >= 2.")
        self.N = N
        self.c = self._to_int(c) % N if c is not None else 1 % N
        self.x0 = self._to_int(x0) if x0 is not None else None
        self.max_steps = self._to_int(max_steps)

    def _f(self, x: int) -> int:
        return (x * x + self.c) % self.N

    # ---------- Floyd ----------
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

    # ---------- Brent ----------
    def run_once_brent(self, m: int = 128, max_rounds: int = 1_000_000) -> Optional[int]:
        N = self.N
        m = self._to_int(m); max_rounds = self._to_int(max_rounds)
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
            ys = y
            while k < r and g == 1:
                ys = y
                step = min(m, r - k)
                for _ in range(step):
                    y = self._f(y)
                    diff = x - y
                    if diff < 0: diff = -diff
                    q = (q * diff) % N
                g = math.gcd(q, N)
                k += step
                rounds += 1
            r <<= 1
        if g == 1:
            return None
        if g == N:
            while True:
                ys = self._f(ys)
                g = math.gcd(abs(x - ys), N)
                if g > 1:
                    break
            if g == N:
                return None
        return g if 1 < g < N else None

    # ---------- p-1 (Stage 1) ----------
    @staticmethod
    def _primes_upto(B: int):
        B = int(B)
        if B < 2:
            return []
        # lista de bools (evita bytearray * (B+1))
        sieve = [True] * (B + 1)
        sieve[0] = sieve[1] = False
        # usa isqrt (sin floats)
        from math import isqrt
        r = isqrt(B)
        for p in range(2, r + 1):
            if sieve[p]:
                start = p * p
                step = p
                # marca compuestos
                sieve[start:B+1:step] = [False] * (((B - start) // step) + 1)
        return [i for i, ok in enumerate(sieve) if ok]

    def run_once_pminus1(self, B: int = 100_000, a: Optional[int] = None) -> Optional[int]:
        N = self.N
        B = self._to_int(B)
        if N % 2 == 0:
            return 2
        if a is None:
            a = secrets.randbelow(N - 3) + 2
        else:
            a = self._to_int(a)
        g = math.gcd(a, N)
        if 1 < g < N:
            return g
        k = 1
        for p in self._primes_upto(B):
            pe = p
            while pe * p <= B:
                pe *= p
            k *= pe
        x = pow(a, k, N)
        g = math.gcd(x - 1, N)
        return g if 1 < g < N else None

    # ---------- Selector: SIEMPRE raise si no hay factor ----------
    def find_factor(self, method: str = "floyd", attempts: int = 32, timeout_s: Optional[float] = None, **kwargs) -> int:
        N = self.N
        attempts = self._to_int(attempts)
        if timeout_s is not None:
            timeout_s = float(timeout_s)
        if N % 2 == 0:
            return 2

        def _run_once():
            if method == "brent":
                return self.run_once_brent()
            if method == "p-1":
                return self.run_once_pminus1(B=kwargs.get("B", 100_000), a=kwargs.get("a", None))
            if method == "auto":
                g = self.run_once_brent()
                if g is not None:
                    return g
                return self.run_once_pminus1(B=kwargs.get("B", 200_000))
            return self.run_once_floyd()

        t0 = time.perf_counter()
        for _ in range(attempts):
            if method in ("floyd", "brent", "auto"):
                self.c  = secrets.randbelow(N - 1) + 1
                self.x0 = secrets.randbelow(N - 2) + 1
            g = _run_once()
            if g is not None:
                return g
            if timeout_s is not None and (time.perf_counter() - t0) >= timeout_s:
                break

        raise RuntimeError(f"No factor found with method={method}, attempts={attempts}, timeout_s={timeout_s}")

    @staticmethod
    def factorize(N: int, mr_rounds: int = 8, method: str = "floyd", **kwargs) -> Dict[int, int]:
        # coerción inicial para compatibilidad con Sage Integer
        N = int(N)
        mr_rounds = int(mr_rounds)

        def _is_probable_prime(n: int) -> bool:
            # usa tu Fermat_Test_Strong si está en tu entorno; si no, fallback mínimo:
            try:
                ok, _ = Fermat_Test_Strong.is_probable_prime(n, k=mr_rounds)  # type: ignore[name-defined]
                return ok
            except Exception:
                if n < 2 or n % 2 == 0:
                    return n == 2
                for a in (2, 3, 5, 7, 11, 13, 17):
                    if a >= n: continue
                    if pow(a, n - 1, n) != 1:
                        return False
                return True

        def _factor(m: int, acc: Counter):
            m = int(m)
            if m == 1:
                return
            if _is_probable_prime(m):
                acc[m] += 1
                return
            # Propaga attempts/timeout_s/B si te los pasan en factorize(...)
            g = PollardsRho(m).find_factor(method=method, **kwargs)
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
    