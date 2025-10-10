# ===========================
# MPQS — Multiple-Polynomial Quadratic Sieve
# ===========================
# Collects B-smooth relations using many polynomials f(x) = (A x + B)^2 − N
# over a factor base p =< B with (N|p) = +1. For each (A,B), we log-sieve
# linear system over GF(2) to obtain a congruence of squares and extract a factor.

from math import log as flog, sqrt as fsqrt, exp as fexp
from math import isqrt
from typing import List, Tuple, Optional, Dict, Iterator
import time

# ---------------- Heuristic parameters ----------------
def mpqs_heuristic_params(N: int) -> Tuple[int, int, int, float, int]:
    """
    Choose (B, M, extra, margin, A_target) heuristically for MPQS.

    Returns:
        B (int): factor-base bound (slightly larger than QS single-poly)
        M (int): sieve semi-interval; we sieve t in [-M, M]
        extra (int): slack on number of relations (we target |FB| + extra)
        margin (float): tolerance used in the log-threshold
        A_target (int): target size for A (roughly a few multiples of B)

    Rationale:
        MPQS benefits from keeping the sieved values smaller by picking A > 1.
        We aim for A around A_target, built as a squarefree product of small FB primes.
    """
    lnN  = flog(int(N))
    t    = fsqrt(lnN * flog(lnN))
    # Slightly larger base than a bare-bones QS:
    B = int(fexp(0.55 * t))
    B = max(300, min(B, 300_000))
    # Smaller per-poly sieve interval (we will use many polynomials):
    M = min(40 * B, 2_000_000)
    extra  = max(40, B // 15)
    margin = 1.6
    # A around a few multiples of B
    A_target = max(500, min(8 * B, 200_000))
    return B, M, extra, margin, A_target

# ---------------- Factor base ----------------
def mpqs_build_factor_base(N: int, B: int) -> Tuple[List[int], Optional[int]]:
    """
    Build the factor base of primes p ≤ B with Jacobi symbol (N|p) = +1.
    Also detect any immediate small nontrivial divisor of N.

    Args:
        N: composite odd integer to factor
        B: factor-base bound

    Returns:
        (FB, small_factor):
          - FB: list of primes in the factor base
          - small_factor: a found nontrivial gcd(N, p) if any (else None)
    """
    FB: List[int] = []
    for p in prime_range(2, B + 1):
        g = gcd(N, p)
        if 1 < g < N:
            return FB, int(g)
        if kronecker(N, p) == 1:
            FB.append(int(p))
    return FB, None

# ---------------- Linear algebra over GF(2) ----------------
def mpqs_try_linear_algebra(
    N: int,
    relations: List[Tuple[int, List[int]]],
    FB: List[int],
) -> Optional[int]:
    """
    Solve for a parity dependence among collected relations and extract a factor.

    Args:
        N: target integer
        relations: list of (x, exps) where |f(t)| = product_j p_j^{exps_j} over the FB
        FB: factor-base primes (columns of the parity matrix)

    Returns:
        A nontrivial factor of N if found; otherwise None.
    """
    if not relations:
        return None
    rows = [vector(GF(2), [e & 1 for e in exps]) for (_, exps) in relations]
    Mpar = Matrix(GF(2), rows)
    ker = Mpar.left_kernel().basis()
    if not ker:
        return None

    for comb in ker:
        idxs = [i for i, b in enumerate(list(comb)) if int(b) == 1]
        if not idxs:
            continue
        # Combine rows indicated by comb into X (product of x_i) and E (sum of exponents)
        X = 1
        E = [0] * len(FB)
        for i in idxs:
            xi, expsi = relations[i]
            X = (X * xi) % N
            for j in range(len(FB)):
                E[j] += expsi[j]
        # Parity must be zero across columns
        if any((e & 1) for e in E):
            continue
        Y = 1
        for j, p in enumerate(FB):
            e2 = E[j] >> 1
            if e2:
                Y = (Y * pow(p, e2, N)) % N
        g = gcd(abs(X - Y), N)
        if 1 < g < N:
            return int(g)
        g2 = gcd(abs(X + Y), N)
        if 1 < g2 < N:
            return int(g2)
    return None

# ---------------- Polynomial generation (A, B) ----------------
def _nearest_rep_to_s(Bmod: int, A: int, s: int) -> int:
    """
    Representative of the residue class Bmod (mod A) closest to s.

    We pick B = Bmod + k*A with k ≈ round((s - Bmod) / A) to keep |B - s| small,
    which in turn keeps (A x + B)^2 - N small around x ≈ 0.
    """
    A = int(A); s = int(s); Bmod = int(Bmod % A)
    k = Integer(round((s - Bmod) / A))
    return int(Bmod + k * A)

def mpqs_poly_stream(
    N: int,
    FB: List[int],
    A_target: int,
    *,
    seed_count: int = 1_000
) -> Iterator[Tuple[int, int, Tuple[int, ...]]]:
    """
    Infinite generator of MPQS polynomials (A, B, factors_of_A).

    Strategy:
      - Build squarefree A from small FB primes (p ≥ 3), aiming at ~A_target.
      - Solve B via CRT so that B^2 ≡ N (mod A).
      - Shift B near s = ⌊√N⌋ (or ⌈√N⌉) to keep values small during sieving.

    Yields:
        (A, Bcoef, facs) where:
          A : squarefree product of small FB primes
          Bcoef : integer ≡ Bmod (mod A) with Bcoef close to s
          facs : tuple of primes dividing A
    """
    s = isqrt(N)
    P = [p for p in FB if p >= 3]  # avoid 2 here (special-cased during trial division)
    if not P:
        while True:
            yield (1, s, tuple())

    rmap: Dict[int, int] = {p: int(Mod(N, p).sqrt()) for p in P}

    m = len(P)
    start = 0
    sizes = [3, 4]
    sz_idx = 0
    produced = 0

    while True:
        k = sizes[sz_idx]
        if start + k > m:
            start = 0
            sz_idx = (sz_idx + 1) % len(sizes)
            continue

        facs: List[int] = P[start:start + k]
        A = 1
        for q in facs:
            A *= q

        # If A is far below A_target, append more small primes (cap length to keep A squarefree small)
        idx = start + k
        while A < A_target // 2 and idx < m and len(facs) < 7:
            A *= P[idx]
            facs.append(P[idx])
            idx += 1

        # Compute B via CRT with residues +r_p (sufficient for an educational version)
        try:
            rems   = [rmap[q] for q in facs]
            moduli = facs
            Bmod   = crt(rems, moduli)        # Sage's CRT
            Bcoef  = _nearest_rep_to_s(Bmod, A, s)
            yield (int(A), int(Bcoef), tuple(facs))
            produced += 1
            if produced >= seed_count:
                # restart the sliding window to vary combinations
                start = 0
                sz_idx = (sz_idx + 1) % len(sizes)
                produced = 0
            else:
                start += 1
        except Exception:
            # If CRT fails, just move the window
            start += 1
            continue

# ---------------- Sieving for a given polynomial (A, B) ----------------
def mpqs_sieve_one_poly(
    N: int,
    FB: List[int],
    p_index: Dict[int, int],
    A: int,
    Bcoef: int,
    M: int,
    margin: float,
    logp: List[float],
) -> List[Tuple[int, List[int]]]:
    """
    Log-sieve over t ∈ [-M, M] for the polynomial f(t) = (A t + B)^2 − N,
    then verify B-smooth candidates via trial division over the factor base.

    Args:
        N: target integer
        FB: factor-base primes
        p_index: map prime -> column index in matrices/vectors
        A, Bcoef: current polynomial coefficients
        M: sieve semi-interval size
        margin: log-threshold tolerance
        logp: list of logs for FB primes (logp[p_index[p]])

    Returns:
        List of complete B-smooth relations [(x, exps)], where:
          x    = (A t + B) mod N,
          exps = exponent vector over FB with |f(t)| = ∏ p_j^{exps_j}.
    """
    size = 2 * M + 1
    Acc  = [0.0] * size
    relations: List[Tuple[int, List[int]]] = []

    for p in FB:
        if p == 2:
            continue
        if gcd(A, p) != 1:
            continue

        rp = int(Mod(N, p).sqrt())
        invA = int(inverse_mod(A, p))
        bmod = Bcoef % p

        r1 = ((rp - bmod) * invA) % p
        r2 = ((-rp - bmod) * invA) % p

        first1 = -M + ((r1 - (-M)) % p)
        first2 = -M + ((r2 - (-M)) % p)
        lp = logp[p_index[p]]

        for t in range(first1, M + 1, p):
            Acc[t + M] += lp
        if r2 != r1:
            for t in range(first2, M + 1, p):
                Acc[t + M] += lp

    for t in range(-M, M + 1):
        V = (A * t + Bcoef)
        y = V * V - N
        if y == 0:
            continue
        if y < 0:
            y = -y
        if Acc[t + M] + margin < flog(int(y)):
            continue

        rem  = int(y)
        exps = [0] * len(FB)
        for j, p in enumerate(FB):
            if rem % p == 0:
                while rem % p == 0:
                    rem //= p
                    exps[j] += 1
                if rem == 1:
                    break

        if rem == 1:
            x = V % N
            relations.append((int(x), exps))

    return relations

# ---------------- Main MPQS driver ----------------
def mpqs_factor(
    N: int,
    B: Optional[int] = None,
    M: Optional[int] = None,
    extra: Optional[int] = None,
    margin: Optional[float] = None,
    A_target: Optional[int] = None,
    time_limit: Optional[float] = None,
    verbose: bool = False,
) -> Optional[int]:
    """
    Attempt to find a nontrivial factor of N using MPQS (no large primes).

    Args:
        N: composite odd integer to factor
        B, M, extra, margin, A_target: override heuristic defaults if desired
        time_limit: optional wall-clock time limit in seconds
        verbose: print incremental progress

    Returns:
        A nontrivial factor of N if successful; otherwise None.
    """
    N = int(N)
    if N % 2 == 0:
        return 2
    r = isqrt(N)
    if r * r == N:
        return r

    hB, hM, hextra, hmargin, hAt = mpqs_heuristic_params(N)
    B = int(hB if B is None else B)
    M = int(hM if M is None else M)
    extra = int(hextra if extra is None else extra)
    margin = float(hmargin if margin is None else margin)
    A_target = int(hAt if A_target is None else A_target)

    t0 = time.time()

    FB, small = mpqs_build_factor_base(N, B)
    if small is not None:
        return small
    if not FB:
        B = max(1000, 2 * B)
        FB, small = mpqs_build_factor_base(N, B)
        if small is not None:
            return small
        if not FB:
            return None

    p_index: Dict[int, int] = {p: i for i, p in enumerate(FB)}
    logp: List[float] = [flog(p) for p in FB]

    needed = len(FB) + extra
    relations: List[Tuple[int, List[int]]] = []

    poly_gen = mpqs_poly_stream(N, FB, A_target)
    rounds = 0

    while True:
        if time_limit is not None and (time.time() - t0) > time_limit:
            if verbose:
                print(f"[MPQS] time_limit reached; relations={len(relations)}/{needed}")
            return None

        A, Bcoef, facs = next(poly_gen)
        rounds += 1

        rels = mpqs_sieve_one_poly(N, FB, p_index, A, Bcoef, M, margin, logp)
        if rels:
            relations.extend(rels)
            if verbose:
                print(f"[MPQS] (+){len(rels)} rels with A={A} (|factors(A)|={len(facs)})  "
                      f"total={len(relations)}/{needed}")

            if len(relations) >= needed:
                g = mpqs_try_linear_algebra(N, relations, FB)
                if g is not None:
                    return g

        if len(relations) < needed and (rounds % 12 == 0):
            M = min(int(M * 1.25) + 1_000, 4_000_000)
            margin = min(margin + 0.05, 3.0)
            A_target = min(int(A_target * 1.15) + 100, 400_000)
            if verbose:
                print(f"[MPQS] adjust: M={M}, margin={margin:.2f}, A_target={A_target}")

# ---------------- Batch runner ----------------
def run_mpqs_batch(
    nums: List[int],
    *,
    time_limit: Optional[float] = None,
    verbose: bool = False
) -> List[Tuple[int, float, str]]:
    """
    Run mpqs_factor on each integer in 'nums', measure wall time with time.time(),
    and return tuples (n_i, t_i, "mpqs").

    Args:
        nums: list of integers to factor
        time_limit: optional per-integer time cap (seconds)
        verbose: print progress/factors

    Returns:
        List of (n_i, elapsed_seconds, "mpqs").
    """
    out: List[Tuple[int, float, str]] = []
    for n in nums:
        t0 = time.time()
        _g = mpqs_factor(n, time_limit=time_limit, verbose=verbose)
        t1 = time.time() - t0
        out.append((int(n), float(t1), "mpqs"))
        if verbose:
            if _g is None:
                print(f"[MPQS] N={n} time={t1:.3f}s factor=None")
            else:
                print(f"[MPQS] N={n} time={t1:.3f}s factor={_g} cofactor={n // _g}")
    return out

# ===========================
# Example usage
# ===========================
balanced_semiprimes = [
    1886651267, 5715768431, 1039025131, 4104336581, 619110203,
    659014541, 6961319641, 6341695421, 804619331,
]
unbalanced_semiprimes = [1237289687, 3385509703, 1050674587, 580685689, 2106275797, 522153413, 4874873657, 3520969219, 4328460679, 2934504301]
small_factors_mix = [24565, 2499, 12103, 60401, 86411, 112999, 199433, 460, 32799, 1694]

results = run_mpqs_batch(balanced_semiprimes, time_limit=100, verbose=True) + \
          run_mpqs_batch(unbalanced_semiprimes, time_limit=60, verbose=True) + \
          run_mpqs_batch(small_factors_mix, time_limit=30, verbose=True)

print(results)