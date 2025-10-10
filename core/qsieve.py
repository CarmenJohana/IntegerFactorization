# ===========================
# Quadratic Sieve (QS) 
# ===========================
# Collects B-smooth relations via log-sieving, then solves a parity
# system mod 2 to obtain a congruence of squares and extract a factor.

from math import log as flog, sqrt as fsqrt, exp as fexp
from math import isqrt
from typing import List, Tuple, Optional, Set
import time

# ---------- Heuristic parameters ----------
def qs_heuristic_params(N: int) -> Tuple[int, int, int, float]:
    """
    Choose (B, M, extra, margin) heuristically for a given N.

    Returns:
        B (int): factor-base bound (approx exp(0.5 * sqrt(ln N * ln ln N)))
        M (int): sieve semi-interval (we sieve t in [-M, M])
        extra (int): slack on the number of relations to collect (over |FB|)
        margin (float): tolerance used in the log-sieve threshold

    Notes:
        - These are simple, robust defaults for teaching/demos on ~10–11 digit inputs.
        - For larger inputs, MPQS/SIQS and large-prime variants are recommended.
    """
    nbits = Integer(N).nbits()   # Sage's Integer is fine; accepts Python int
    lnN = flog(int(N))
    t = fsqrt(lnN * flog(lnN))
    B = int(fexp(0.5 * t))
    B = max(100, min(B, 200000))
    M = min(80 * B, 2_000_000)
    extra = max(20, B // 20)     
    margin = 1.5
    # Tweak for very small/medium N to ensure enough candidates
    if nbits <= 40:
        B = max(B, 1000)
        M = max(M, 50_000)
    return B, M, extra, margin

# ---------- Factor base ----------
def build_factor_base(N: int, B: int) -> Tuple[List[int], Optional[int]]:
    """
    Build the factor base up to B: primes p ≤ B with (N|p) = +1 (Jacobi/Legendre).
    Also checks for trivial small divisors along the way.

    Args:
        N: composite odd integer to factor
        B: factor-base bound

    Returns:
        (FB, small_factor):
            FB: list of primes qualifying for the factor base
            small_factor: if a nontrivial gcd is found with a small prime, return it;
                          otherwise None.
    """
    FB: List[int] = []
    for p in prime_range(2, B+1):
        g = gcd(N, p)
        if 1 < g < N:
            # Found a small divisor immediately
            return FB, g
        if kronecker(N, p) == 1:
            FB.append(int(p))
    return FB, None

# ---------- One sieving round over f(t) = (s+t)^2 - N ----------
def sieve_round(
    N: int,
    s: int,
    FB: List[int],
    M: int,
    margin: float,
    seen_t: Set[int],
) -> List[Tuple[int, List[int]]]:
    """
    Perform one log-sieving round over t in [-M, M] for f(t) = (s + t)^2 - N.

    Args:
        N: integer being factored
        s: ceil(sqrt(N))
        FB: factor base primes
        M: sieve semi-interval (t ∈ [-M, M])
        margin: tolerance for the log-threshold
        seen_t: set of t-values already used in previous rounds (to avoid duplicates)

    Returns:
        A list of complete B-smooth relations of the form:
            (x, exps) where x^2 ≡ ∏ p_j^{exps_j} (mod N) and ∏ p_j^{exps_j} = |f(t)|
        i.e., |f(t)| fully factors over FB.
    """
    size = 2*M + 1
    Acc: List[float] = [0.0] * size
    logp = [flog(p) for p in FB]

    # Log-sieve marking: for each p, mark positions t ≡ r1, r2 (mod p)
    for (idx, p) in enumerate(FB):
        if p == 2:
            # Simple handling for p=2: mark every other t 
            start = (-M) & 1  # first t with the same parity as -M
            for t in range(-M + start, M+1, 2):
                Acc[t + M] += logp[idx]
            continue
        # Square roots of N mod p exist since kronecker(N,p)=+1
        r = int(Mod(N, p).sqrt())
        s_mod = s % p
        r1 = (r - s_mod) % p
        r2 = (-r - s_mod) % p
        # Iterate t in [-M, M] with step p for both residue classes
        first1 = -M + ((r1 - (-M)) % p)
        first2 = -M + ((r2 - (-M)) % p)
        for t in range(first1, M+1, p):
            Acc[t + M] += logp[idx]
        if r2 != r1:
            for t in range(first2, M+1, p):
                Acc[t + M] += logp[idx]

    # Verify smoothness candidates by trial division over FB
    relations: List[Tuple[int, List[int]]] = []
    for t in range(-M, M+1):
        if t in seen_t:
            continue
        y = (s + t)**2 - N
        if y == 0:
            continue
        if y < 0:
            y = -y  # absolute value; the sign is irrelevant for the product
        # Log threshold
        if Acc[t + M] + margin < flog(int(y)):
            continue
        # Trial division over FB
        rem = int(y)
        exps = [0] * len(FB)
        for j, p in enumerate(FB):
            if rem % p == 0:
                while rem % p == 0:
                    rem //= p
                    exps[j] += 1
                if rem == 1:
                    break
        if rem == 1:  
            x = (s + t) % N
            relations.append((int(x), exps))
            seen_t.add(t)
    return relations

# ---------- Linear algebra mod 2 and factor extraction ----------
def try_linear_algebra(
    N: int,
    relations: List[Tuple[int, List[int]]],
    FB: List[int],
) -> Optional[int]:
    """
    Build the parity matrix (exponents mod 2) and look for a linear dependence.
    Try to extract a nontrivial factor from each dependence found.

    Args:
        N: target integer
        relations: collected B-smooth relations [(x, exps), ...]
        FB: factor base primes (columns)

    Returns:
        A nontrivial factor of N if successful; otherwise None.
    """
    if not relations:
        return None
    rows = [vector(GF(2), [e & 1 for e in exps]) for (_, exps) in relations]
    Mpar = Matrix(GF(2), rows)
    # Left kernel gives combinations of rows summing to zero mod 2
    ker = Mpar.left_kernel().basis()
    if not ker:
        return None

    for comb in ker:
        idxs = [i for i, bit in enumerate(list(comb)) if int(bit) == 1]
        if not idxs:
            continue
        X = 1
        E = [0] * len(FB)
        for i in idxs:
            xi, expsi = relations[i]
            X = (X * xi) % N
            for j in range(len(FB)):
                E[j] += expsi[j]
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

# ---------- Main QS driver ----------
def qs_factor(
    N: int,
    B: Optional[int] = None,
    M: Optional[int] = None,
    extra: Optional[int] = None,
    margin: Optional[float] = None,
    time_limit: Optional[float] = None,
    verbose: bool = False,
) -> Optional[int]:
    """
    Attempt to find a nontrivial factor of N using a basic quadratic sieve.

    Args:
        N: composite odd integer to factor
        B: (optional) factor-base bound (auto if None)
        M: (optional) sieve semi-interval (auto if None)
        extra: (optional) relation slack over |FB| (auto if None)
        margin: (optional) log sieve tolerance (auto if None)
        time_limit: (optional) wall-clock time limit in seconds
        verbose: print progress

    Returns:
        A nontrivial factor of N if found; otherwise None.
    """
    N = int(N)
    if N % 2 == 0:
        return 2
    r = isqrt(N)
    if r * r == N:
        return r

    hB, hM, hextra, hmargin = qs_heuristic_params(N)
    B = int(B if B is not None else hB)
    M = int(M if M is not None else hM)
    extra = int(extra if extra is not None else hextra)
    margin = float(margin if margin is not None else hmargin)

    t0 = time.time()

    # Build factor base
    FB, small = build_factor_base(N, B)
    if small is not None:
        return small
    if not FB:
        B = max(1000, 2 * B)
        FB, small = build_factor_base(N, B)
        if small is not None:
            return small

    required = len(FB) + extra
    s = isqrt(N)
    if s * s < N:
        s += 1

    relations: List[Tuple[int, List[int]]] = []
    seen_t: Set[int] = set()
    rounds = 0

    while len(relations) < required:
        rounds += 1
        # Time limit check
        if time_limit is not None and (time.time() - t0) > time_limit:
            if verbose:
                print(f"[QS] time_limit reached after {rounds} rounds; "
                      f"relations={len(relations)}/{required}")
            return None

        # One round of sieving + verification
        rels = sieve_round(N, s, FB, M, margin, seen_t)
        if rels:
            relations.extend(rels)
            # Try linear algebra early if we have enough relations
            if len(relations) >= required:
                g = try_linear_algebra(N, relations, FB)
                if g is not None:
                    return g

        # If still short, gently widen the sieve window and relax margin
        if len(relations) < required:
            M = min(int(M * 1.4) + 1000, 5_000_000)
            margin = min(margin + 0.1, 3.0)

    # Final attempt at linear algebra if we exit on count
    return try_linear_algebra(N, relations, FB)

# ---------- Batch runner returning [(n_i, t_i, "q-sieve"), ...] ----------
def run_qs_batch(
    nums: List[int],
    *,
    time_limit: Optional[float] = None,
    verbose: bool = False
) -> List[Tuple[int, float, str]]:
    """
    Run qs_factor on each integer in 'nums', measure wall time with time.time(),
    and return tuples (n_i, t_i, "q-sieve").

    Args:
        nums: list of integers to factor
        time_limit: optional per-integer time cap (seconds)
        verbose: print progress/factors

    Returns:
        List of (n_i, elapsed_seconds, "q-sieve").
    """
    out: List[Tuple[int, float, str]] = []
    for n in nums:
        t0 = time.time()
        _g = qs_factor(n, time_limit=time_limit, verbose=verbose)
        t1 = time.time() - t0
        out.append((int(n), float(t1), "q-sieve"))
        if verbose:
            if _g is None:
                print(f"[QS] N={n} time={t1:.3f}s factor=None")
            else:
                print(f"[QS] N={n} time={t1:.3f}s factor={_g}")
    return out

# ===========================
# Examples
# ===========================

balanced_semiprimes = [
    1886651267, 5715768431, 1039025131, 4104336581, 619110203,
    659014541, 6961319641, 6341695421, 804619331,
    1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139  # RSA-100
]
unbalanced_semiprimes = [1237289687, 3385509703, 1050674587, 580685689, 2106275797, 522153413, 4874873657, 3520969219, 4328460679, 2934504301]
small_factors_mix = [24565, 2499, 12103, 60401, 86411, 112999, 199433, 460, 32799, 1694]

results = run_qs_batch(balanced_semiprimes[:-1], time_limit=60, verbose=True) + \
          run_qs_batch(unbalanced_semiprimes, time_limit=60, verbose=True) + \
          run_qs_batch(small_factors_mix, time_limit=30, verbose=True)

print(results)