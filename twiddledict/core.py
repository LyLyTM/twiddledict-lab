"""Exact small-scale census of central twiddle dictionaries for two-pass NTTs.

Lab formalisation (only the abstract of arXiv:2612.40350 was read; the
paper's origin-shift notion, bound and construction are NOT reproduced).

Cyclic NTT, N = N1 * N2, primitive N-th root w.  With n = a + N1*b
(a < N1, b < N2) and k = N2*c + d (c < N1, d < N2),

    n*k = N2*a*c + a*d + N1*b*d   (mod N),

so the central twiddle exponents are {a*d}, the short stages use roots
w^{N2} (exponents = multiples of N2) and w^{N1} (multiples of N1).
An additive origin shift replaces the exponent set by
{(a+u)*(d+v) mod N}.  Factors are counted up to sign (free negation):
exponent e is identified with e + N/2.

Negacyclic NTT, psi a primitive 2N-th root, X_k = sum_n x_n psi^{(2k+1)n}.
With n = b + N2*a (a < N1, b < N2) and k = c + N1*d (c < N1, d < N2),

    (2k+1)*n = (2c+1)*b + N2*(2c+1)*a + 2*N1*d*b   (mod 2N),

so central exponents are {(2c+1)*b mod 2N}; an additive origin shift
c -> c+u, b -> b+v gives {(2(c+u)+1)*(b+v) mod 2N}, counted up to sign
(e ~ e + N).  Short-stage exponent sets in this decomposition are
{N2*(2c+1)} and {2*N1*d}.

A second, exploratory family replaces the index intervals by geometric
multiplier sets {5^i} ("signed powers of five" in the abstract): the
product set is then {5^{i+j}}, tiny, but the multiplier set is not a
permutation of Z_{N1}, so it is not a valid index lift on its own.
"""

from collections import Counter
from fractions import Fraction
from math import gcd


def _check(N, N1):
    if N < 2 or N & (N - 1):
        raise ValueError("N must be a power of two >= 2")
    if N1 < 2 or N1 >= N or N % N1:
        raise ValueError("N1 must be a proper divisor of N, >= 2")
    return N // N1


def modulus(N, nega=False):
    return 2 * N if nega else N


def sign_class(e, M):
    """Canonical representative of {e, e + M/2} modulo M."""
    e %= M
    return min(e, (e + M // 2) % M)


def central_exponents(N, N1, u=0, v=0, nega=False):
    """Multiset (Counter) of central exponents, raw modulo M."""
    N2 = _check(N, N1)
    M = modulus(N, nega)
    c = Counter()
    for a in range(N1):
        A = 2 * (a + u) + 1 if nega else a + u
        for b in range(N2):
            c[(A * (b + v)) % M] += 1
    return c


def dictionary(N, N1, u=0, v=0, nega=False, sign=True):
    """Set of distinct central factors (up to sign by default)."""
    M = modulus(N, nega)
    raw = central_exponents(N, N1, u, v, nega)
    if not sign:
        return set(raw)
    return {sign_class(e, M) for e in raw}


def dictionary_size(N, N1, u=0, v=0, nega=False, sign=True):
    return len(dictionary(N, N1, u, v, nega, sign))


def centered_shift(N, N1):
    """Shift putting both index intervals symmetrically around 0."""
    N2 = _check(N, N1)
    return (-N1 // 2, -N2 // 2)


def short_stage_roots(N, N1, nega=False):
    """Short-stage root exponents of the lab decomposition, up to sign."""
    N2 = _check(N, N1)
    M = modulus(N, nega)
    if nega:
        exps = [N2 * (2 * c + 1) for c in range(N1)]
        exps += [2 * N1 * d for d in range(N2)]
    else:
        exps = list(range(0, N, N1)) + list(range(0, N, N2))
    return {sign_class(e, M) for e in exps}


def covers_short_roots(N, N1, u=0, v=0, nega=False):
    return short_stage_roots(N, N1, nega) <= dictionary(N, N1, u, v, nega)


def min_over_shifts(N, N1, nega=False):
    """Exact minimum dictionary size over ALL additive shifts.

    Cyclic: u, v range over Z_N.  Negacyclic: u over Z_N (the odd
    multiplier 2(a+u)+1 modulo 2N has period N in u), v over Z_{2N}.
    Returns (size, list of minimising shifts).  Only feasible small.
    """
    _check(N, N1)
    urange = range(N)
    vrange = range(2 * N) if nega else range(N)
    best = None
    argmin = []
    for u in urange:
        for v in vrange:
            d = dictionary_size(N, N1, u, v, nega)
            if best is None or d < best:
                best, argmin = d, [(u, v)]
            elif d == best:
                argmin.append((u, v))
    return best, argmin


def split_table(N, nega=False, shift="centered"):
    """Dictionary size for every power-of-two split N = N1 * N2."""
    rows = []
    N1 = 2
    while N1 < N:
        if shift == "centered":
            u, v = centered_shift(N, N1)
        elif shift == "base":
            u, v = 0, 0
        else:
            raise ValueError(shift)
        rows.append((N1, N // N1, dictionary_size(N, N1, u, v, nega)))
        N1 *= 2
    return rows


def multiplicity_stats(N, N1, u=0, v=0, nega=False):
    """Multiplicity distribution of sign classes in the dictionary."""
    M = modulus(N, nega)
    raw = central_exponents(N, N1, u, v, nega)
    c = Counter()
    for e, m in raw.items():
        c[sign_class(e, M)] += m
    return {
        "distinct": len(c),
        "max_multiplicity": max(c.values()),
        "singletons": sum(1 for m in c.values() if m == 1),
        "mean_multiplicity": Fraction(sum(c.values()), len(c)),
    }


def inverse_union_size(N, N1, u=0, v=0, nega=False):
    """|D union (-D)| up to sign: dictionary shared by both directions."""
    M = modulus(N, nega)
    d = dictionary(N, N1, u, v, nega)
    inv = {sign_class(-e, M) for e in d}
    return len(d | inv)


def all_stage_union_size(N, N1, u=0, v=0, nega=False):
    """|central dictionary union short-stage roots| up to sign."""
    return len(dictionary(N, N1, u, v, nega) | short_stage_roots(N, N1, nega))


def column_dictionary_sizes(N, N1, u=0, v=0, nega=False):
    """Per-column (fixed b) distinct counts: streaming view."""
    N2 = _check(N, N1)
    M = modulus(N, nega)
    sizes = []
    for b in range(N2):
        col = set()
        for a in range(N1):
            A = 2 * (a + u) + 1 if nega else a + u
            col.add(sign_class(A * (b + v), M))
        sizes.append(len(col))
    return sizes


def row_lower_bound(N, N1, u=0, v=0, nega=False):
    """Largest single-row distinct count: a lower bound on |dictionary|.

    Row a is an arithmetic progression with step A = a+u (cyclic) or
    A = 2(a+u)+1 (negacyclic) modulo M, of length N2, so it contains
    min(N2, M / gcd(A, M)) raw values before the sign quotient.
    """
    N2 = _check(N, N1)
    M = modulus(N, nega)
    best = 0
    for a in range(N1):
        A = 2 * (a + u) + 1 if nega else a + u
        row = {sign_class(A * (b + v), M) for b in range(N2)}
        best = max(best, len(row))
    return best


def geometric_dictionary_size(N, N1, base=5, nega=False, sign=True):
    """Exploratory: multiplier sets {base^i}, {base^j}; product {base^{i+j}}."""
    N2 = _check(N, N1)
    M = modulus(N, nega)
    vals = {pow(base, i + j, M) for i in range(N1) for j in range(N2)}
    if sign:
        vals = {sign_class(e, M) for e in vals}
    return len(vals)


def geometric_is_index_lift(N, N1, base=5):
    """Is {base^i mod N} a permutation of Z_{N1} when reduced mod N1?"""
    _check(N, N1)
    return len({pow(base, i, N) % N1 for i in range(N1)}) == N1


def order_mod(base, M):
    """Multiplicative order of base modulo M (base coprime to M)."""
    if gcd(base, M) != 1:
        raise ValueError("base not coprime to modulus")
    x, t = base % M, 1
    while x != 1:
        x = x * base % M
        t += 1
    return t


def decomposition_identity_holds(N, N1, nega=False):
    """Verify the exponent decomposition for every (n, k) pair."""
    N2 = _check(N, N1)
    if nega:
        for a in range(N1):
            for b in range(N2):
                n = b + N2 * a
                for c in range(N1):
                    for d in range(N2):
                        k = c + N1 * d
                        lhs = (2 * k + 1) * n % (2 * N)
                        rhs = ((2 * c + 1) * b + N2 * (2 * c + 1) * a
                               + 2 * N1 * d * b) % (2 * N)
                        if lhs != rhs:
                            return False
        return True
    for a in range(N1):
        for b in range(N2):
            n = a + N1 * b
            for c in range(N1):
                for d in range(N2):
                    k = N2 * c + d
                    if (n * k - (N2 * a * c + a * d + N1 * b * d)) % N:
                        return False
    return True
