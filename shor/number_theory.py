"""
Classical number theory used by the *reduction* part of Shor's algorithm.

Shor 1996, Section 5 (pp. 15-16): factoring is reduced to order finding, and
the only classical tools needed around the quantum step are
    * gcd, via Euclid's algorithm        (p. 15, "The Euclidean algorithm ...")
    * a primality test                   (p. 16, "n is odd and not a prime power")
    * a prime-power test                 (p. 16, "finding factors of prime powers
                                                  can be done ... classically")

These are deliberately tiny and self-contained so the file reads like the
paper's prose.
"""

from __future__ import annotations


def gcd(a: int, b: int) -> int:
    """Greatest common divisor by Euclid's algorithm (Shor 1996, p. 15).

    gcd(a, b) is "the largest integer that divides both a and b" and can be
    computed in polynomial time -- this is what turns a period r into a factor.
    """
    while b:
        a, b = b, a % b
    return abs(a)


def is_prime(n: int) -> bool:
    """Trial-division primality test (Shor 1996, p. 16).

    The algorithm is only meaningful when N is odd and *not* prime; this guard
    lets the factorizer report primes instead of looping forever.
    """
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0:
        return False
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True


def integer_root(n: int, k: int) -> int:
    """Return floor(n ** (1/k)) using integer arithmetic (no float error)."""
    if n < 0:
        raise ValueError("n must be non-negative")
    if n in (0, 1):
        return n
    low, high = 1, n
    while low < high:
        mid = (low + high + 1) // 2
        if mid ** k <= n:
            low = mid
        else:
            high = mid - 1
    return low


def prime_power_factor(n: int) -> tuple[int, int] | None:
    """If N = p**k for a prime p and k >= 2, return (p, N // p), else None.

    Shor 1996, p. 16: the quantum procedure "will work as long as n is odd and
    not a prime power; finding factors of prime powers can be done efficiently
    with classical methods."  This handles that excluded case classically.
    """
    # k can be at most log2(n); test each possible exponent.
    k = 2
    while (1 << k) <= n:
        root = integer_root(n, k)
        for base in (root, root + 1):  # guard against off-by-one from the search
            if base >= 2 and base ** k == n and is_prime(base):
                return base, n // base
        k += 1
    return None
