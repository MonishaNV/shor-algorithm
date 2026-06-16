"""
Recovering the period r from the measured value c.

Shor 1996, Section 5 (pp. 18-19).  After measuring |c>, the paper shows
(eq 5.13, p. 18):

        | c/q  -  d/r |  <=  1/(2q),

and because q > n^2 there is at most one fraction d/r with r < n this close to
c/q.  That fraction is found by the *continued-fraction expansion* of c/q, which
"finds all the best approximations of c/q by fractions" (p. 19).

The paper also lists two cheap post-processing tricks (p. 19) to spend less
quantum effort:
    * also try c +- 1, c +- 2, "since these also have a reasonable chance of
      being close to a fraction d/r";
    * if the convergent gives r', also test its small multiples 2r', 3r', ...,
      because d and r may share a small common factor.

Both tricks are implemented in PeriodExtractor below.
"""

from __future__ import annotations

from .modular_exponentiation import ModularExponentiation


def convergents(numerator: int, denominator: int) -> list[tuple[int, int]]:
    """Convergents p_i / q_i of the fraction numerator/denominator.

    Standard continued-fraction recurrence (Shor 1996, p. 19 cites Hardy &
    Wright, Knuth):
        h_i = a_i h_{i-1} + h_{i-2},   k_i = a_i k_{i-1} + k_{i-2}.
    Each (h_i, k_i) is a best rational approximation; we return them in order of
    increasing denominator k_i.
    """
    h_prev2, h_prev1 = 0, 1
    k_prev2, k_prev1 = 1, 0
    a, b = numerator, denominator
    result: list[tuple[int, int]] = []
    while b != 0:
        quotient = a // b
        a, b = b, a - quotient * b
        h = quotient * h_prev1 + h_prev2
        k = quotient * k_prev1 + k_prev2
        result.append((h, k))
        h_prev2, h_prev1 = h_prev1, h
        k_prev2, k_prev1 = k_prev1, k
    return result


class PeriodExtractor:
    """Turns a measured c into a candidate period r (Shor 1996, pp. 18-19)."""

    def __init__(self, max_multiple: int = 64) -> None:
        # How many small multiples 2r', 3r', ... of a convergent denominator to
        # try (the second trick on p. 19).  Capped so a wrong c stays cheap.
        self.max_multiple = max_multiple

    def extract(self, c: int, q: int, x: int, n: int) -> tuple[int, int] | None:
        """Return (d, r) where r is the order of x mod N, or None if not found.

        r is accepted only if it truly satisfies x^r = 1 (mod N), so a wrong
        guess is never returned.
        """
        modexp = ModularExponentiation(x, n)
        nearby = [cc for cc in (c, c + 1, c - 1, c + 2, c - 2) if 0 <= cc <= q]

        # Pass 1: try each convergent d/r directly.  This is the fraction the
        # paper actually reads off c/q (eq 5.13), so it gives the cleanest r.
        for nearby_c in nearby:
            for d, r in convergents(nearby_c, q):
                if 0 < r < n and modexp.value(r) == 1:     # x^r = 1 (mod N)?
                    return d, r

        # Pass 2: only if that fails, try small multiples 2r', 3r', ... of a
        # convergent denominator (the second post-processing trick, p. 19).
        for nearby_c in nearby:
            for d, r in convergents(nearby_c, q):
                if r == 0:
                    continue
                if r >= n:           # eq 5.13 guarantees the answer has r < n
                    break
                for multiple in range(2, self.max_multiple + 1):
                    candidate_r = multiple * r
                    if candidate_r >= n:
                        break
                    if modexp.value(candidate_r) == 1:
                        return multiple * d, candidate_r
        return None
