"""
Tying it together: factoring N via order finding.

Shor 1996, Section 5 (pp. 15-16) -- the classical reduction:

    "To find a factor of an odd number n, given a method for computing the
     order r of x, choose a random x (mod n), find its order r, and compute
     gcd(x^(r/2) - 1, n)."

The reduction fails (and we retry with a new x) only if (p. 16):
    * r is odd                          -> x^(r/2) is not an integer, or
    * x^(r/2) = -1 (mod n)              -> gcd is trivial.
Otherwise gcd(x^(r/2) +- 1, n) is a non-trivial factor.

The factorizer depends on the abstract OrderFinder (Dependency Inversion), so
the quantum subroutine can be replaced -- e.g. by ClassicalOrderFinder in tests
-- without touching this file.  It is Open for extension, Closed for change.
"""

from __future__ import annotations

from . import number_theory as nt
from .order_finder import OrderFinder, QuantumOrderFinder
from .results import FactorResult


class ShorFactorizer:
    """Factors N using the order-finding reduction of Shor 1996, Section 5."""

    def __init__(
        self,
        order_finder: OrderFinder | None = None,
        max_random_bases: int = 30,
        rng=None,
    ) -> None:
        # Inject the order finder; default to the quantum simulator.
        self.order_finder = order_finder or QuantumOrderFinder()
        self.max_random_bases = max_random_bases
        # A separate RNG for *classical* base selection (independent of the
        # quantum measurement RNG inside the order finder).
        import random
        self._random = rng or random.Random()

    def factor(self, n: int) -> FactorResult:
        result = FactorResult(n=n)

        # --- cases the paper sets aside before the quantum step (p. 16) ------
        if n < 2:
            result.method = "N < 2 has no prime factorisation"
            return result
        if n % 2 == 0:
            result.factor_a, result.factor_b = 2, n // 2
            result.method = "even N: factor 2 is classical (p. 16)"
            return result
        if nt.is_prime(n):
            result.method = "N is prime: there is nothing to factor (p. 16)"
            return result
        prime_power = nt.prime_power_factor(n)
        if prime_power is not None:
            result.factor_a, result.factor_b = prime_power
            result.method = "prime power N: factored classically (p. 16)"
            return result

        # --- the randomized order-finding reduction (pp. 15-16) --------------
        for _ in range(self.max_random_bases):
            x = self._random.randrange(2, n - 1)

            # Lucky shortcut: if x shares a factor with N we already won (p. 15,
            # "compute gcd(x^(r/2) - 1, n)" is preceded implicitly by gcd(x, n)).
            common = nt.gcd(x, n)
            if common != 1:
                result.factor_a, result.factor_b = common, n // common
                result.base_x = x
                result.method = f"gcd(x={x}, N)={common} was already a factor (p. 15)"
                return result

            order_result = self.order_finder.find_order(x, n)
            result.attempts.append(order_result)
            r = order_result.order
            if not order_result.found or r is None:
                continue                                   # measure failed; retry

            if r % 2 != 0:                                 # p. 16: r must be even
                continue
            y = pow(x, r // 2, n)
            if y == n - 1:                                 # p. 16: x^(r/2) = -1
                continue

            # gcd(x^(r/2) +- 1, N) -- at least one is a non-trivial factor.
            for candidate in (nt.gcd(y - 1, n), nt.gcd(y + 1, n)):
                if 1 < candidate < n:
                    result.factor_a = candidate
                    result.factor_b = n // candidate
                    result.base_x = x
                    result.order = r
                    result.method = (
                        f"order r={r} of x={x}: "
                        f"gcd(x^(r/2) +- 1, N) gives a factor (pp. 15-16)"
                    )
                    return result

        result.method = "no factor found within the retry budget; try again"
        return result
