"""
Modular exponentiation  x^a (mod N)  -- the second register of the algorithm.

Shor 1996, Section 3 (pp. 10-12) builds a *reversible* gate array that maps
    |a> |0>  ->  |a> |x^a (mod N)>
using repeated squaring (the pseudocode on p. 11):

    power := 1
    for i = 0 to l-1
        if (a_i == 1) then power := power * x^(2^i) (mod N)

This is the bottleneck of the real quantum circuit (p. 10).  On a classical
simulator we don't need the reversible Toffoli/Fredkin construction (pp. 8-9);
Python's built-in pow(x, a, N) performs exactly the same repeated-squaring
arithmetic, so we use it and keep the file honest about what it stands in for.
"""

from __future__ import annotations

import numpy as np


class ModularExponentiation:
    """Computes the second-register function f(a) = x^a (mod N)."""

    def __init__(self, x: int, n: int) -> None:
        self.x = x
        self.n = n

    def value(self, a: int) -> int:
        """x^a (mod N) by repeated squaring (Shor 1996, p. 11 pseudocode)."""
        return pow(self.x, a, self.n)

    def register_values(self, q: int) -> np.ndarray:
        """The whole second register over the superposition a = 0 .. q-1.

        This is the array of states that appears entangled with |a> in
        equation (5.2):   (1/sqrt(q)) * sum_a |a> |x^a (mod N)>.
        Because x^a (mod N) is periodic, this array repeats with period r --
        and that hidden period is exactly what the QFT will expose.
        """
        return np.fromiter(
            (pow(self.x, int(a), self.n) for a in range(q)),
            dtype=np.int64,
            count=q,
        )
