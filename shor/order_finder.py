"""
The quantum core: finding the order r of x modulo N.

Shor 1996, Section 5 (pp. 16-17).  This is the *only* quantum part of the whole
algorithm; everything else is classical.  The order of x is the least r with
x^r = 1 (mod N) (p. 15).

The four quantum steps, exactly as on pp. 16-17:

    (5.1)  put register 1 into the uniform superposition  (1/sqrt(q)) sum_a |a>
    (5.2)  compute x^a (mod N) into register 2            -> entangled state
    (5.3)  apply the QFT A_q to register 1
    (5.4)  observe (measure) the machine, obtaining some c

The probability of observing a given c is equation (5.5).  We compute that exact
distribution here and sample from it, so the simulation reproduces the paper's
statistics rather than faking the answer.

Design (SOLID):
    * OrderFinder is an abstract interface (Dependency Inversion): the
      factorizer depends on this abstraction, not on a concrete class.
    * QuantumOrderFinder is the real subroutine; ClassicalOrderFinder is a
      brute-force stand-in usable for testing -- both are interchangeable
      (Liskov Substitution).
"""

from __future__ import annotations

from abc import ABC, abstractmethod

import numpy as np

from .continued_fraction import PeriodExtractor
from .modular_exponentiation import ModularExponentiation
from .power_of_two import PowerOfTwoChooser
from .quantum_fourier_transform import QuantumFourierTransform
from .results import OrderFindingResult


class OrderFinder(ABC):
    """Abstraction: given x and N, find the order r of x (mod N)."""

    @abstractmethod
    def find_order(self, x: int, n: int) -> OrderFindingResult:
        ...


class QuantumOrderFinder(OrderFinder):
    """Order finding by simulating Shor's quantum circuit (pp. 16-17).

    Collaborators are injected, so each can be swapped or tested on its own
    (Dependency Inversion + Single Responsibility).
    """

    def __init__(
        self,
        chooser: PowerOfTwoChooser | None = None,
        qft: QuantumFourierTransform | None = None,
        extractor: PeriodExtractor | None = None,
        max_measurements: int = 40,
        rng: np.random.Generator | None = None,
    ) -> None:
        self.chooser = chooser or PowerOfTwoChooser()
        self.qft = qft or QuantumFourierTransform()
        self.extractor = extractor or PeriodExtractor()
        self.max_measurements = max_measurements
        self.rng = rng or np.random.default_rng()

    # -- the three reversible/unitary steps that prepare the state -----------

    def _measurement_distribution(self, x: int, n: int, q: int) -> np.ndarray:
        """Exact probability P(c) of observing each c (Shor 1996, eq 5.5).

        Steps (5.1)->(5.3): the joint state is
            (1/sqrt(q)) sum_a |a> |f(a)>,   f(a) = x^a (mod N).
        Measuring register 2 would collapse it to one value v; summing the
        resulting register-1 probabilities over all v gives the marginal
        distribution of c.  For each v we feed the indicator of {a : f(a)=v}
        through A_q and accumulate |amplitude|^2 -- this is precisely eq (5.5).
        """
        f = ModularExponentiation(x, n).register_values(q)   # eq (5.2)
        probabilities = np.zeros(q)
        for v in np.unique(f):
            register1 = np.where(f == v, 1.0 / np.sqrt(q), 0.0).astype(complex)
            amplitudes = self.qft.transform(register1)       # eq (5.3)
            probabilities += np.abs(amplitudes) ** 2         # contribute to (5.5)
        return probabilities

    def find_order(self, x: int, n: int) -> OrderFindingResult:
        q = self.chooser.choose(n)                           # p. 16
        probabilities = self._measurement_distribution(x, n, q)
        probabilities /= probabilities.sum()                 # guard rounding

        last = OrderFindingResult(x=x, n=n, q=q, note="no valid period observed")
        for _ in range(self.max_measurements):
            c = int(self.rng.choice(q, p=probabilities))     # observe (5.4)
            found = self.extractor.extract(c, q, x, n)       # pp. 18-19
            if found is not None:
                d, r = found
                return OrderFindingResult(
                    x=x, n=n, q=q, measured_c=c,
                    convergent_d=d, order=r, found=True,
                )
            last = OrderFindingResult(
                x=x, n=n, q=q, measured_c=c,
                note="c did not yield a period; measuring again",
            )
        return last


class ClassicalOrderFinder(OrderFinder):
    """Brute-force order finding (for testing / comparison only).

    Implements the *definition* on Shor 1996, p. 15 -- the least r with
    x^r = 1 (mod N) -- by direct search.  It is exponential and exists purely so
    QuantumOrderFinder's answers can be checked against ground truth.
    """

    def find_order(self, x: int, n: int) -> OrderFindingResult:
        value = x % n
        r = 1
        while value != 1:
            value = (value * x) % n
            r += 1
            if r > n:                       # x and N not coprime: no order exists
                return OrderFindingResult(x=x, n=n, q=0, note="no order (gcd>1)")
        return OrderFindingResult(x=x, n=n, q=0, order=r, found=True)
