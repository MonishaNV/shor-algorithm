"""
Plain data containers shared between modules.

Keeping the *results* separate from the *computation* is the Single
Responsibility Principle in action: a class that finds an order should not also
decide how that order is printed.  These dataclasses are the contract passed
from the calculators (order_finder, factorizer) to the presenter (reporting).
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class OrderFindingResult:
    """Everything the quantum order-finding subroutine produced for one x.

    Mirrors the quantities named in Shor 1996, Section 5 (pp. 16-19):
        q            -- the power of two with N^2 <= q < 2N^2          (p. 16)
        measured_c   -- the value |c> observed after the QFT           (eq 5.4)
        convergent_d -- numerator d of the fraction d/r ~ c/q          (eq 5.13)
        order        -- the recovered period r  (x^r = 1 mod N)        (p. 15)
    """

    x: int
    n: int
    q: int
    measured_c: int | None = None
    convergent_d: int | None = None
    order: int | None = None
    found: bool = False
    note: str = ""


@dataclass
class FactorResult:
    """The outcome of running the whole algorithm on N."""

    n: int
    factor_a: int | None = None
    factor_b: int | None = None
    method: str = ""           # how the factor was obtained (which page applies)
    base_x: int | None = None  # the random x that worked
    order: int | None = None   # its period r
    attempts: list[OrderFindingResult] = field(default_factory=list)

    @property
    def success(self) -> bool:
        return self.factor_a is not None and self.factor_b is not None
