"""
Shor's Algorithm -- a small, readable, SOLID implementation.

This package re-creates the factoring algorithm of:

    P. W. Shor (1996), "Polynomial-Time Algorithms for Prime Factorization
    and Discrete Logarithms on a Quantum Computer", SIAM. (arXiv:quant-ph/9508027)

Every module maps to one idea in the paper and cites the page number it
implements, so the code can be read side-by-side with the PDF.

Reading order (mirrors the paper):
    number_theory.py            -- classical reduction  (Section 5, pp. 15-16)
    power_of_two.py             -- choosing q           (Section 5, p. 16)
    modular_exponentiation.py   -- x^a (mod N)          (Section 3, pp. 10-12)
    quantum_fourier_transform.py-- the operator A_q     (Section 4, pp. 13-15)
    order_finder.py             -- the quantum core     (Section 5, pp. 16-17)
    continued_fraction.py       -- recovering r         (Section 5, pp. 18-19)
    factorizer.py               -- ties it all together (Section 5, pp. 15-16)
    reporting.py                -- prints the result the way the paper describes
"""

from .factorizer import ShorFactorizer
from .order_finder import QuantumOrderFinder, ClassicalOrderFinder
from .results import OrderFindingResult, FactorResult

__all__ = [
    "ShorFactorizer",
    "QuantumOrderFinder",
    "ClassicalOrderFinder",
    "OrderFindingResult",
    "FactorResult",
]
