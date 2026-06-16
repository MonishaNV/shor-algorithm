"""
Lightweight tests -- run with:  python test_shor.py

They check two things:
  1. The quantum order finder agrees with brute force (Liskov: the two
     OrderFinder implementations are interchangeable).
  2. The factorizer returns correct factors for a range of N.
Includes the paper's own worked example x=5, N=33 -> r=10 (Fig 5.1, p. 18).
"""

import numpy as np

from shor.factorizer import ShorFactorizer
from shor.order_finder import ClassicalOrderFinder, QuantumOrderFinder


def test_order_matches_bruteforce():
    classical = ClassicalOrderFinder()
    quantum = QuantumOrderFinder(rng=np.random.default_rng(0))
    cases = [(5, 33), (2, 15), (7, 15), (8, 21), (2, 35)]
    for x, n in cases:
        r_q = quantum.find_order(x, n).order
        r_c = classical.find_order(x, n).order
        assert r_q == r_c, f"x={x}, N={n}: quantum {r_q} != classical {r_c}"
        print(f"  order of {x} mod {n}: quantum={r_q}, classical={r_c}  OK")


def test_factoring():
    factorizer = ShorFactorizer(
        order_finder=QuantumOrderFinder(rng=np.random.default_rng(1)),
        rng=__import__("random").Random(1),
    )
    for n in [15, 21, 33, 35, 39, 51, 55, 91]:
        res = factorizer.factor(n)
        assert res.success, f"failed to factor {n}: {res.method}"
        assert res.factor_a * res.factor_b == n, f"wrong factors for {n}"
        assert 1 < res.factor_a < n and 1 < res.factor_b < n
        print(f"  {n} = {res.factor_a} x {res.factor_b}  OK")


if __name__ == "__main__":
    print("order finder vs brute force:")
    test_order_matches_bruteforce()
    print("factoring:")
    test_factoring()
    print("\nAll tests passed.")
