"""
Side-by-side proof that the two quantum backends agree.

The whole project rests on one design claim: the *state-vector* simulation and
the *real-qubit* gate circuit are two implementations of the SAME quantum
subroutine (Shor 1996, Section 5), interchangeable behind the `OrderFinder`
interface.  This script demonstrates that claim live:

    1. it finds the order r of the same base x mod N with BOTH backends, and
    2. it factors N with BOTH backends,

then prints the results next to each other so the audience can see they match.

Why this is convincing in a talk:
    * The state-vector backend computes amplitudes with numpy (no qubits).
    * The qubit backend lays out real quantum registers and gates on Aer.
    * They are written independently, yet land on the same order r and the same
      factors -- evidence the gate circuit really is Shor's algorithm, not a
      lookup.

The gate backend follows the paper's q >= N^2 (p. 16), so it needs ~19 qubits
for N=15 and ~22 for N=21; beyond that it honestly reports it cannot simulate
(use the state-vector backend, which is also paper-faithful).  So this demo is
most striking for N = 15 and N = 21.

Run:
    python compare_backends.py            # N = 15, x = 7  (the classic example)
    python compare_backends.py 21         # N = 21
    python compare_backends.py 21 8        # N = 21, base x = 8
"""

from __future__ import annotations

import argparse
import random

import numpy as np

from shor.factorizer import ShorFactorizer
from shor.number_theory import gcd
from shor.order_finder import QuantumOrderFinder
from shor.qiskit_order_finder import QiskitQuantumOrderFinder


def _fmt_order(result) -> str:
    """One-line summary of an OrderFindingResult."""
    if result.found and result.order is not None:
        c = result.measured_c
        return f"r = {result.order:<4}  (measured c = {c}, q = {result.q})"
    return f"(no period: {result.note})"


def _fmt_factor(result) -> str:
    """One-line summary of a FactorResult."""
    if result.success:
        return f"{result.n} = {result.factor_a} x {result.factor_b}"
    return f"no factor ({result.method})"


def compare(n: int, x: int, seed: int = 1) -> None:
    line = "=" * 70
    print(line)
    print(f"  Comparing the two quantum backends on N = {n}")
    print(f"  (Shor 1996, Section 5 -- same subroutine, two implementations)")
    print(line)

    if gcd(x, n) != 1:
        print(f"  note: gcd(x={x}, N={n}) != 1, so x already shares a factor;")
        print(f"        picking a coprime base instead.")
        x = next(b for b in range(2, n) if gcd(b, n) == 1)

    # -- 1. order finding for the SAME x, both ways ------------------------
    print(f"\n  [1] Order of x = {x} mod {n}   (the only quantum step, p. 15)\n")

    sv = QuantumOrderFinder(rng=np.random.default_rng(seed))
    sv_order = sv.find_order(x, n)
    print(f"      state-vector (numpy amplitudes) :  {_fmt_order(sv_order)}")

    qk = QiskitQuantumOrderFinder()
    qk_order = qk.find_order(x, n)
    print(f"      real qubits  (gates on Aer)     :  {_fmt_order(qk_order)}")

    if (sv_order.order is not None and qk_order.order is not None):
        same = sv_order.order == qk_order.order
        verdict = "AGREE  [OK]" if same else "DIFFER [MISMATCH]"
        print(f"\n      -> both recover the same order:  {verdict}")
    else:
        print(f"\n      -> gate backend could not run at this size "
              f"(see its note above);")
        print(f"         the state-vector backend is the paper-faithful "
              f"fallback.")

    # -- 2. full factorization, both ways ---------------------------------
    print(f"\n  [2] Full factorization of N = {n}   (pp. 15-16)\n")

    sv_factorizer = ShorFactorizer(
        order_finder=QuantumOrderFinder(rng=np.random.default_rng(seed)),
        rng=random.Random(seed),
    )
    print(f"      state-vector backend :  {_fmt_factor(sv_factorizer.factor(n))}")

    qk_factorizer = ShorFactorizer(
        order_finder=QiskitQuantumOrderFinder(),
        rng=random.Random(seed),
    )
    print(f"      real-qubit backend   :  {_fmt_factor(qk_factorizer.factor(n))}")

    print(line)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare the state-vector and real-qubit backends.")
    parser.add_argument("n", nargs="?", type=int, default=15,
                        help="modulus N to factor (default 15)")
    parser.add_argument("x", nargs="?", type=int, default=7,
                        help="base x for the order-finding comparison (default 7)")
    parser.add_argument("--seed", type=int, default=1,
                        help="seed for reproducible measurements")
    args = parser.parse_args()
    compare(args.n, args.x, seed=args.seed)


if __name__ == "__main__":
    main()
