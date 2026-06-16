"""
Command-line entry point for the Shor's-algorithm project.

Usage (from the folder that contains this file and the `shor/` package):

    python shor_main.py 15          # factor a specific number
    python shor_main.py             # prompt for a number interactively
    python shor_main.py 21 --seed 7 # reproducible run

You give it a number N; it prints N's factors together with the quantum
order-finding trace, each line cited to Shor 1996 (Section 5).
"""

from __future__ import annotations

import argparse
import random

import numpy as np

from shor.factorizer import ShorFactorizer
from shor.order_finder import QuantumOrderFinder
from shor.reporting import ConsoleReporter


def build_factorizer(seed: int | None, backend: str) -> ShorFactorizer:
    """Wire the objects together (composition root).

    This is the one place that knows about concrete classes; everything else
    depends only on abstractions (Dependency Inversion).  The `backend` flag
    chooses which order-finding strategy to inject -- they are interchangeable
    (Liskov), so nothing else in the program changes.

        "numpy"  -> paper-faithful state-vector simulation (q >= N^2, p. 16)
        "qiskit" -> real quantum gates on the Aer simulator (like LAB_11)
    """
    classical_rng = random.Random(seed)
    if backend == "qiskit":
        from shor.qiskit_order_finder import QiskitQuantumOrderFinder
        order_finder = QiskitQuantumOrderFinder()
    else:
        order_finder = QuantumOrderFinder(rng=np.random.default_rng(seed))
    return ShorFactorizer(order_finder=order_finder, rng=classical_rng)


def parse_number(raw: str) -> int:
    n = int(raw)
    if n < 2:
        raise ValueError("please enter an integer N >= 2")
    return n


def main() -> None:
    parser = argparse.ArgumentParser(description="Factor N with Shor's algorithm.")
    parser.add_argument("number", nargs="?", help="the integer N to factor")
    parser.add_argument("--seed", type=int, default=None,
                        help="seed for reproducible measurements")
    parser.add_argument("--backend", choices=["numpy", "qiskit"], default="numpy",
                        help="'numpy' state-vector sim (default) or 'qiskit' "
                             "real quantum gates on Aer (like LAB_11)")
    args = parser.parse_args()

    raw = args.number if args.number is not None else input("Enter a number N to factor: ")
    try:
        n = parse_number(raw)
    except ValueError as err:
        print(f"Invalid input: {err}")
        return

    factorizer = build_factorizer(args.seed, args.backend)
    result = factorizer.factor(n)
    ConsoleReporter().report(result)


if __name__ == "__main__":
    main()
