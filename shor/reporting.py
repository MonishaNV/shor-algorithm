"""
Presenting the result "according to what the paper says".

Single Responsibility: this module only formats; it performs no computation.
Each printed line points back to the equation or page in Shor 1996 it reflects,
so the output reads as a guided tour of Section 5.
"""

from __future__ import annotations

from .results import FactorResult


class ConsoleReporter:
    """Prints a FactorResult as a step-by-step walk through Shor 1996."""

    def report(self, result: FactorResult) -> None:
        n = result.n
        line = "=" * 68
        print(line)
        print(f"  Shor's Algorithm  --  factoring N = {n}")
        print("  (Shor 1996, 'Factoring with a Quantum Computer', Section 5)")
        print(line)

        # Show the successful order-finding trace, if there was one.
        successful = next(
            (a for a in result.attempts if a.found and a.order is not None), None
        )
        if successful is not None:
            a = successful
            theta = a.measured_c / a.q if a.measured_c is not None else None
            print("  Quantum order-finding subroutine (pp. 16-17):")
            print(f"    chosen register size q = {a.q}"
                  f"   (power of 2 with N^2 <= q < 2N^2, p. 16)")
            print(f"    random base            x = {a.x}")
            print(f"    measured state         c = {a.measured_c}"
                  f"            (observation, eq 5.4)")
            if theta is not None and a.order is not None:
                # nearest d so that c/q ~ d/r reads consistently (eq 5.13)
                d = round(a.measured_c * a.order / a.q)
                print(f"    continued fraction     c/q = {a.measured_c}/{a.q}"
                      f" ~ {d}/{a.order}   (eq 5.13, pp. 18-19)")
            print(f"    recovered period       r = {a.order}"
                  f"            (x^r = 1 mod N, p. 15)")
            if result.base_x is not None and result.order is not None:
                x, r = result.base_x, result.order
                y = pow(x, r // 2, n)
                print("  Classical reduction (pp. 15-16):")
                print(f"    r is even, and x^(r/2) = {x}^{r // 2} = {y} (mod {n}) != -1")
                print(f"    gcd({y}-1, {n}) and gcd({y}+1, {n}) give the factors")
            print(line)

        # The headline answer.
        if result.success:
            a_, b_ = result.factor_a, result.factor_b
            print(f"  RESULT:  {n} = {a_} x {b_}")
            print(f"  how:     {result.method}")
        else:
            print(f"  RESULT:  no non-trivial factors returned for N = {n}")
            print(f"  reason:  {result.method}")
            # Surface the most informative note from the order-finding attempts
            # (e.g. the gate backend explaining it needs too many qubits).
            note = next((a.note for a in reversed(result.attempts) if a.note), "")
            if note:
                print(f"  note:    {note}")
        print(line)
