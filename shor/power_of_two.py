"""
Choosing the size q of the first register.

Shor 1996, Section 5, p. 16:
    "First, we find q, the power of 2 with  n^2 <= q < 2 n^2."

q must be a power of two because the fast Quantum Fourier Transform A_q is built
for q = 2^l (Section 4, p. 13).  Making q >= n^2 guarantees that, after the
transform, the fraction c/q is close enough to d/r for the continued-fraction
step to recover r uniquely (the argument around eq 5.13, p. 18).
"""

from __future__ import annotations


class PowerOfTwoChooser:
    """Single responsibility: pick the register size q for a given N."""

    def choose(self, n: int) -> int:
        """Return the smallest power of two q with n^2 <= q < 2 n^2."""
        target = n * n
        q = 1
        while q < target:        # smallest power of two that is >= n^2
            q <<= 1
        # By construction q < 2 * n^2: doubling n^2 cannot be reached without
        # first crossing n^2, which the loop stops at.  (Shor 1996, p. 16.)
        return q

    def num_qubits(self, q: int) -> int:
        """l such that q = 2^l -- the number of qubits in the first register."""
        return q.bit_length() - 1
