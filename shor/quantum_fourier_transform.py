"""
The Quantum Fourier Transform operator A_q.

Shor 1996, Section 4 (pp. 13-15).  A_q acts on a register holding 0 <= a < q and
maps a basis state |a> to (equation 4.1, p. 13):

        A_q |a>  =  (1/sqrt(q)) * sum_{c=0}^{q-1} exp(2*pi*i*a*c/q) |c>.

The paper builds this from O(l^2) one- and two-qubit gates R_j and S_{j,k}
(eqs 4.2-4.4).  On a classical simulator the *same* unitary is just a scaled
inverse FFT, which we use here -- numpy's ifft already sums with the +2*pi*i
sign convention of equation (4.1):

        ifft(v)[c] = (1/q) * sum_a v[a] * exp(+2*pi*i*a*c/q).

So  A_q v = sqrt(q) * ifft(v).
"""

from __future__ import annotations

import numpy as np


class QuantumFourierTransform:
    """Applies the operator A_q of Shor 1996, equation (4.1) (p. 13)."""

    def transform(self, amplitudes: np.ndarray) -> np.ndarray:
        """Return A_q applied to a length-q complex amplitude vector.

        Input  amplitudes[a] = coefficient of |a>.
        Output result[c]     = coefficient of |c>, per equation (4.1).
        """
        q = len(amplitudes)
        if q & (q - 1) != 0:
            raise ValueError("q must be a power of two (Shor 1996, p. 13)")
        return np.sqrt(q) * np.fft.ifft(amplitudes)
