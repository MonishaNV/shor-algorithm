"""
Gate-level order finding -- a REAL quantum circuit, the way LAB_11 builds it.

This is the Qiskit version of the order-finding subroutine (Shor 1996, Section
5, pp. 16-17).  Unlike the numpy `QuantumOrderFinder`, this one actually lays
out qubits and quantum gates and runs them on the Aer simulator, mirroring the
class notebook (LAB_11) and its `Our_Qiskit_Functions.py`:

    * register 1 in superposition  -> Hadamards on every q1 qubit   (eq 5.1)
    * x^a (mod N) into register 2  -> `Mod_Op` (Toffoli / n-control)  (eq 5.2, §3)
    * Quantum Fourier Transform    -> `QFT_dgr` (inverse QFT)         (eq 5.3, §4)
    * observe register 1           -> measure -> value S              (eq 5.4)
    * recover r from S/L           -> continued fractions             (pp. 18-19)

It implements the same `OrderFinder` interface as the numpy version, so the
`ShorFactorizer` uses it unchanged (Liskov Substitution + Dependency Inversion).

NOTE ON SIZE.  We follow the paper exactly: register 1 uses q = a power of two
with N^2 <= q < 2N^2 (Shor 1996, p. 16), NOT the smaller q = 2^ceil(log2 N) that
the LAB_11 notebook used to keep its circuits tiny.  Staying faithful to the
paper costs qubits -- a gate simulator needs ~19 qubits for N=15 and grows fast
-- so this backend is practical only for very small N (15, 21).  That cost is
the whole reason the paper wants a *real* quantum computer; the numpy
`QuantumOrderFinder` is also paper-faithful (q >= N^2) but simulates at the
amplitude level, so it scales to larger demo numbers.
"""

from __future__ import annotations

import math

from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit_aer import AerSimulator

from .continued_fraction import PeriodExtractor
from .order_finder import OrderFinder
from .power_of_two import PowerOfTwoChooser
from .results import OrderFindingResult

# A gate-level state-vector simulation needs 2^(#qubits) memory.  Refuse to try
# beyond this so we fail with a clear message instead of exhausting RAM.
_MAX_TOTAL_QUBITS = 24


# --------------------------------------------------------------------------- #
#  Small helpers, identical in spirit to the lab's Our_Qiskit_Functions.py     #
# --------------------------------------------------------------------------- #
def _binary(value: int, total: int) -> list[int]:
    """Left-LSB binary list of `value` using log2(total) bits (lab's Binary)."""
    qubits = int(round(math.log(total, 2)))
    bits = [0] * qubits
    for i in range(qubits):
        weight = 2 ** (qubits - i - 1)
        if value >= weight:
            bits[qubits - i - 1] = 1
            value -= weight
    return bits


def _x_transformation(qc, qreg, state: list[int]) -> None:
    """Flip qubits that are 0 so `state` becomes all-ones (lab's X_Transformation)."""
    for j, bit in enumerate(state):
        if int(bit) == 0:
            qc.x(qreg[j])


def _n_control_u(qc, control, anc, gates) -> None:
    """Higher-order N-controlled gate via a Toffoli ancilla tree.

    Copied from the lab's `n_Control_U` (Our_Qiskit_Functions.py): it ANDs all
    `control` qubits into one ancilla `c_a` using CCX gates, applies each target
    gate controlled on `c_a`, then uncomputes the ancillas.  This is how the
    reversible modular arithmetic of Shor 1996 Section 3 (pp. 10-12) is built
    from two-bit gates (the Toffoli gate, pp. 8-9).
    """
    if len(gates) == 0:
        return
    instructions = []
    active_ancilla = []
    q_unused = []
    n = len(control)
    q = a = 0
    c_a = None
    while n > 0 or q_unused or active_ancilla:
        if n > 0:
            if n - 2 >= 0:
                instructions.append([control[q], control[q + 1], anc[a]])
                active_ancilla.append(a)
                a += 1
                q += 2
                n -= 2
            if n - 2 == -1:
                q_unused.append(q)
                n -= 1
        elif q_unused:
            if len(active_ancilla) > 1:
                instructions.append([control[q], anc[active_ancilla[0]], anc[a]])
                del active_ancilla[0]
                del q_unused[0]
                active_ancilla.append(a)
                a += 1
            else:
                instructions.append([control[q], anc[active_ancilla[0]], anc[a]])
                del active_ancilla[0]
                del q_unused[0]
                c_a = anc[a]
        elif active_ancilla:
            if len(active_ancilla) > 2:
                instructions.append(
                    [anc[active_ancilla[0]], anc[active_ancilla[1]], anc[a]]
                )
                active_ancilla.append(a)
                del active_ancilla[0]
                del active_ancilla[0]
                a += 1
            elif len(active_ancilla) == 2:
                instructions.append(
                    [anc[active_ancilla[0]], anc[active_ancilla[1]], anc[a]]
                )
                del active_ancilla[0]
                del active_ancilla[0]
                c_a = anc[a]
            elif len(active_ancilla) == 1:
                c_a = anc[active_ancilla[0]]
                del active_ancilla[0]

    for left, mid, target in instructions:
        qc.ccx(left, mid, target)
    for gate in gates:           # apply the controlled target gates on c_a
        kind, target = gate[0], gate[1]
        if kind == "X":
            qc.cx(c_a, target)
    for left, mid, target in reversed(instructions):   # uncompute ancillas
        qc.ccx(left, mid, target)


def _mod_op(in_bits: int, out_bits: int, qc, q1, q2, anc, a: int, n: int) -> None:
    """Modular exponentiation |a>|0> -> |a>|x^a mod N>  (lab's Mod_Op, eq 5.2).

    Register 1 (q1) holds the exponent a on `in_bits` qubits -- this is the
    paper's q = 2^in_bits with q >= N^2 (p. 16).  Register 2 (q2) holds the
    value x^a (mod N) on `out_bits` qubits (out_bits = ceil(log2 N)).  For each
    basis value a we compute x^a (mod N) classically and, controlled on |a>,
    flip the q2 qubits that should be 1.
    """
    for a_value in range(2 ** in_bits):
        q1_state = _binary(a_value, 2 ** in_bits)
        result_value = pow(a, a_value, n)                 # x^a (mod N), §3 p.11
        q2_state = _binary(result_value, 2 ** out_bits)
        gates = [["X", q2[k]] for k in range(out_bits) if q2_state[k] == 1]
        _x_transformation(qc, q1, q1_state)
        _n_control_u(qc, q1, anc, gates)
        _x_transformation(qc, q1, q1_state)


def _inverse_qft(qc, q, qubits: int) -> None:
    """Inverse Quantum Fourier Transform (lab's QFT_dgr); A_q^dagger of §4."""
    r_phis = [0] + [-2 / (2 ** i) * math.pi for i in range(2, qubits + 1)]
    for j in range(qubits):
        for k in range(j):
            qc.cp(r_phis[qubits - (k + 1)],
                  q[qubits - (k + 1)], q[qubits - (j + 1)])
        qc.h(q[qubits - (j + 1)])


# --------------------------------------------------------------------------- #
#  The order finder                                                            #
# --------------------------------------------------------------------------- #
class QiskitQuantumOrderFinder(OrderFinder):
    """Order finding on a real Aer-simulated quantum circuit (like LAB_11)."""

    def __init__(
        self,
        shots: int = 2048,
        extractor: PeriodExtractor | None = None,
        simulator: AerSimulator | None = None,
        chooser: PowerOfTwoChooser | None = None,
    ) -> None:
        self.shots = shots
        self.extractor = extractor or PeriodExtractor()
        self.simulator = simulator or AerSimulator()
        self.chooser = chooser or PowerOfTwoChooser()

    def _build_circuit(self, x: int, n: int,
                       in_bits: int, out_bits: int) -> QuantumCircuit:
        """Assemble the Shor order-finding circuit for base x (eqs 5.1-5.4)."""
        q1 = QuantumRegister(in_bits, name="q1")      # exponent a (q >= N^2)
        q2 = QuantumRegister(out_bits, name="q2")     # holds x^a (mod N)
        anc = QuantumRegister(max(in_bits - 1, 1), name="anc")
        creg = ClassicalRegister(in_bits, name="c")
        qc = QuantumCircuit(q1, q2, anc, creg)

        for i in range(in_bits):                      # eq 5.1: superposition
            qc.h(q1[i])
        _mod_op(in_bits, out_bits, qc, q1, q2, anc, x, n)  # eq 5.2: x^a (mod N)
        _inverse_qft(qc, q1, in_bits)                 # eq 5.3: QFT on register 1
        qc.measure(q1, creg)                          # eq 5.4: observe
        return qc

    def find_order(self, x: int, n: int) -> OrderFindingResult:
        q = self.chooser.choose(n)                    # N^2 <= q < 2N^2 (p. 16)
        in_bits = self.chooser.num_qubits(q)          # qubits in register 1
        out_bits = max(int(math.ceil(math.log2(n))), 1)
        L = q

        total = in_bits + out_bits + max(in_bits - 1, 1)
        if total > _MAX_TOTAL_QUBITS:
            return OrderFindingResult(
                x=x, n=n, q=L,
                note=(f"gate simulation needs {total} qubits for N={n}; the "
                      f"paper's q>=N^2 (p.16) is too large to simulate here -- "
                      f"use the numpy backend, which is also paper-faithful"),
            )

        qc = self._build_circuit(x, n, in_bits, out_bits)
        compiled = transpile(qc, self.simulator)
        counts = self.simulator.run(compiled, shots=self.shots).result().get_counts()

        # Try observed peaks from most to least frequent; the QFT concentrates
        # probability on S ~ j*L/r (Shor 1996, eq 5.4 and Fig 5.1).
        ordered = sorted(counts.items(), key=lambda kv: kv[1], reverse=True)

        # Each peak yields some r with x^r = 1 (mod N).  The true *order* is the
        # smallest such r (p. 15), so we gather candidates from the strongest
        # peaks and keep the minimum -- this also cancels the QFT's bit-reversal
        # ambiguity, where a mirrored read-out can land on a larger multiple.
        best: tuple[int, int, int] | None = None   # (r, measured_s, d)
        for bitstring, _freq in ordered[:16]:
            clean = bitstring.replace(" ", "")
            for s in {int(clean, 2), int(clean[::-1], 2)}:
                if s == 0:
                    continue
                found = self.extractor.extract(s, L, x, n)   # pp. 18-19
                if found is not None:
                    d, r = found
                    if best is None or r < best[0]:
                        best = (r, s, d)

        if best is not None:
            r, s, d = best
            return OrderFindingResult(
                x=x, n=n, q=L, measured_c=s, convergent_d=d, order=r, found=True,
            )
        return OrderFindingResult(x=x, n=n, q=L, note="no period found from circuit")
