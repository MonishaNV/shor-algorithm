"""
Reproduce the measurement-distribution figure from Shor 1996.

The paper plots the probability of each observed value c after the Quantum
Fourier Transform, for the worked example x = 5, N = 33 (Figure 5.1, p. 18).
That distribution is the paper's equation (5.5), and it is *exactly* the array
our QuantumOrderFinder samples from -- so this script does not draw a cartoon,
it plots the real numbers the simulator uses.

What you should see (and can say in the talk):
    * The order of 5 mod 33 is r = 10 (least r with 5^r = 1 mod 33, p. 15).
    * Probability is not spread out -- it is concentrated in sharp spikes at
      c ~ j * q / r  for j = 0, 1, ..., r-1  (the QFT "combs" the period out).
    * Reading any spike c and forming the continued fraction of c/q recovers
      d/r, hence r (eq 5.13, pp. 18-19).  That is the whole quantum trick.

Run:
    python plot_paper_figure.py                # x=5, N=33 (the paper's example)
    python plot_paper_figure.py 7 15           # any coprime x, N
    python plot_paper_figure.py --no-show       # just save the PNG (for slides)
"""

from __future__ import annotations

import argparse

import matplotlib.pyplot as plt
import numpy as np

from shor.order_finder import ClassicalOrderFinder, QuantumOrderFinder
from shor.power_of_two import PowerOfTwoChooser


def measurement_distribution(x: int, n: int):
    """Return (q, probabilities) -- the exact P(c) of Shor 1996 eq (5.5).

    We reuse the *same* method the order finder samples from, so the figure and
    the algorithm are guaranteed to agree.
    """
    finder = QuantumOrderFinder()
    q = PowerOfTwoChooser().choose(n)                 # N^2 <= q < 2N^2 (p. 16)
    probabilities = finder._measurement_distribution(x, n, q)   # eq (5.5)
    probabilities = probabilities / probabilities.sum()
    return q, probabilities


def true_order(x: int, n: int) -> int:
    """The exact order r of x mod N, by brute force, for annotation (p. 15)."""
    result = ClassicalOrderFinder().find_order(x, n)
    return result.order


def plot(x: int, n: int, show: bool) -> str:
    q, probabilities = measurement_distribution(x, n)
    r = true_order(x, n)
    qubits = PowerOfTwoChooser().num_qubits(q)

    fig, ax = plt.subplots(figsize=(11, 5))
    c_values = np.arange(q)
    ax.bar(c_values, probabilities, width=1.0, color="#1f77b4")

    # Mark where the theory predicts the spikes: c = j * q / r  (pp. 17-18).
    if r:
        for j in range(r):
            c_peak = j * q / r
            ax.axvline(c_peak, color="#d62728", linestyle="--",
                       linewidth=0.8, alpha=0.6)
        ax.plot([], [], color="#d62728", linestyle="--",
                label=f"predicted peaks  c = j·q/r   (r = {r})")

    ax.set_title(
        f"Shor 1996, Fig. 5.1 reproduced:  measurement distribution P(c)\n"
        f"x = {x},  N = {n},  q = {q} = 2^{qubits}  (N² ≤ q < 2N², p. 16);  "
        f"order r = {r}",
        fontsize=11,
    )
    ax.set_xlabel("observed value c  (register 1 after the QFT, eq 5.4)")
    ax.set_ylabel("probability P(c)   (eq 5.5)")
    ax.set_xlim(-0.5, q - 0.5)
    if r:
        ax.legend(loc="upper right")
    fig.tight_layout()

    out = f"figure_5_1_x{x}_N{n}.png"
    fig.savefig(out, dpi=150)
    print(f"saved {out}")
    print(f"  q = {q} (2^{qubits} states),  order r = {r}")
    print(f"  probability is concentrated at c ~ j*q/r = j*{q/r:.1f}"
          if r else "  (x and N are not coprime: no order)")
    if show:
        plt.show()
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Reproduce Shor 1996 Fig 5.1 (measurement distribution).")
    parser.add_argument("x", nargs="?", type=int, default=5,
                        help="base x (default 5, the paper's example)")
    parser.add_argument("n", nargs="?", type=int, default=33,
                        help="modulus N (default 33, the paper's example)")
    parser.add_argument("--no-show", action="store_true",
                        help="save the PNG without opening a window")
    args = parser.parse_args()
    plot(args.x, args.n, show=not args.no_show)


if __name__ == "__main__":
    main()
