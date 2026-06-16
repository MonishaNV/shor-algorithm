# Shor's Algorithm — a simple, readable implementation

A small Python project that factors an integer `N` using **Shor's algorithm**,
written to be read side‑by‑side with the original paper:

> P. W. Shor (1996), *Polynomial‑Time Algorithms for Prime Factorization and
> Discrete Logarithms on a Quantum Computer*, SIAM J. Computing.
> (arXiv:quant‑ph/9508027 — the PDF you provided.)

You give it a number; it prints the factors **and** the quantum order‑finding
trace, with every line cited to the page/equation of the paper it implements.

```
python shor_main.py 35
```
```
====================================================================
  Shor's Algorithm  --  factoring N = 35
  (Shor 1996, 'Factoring with a Quantum Computer', Section 5)
====================================================================
  Quantum order-finding subroutine (pp. 16-17):
    chosen register size q = 2048   (power of 2 with N^2 <= q < 2N^2, p. 16)
    random base            x = 17
    measured state         c = 168            (observation, eq 5.4)
    continued fraction     c/q = 168/2048 ~ 1/12   (eq 5.13, pp. 18-19)
    recovered period       r = 12            (x^r = 1 mod N, p. 15)
  Classical reduction (pp. 15-16):
    r is even, and x^(r/2) = 17^6 = 29 (mod 35) != -1
    gcd(29-1, 35) and gcd(29+1, 35) give the factors
====================================================================
  RESULT:  35 = 7 x 5
====================================================================
```

## How to run

All tools are **free and open‑source** — Python, numpy, and **Qiskit + Qiskit
Aer** (a free local simulator). No paid IBM Quantum hardware, no API keys, no
cloud cost.

```
python shor_main.py 15                    # numpy backend (default)
python shor_main.py                       # prompt for a number
python shor_main.py 21 --seed 7           # reproducible measurement
python shor_main.py 15 --backend qiskit   # REAL quantum gates (like LAB_11)
python test_shor.py                       # run the tests
```

### Two backends — both faithful to the paper

| Backend | How the quantum step is done | `q` (register 1) | Good for |
|---------|------------------------------|------------------|----------|
| `numpy` (default) | state‑vector amplitudes computed with numpy | `N² ≤ q < 2N²` (p. 16) | up to N ≈ 90 |
| `qiskit` | **actual qubits + gates** (`Mod_Op`, inverse QFT) on Aer | `N² ≤ q < 2N²` (p. 16) | N = 15, 21 |

Both obey the paper's register size `N² ≤ q < 2N²` (p. 16) — neither "goes out
of paper." They differ only in *how* the quantum state is simulated.

> **Why `qiskit` only reaches N≈21.** Following the paper honestly, N=15 needs a
> 19‑qubit circuit and N=35 needs 27 qubits — a laptop can't simulate that many.
> That exponential blow‑up is exactly why Shor's algorithm wants a *real*
> quantum computer. The LAB_11 notebook sidestepped it by shrinking register 1
> to `q = 2^⌈log₂N⌉` (smaller than `N²`); we do **not** do that, to stay true to
> the paper. The `numpy` backend is also paper‑faithful but simulates at the
> amplitude level, so it scales to larger demo numbers.

## What the program does (the algorithm)

Shor's key insight (Section 5, p. 15): **factoring reduces to order finding.**
To factor `N` you only need a way to find the *order* `r` of a random `x` —
the least `r` with `x^r ≡ 1 (mod N)`. The quantum computer does *only* that;
everything else is ordinary classical arithmetic.

1. Pick a random `x`. If `gcd(x, N) ≠ 1` you already have a factor (p. 15).
2. Use the **quantum order‑finding** subroutine to get `r` (pp. 16–17).
3. If `r` is even and `x^(r/2) ≢ −1 (mod N)`, then `gcd(x^(r/2) ± 1, N)` is a
   non‑trivial factor (pp. 15–16). Otherwise pick a new `x` and retry.

The quantum subroutine itself (pp. 16–17):

| Step | Paper | What it does |
|------|-------|--------------|
| `(5.1)` | p. 16 | put register 1 in the uniform superposition `(1/√q) Σ|a⟩` |
| `(5.2)` | p. 16, §3 | compute `x^a mod N` into register 2 (modular exponentiation) |
| `(5.3)` | p. 16, §4 | apply the Quantum Fourier Transform `A_q` to register 1 |
| `(5.4)` | p. 17 | measure register 1 → observe a value `c` |
| `(5.13)`| pp. 18–19 | continued fraction of `c/q` recovers `d/r`, hence the period `r` |

> **About the simulation.** A real quantum computer runs the modular
> exponentiation and the QFT as reversible gate arrays (Toffoli/Fredkin gates,
> pp. 8–9; gate sequence eqs 4.2–4.4). Here those same unitaries are evaluated
> exactly with numpy (`pow` for modexp, a scaled inverse‑FFT for `A_q`), and the
> measurement distribution is the paper's **equation (5.5)** sampled honestly.
> The numbers and statistics therefore match the paper rather than being faked.

## Mapping from code to paper

Each module implements one idea and cites its page:

| File | Concept | Paper |
|------|---------|-------|
| `shor/number_theory.py` | gcd (Euclid), primality, prime‑power test | p. 15, p. 16 |
| `shor/power_of_two.py` | choose `q` with `N² ≤ q < 2N²` | p. 16 |
| `shor/modular_exponentiation.py` | `x^a mod N`, repeated squaring | §3, pp. 10–12 |
| `shor/quantum_fourier_transform.py` | the operator `A_q`, eq (4.1) | §4, pp. 13–15 |
| `shor/order_finder.py` | quantum steps via numpy amplitudes + measurement (5.5) | §5, pp. 16–17 |
| `shor/qiskit_order_finder.py` | the same steps as a **real gate circuit** (like LAB_11) on Aer | §3–5, pp. 8–17 |
| `shor/continued_fraction.py` | recover `r` from `c`; tricks `c±1`, `2r'…` | pp. 18–19 |
| `shor/factorizer.py` | the `gcd(x^(r/2)±1, N)` reduction | pp. 15–16 |
| `shor/reporting.py` | prints the result as a tour of Section 5 | — |
| `shor_main.py` | command‑line entry point / composition root | — |

## Why it is structured this way (SOLID)

The code is split so each piece is short and independently readable:

- **S — Single Responsibility:** one job per class. `PowerOfTwoChooser` only
  picks `q`; `QuantumFourierTransform` only applies `A_q`; `ConsoleReporter`
  only formats (it never computes). Results travel in plain dataclasses
  (`results.py`), keeping *computation* separate from *presentation*.
- **O — Open/Closed:** `ShorFactorizer` works through the abstract `OrderFinder`,
  so you can add a new order‑finding strategy (e.g. a real Qiskit circuit)
  without editing the factorizer.
- **L — Liskov Substitution:** `QuantumOrderFinder` and `ClassicalOrderFinder`
  are interchangeable; the tests swap one for the other to verify correctness.
- **I — Interface Segregation:** `OrderFinder` exposes a single method,
  `find_order`. Nothing depends on more than it uses.
- **D — Dependency Inversion:** high‑level policy (`ShorFactorizer`) depends on
  the `OrderFinder` *abstraction*; concrete objects are wired together only in
  `shor_main.build_factorizer` (the composition root).

## Worked example from the paper

The paper plots the measurement distribution for `x = 5, N = 33`, which has
order `r = 10` (Figure 5.1, p. 18). This project reproduces it:

```
python -c "import numpy as np; from shor.order_finder import QuantumOrderFinder; \
print(QuantumOrderFinder(rng=np.random.default_rng(0)).find_order(5,33).order)"
# -> 10
```

## Good numbers to try

`15, 21, 33, 35, 39, 51, 55, 91` (products of two odd primes — the case the
algorithm is designed for). Even numbers, primes, and prime powers are handled
classically with a message explaining which paragraph of p. 16 applies.
