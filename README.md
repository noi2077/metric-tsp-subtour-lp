# A 1.499963 Upper Bound for the Metric TSP Subtour LP

For symmetric metric TSP, every feasible subtour LP solution admits a Hamiltonian cycle of cost at most **1.499963** times its LP value. The exact factor is `3/2 - 37/1000000`.

**Ziheng Xie · Weiyang College, Tsinghua University · 2026.12.18-v2**

## Two-pole reservations and paired arcs

The proof combines a rounding with opposite marked arcs and a binary path matrix for parity repair. In each active block, two orders prescribe parent links at opposite poles. A common link can be charged to a reservation in either order. The analysis uses recursive deletion, score-dependent contact charges, and external reservations.

- [Paper (PDF)](main.pdf) · [LaTeX source](main.tex)
- [中文导读 (PDF)](guide-zh.pdf) · [导读源文](guide-zh.md)
- [References and source notes](SOURCES.md) · [Citation](CITATION.cff)

## Reproduce the computations

With Python 3.10 or newer, run:

```sh
python verify.py
python test_poles.py
```

`verify.py` checks the numerical inequalities in Section 9 using exact fractions. `test_poles.py` enumerates two-connected simple graphs on 3–6 vertices and checks the common edges, witness directions, and retained incidences for the prescribed orders. The outputs are in `verification.txt` and `graph-tests.txt`.

Compile the paper with `tectonic main.tex`. The source includes its bibliography. `SHA256SUMS.txt` lists the hashes of the files in this repository.
