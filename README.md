# A Proposed 1.49998871 Upper Bound on the Subtour LP Integrality Gap for Metric TSP

**Ziheng Xie** · Weiyang College, Tsinghua University, Beijing, China  
**Status: latest research draft for independent review (December 2026).**

[Read the manuscript](Xie_Metric_TSP.pdf) · [LaTeX source](main.tex) · [Arithmetic checker](verify.py)

[Previous archived draft (Zenodo v1)](https://doi.org/10.5281/zenodo.25270537)

I propose an upper bound of **1.49998871** on the integrality gap of the subtour relaxation for general symmetric metric TSP. The draft studies a tree with interchangeable links, a rounding procedure for oppositely oriented arc bundles, and an analysis combining recursive deletions with parity repair. It builds on Gupta, Sohrabi and Tunçel's recursive deletion framework; the manuscript identifies the dependencies.

This is not a record claim, an optimality claim, or a polynomial-time implementation. The proposed bound is weaker than the approximate value 1.49996385815 announced in the [GST repository](https://github.com/Mehrdad-Sohrabi/Metric-TSP). The numerical checks below do not establish the graph-theoretic or probabilistic premises.

## Reproduce the scalar tests

Run from this directory with Python 3.10+ and no third-party dependencies:

```sh
python verify.py
```

All comparisons are exact rational comparisons, including a rational upper enclosure for the exponential. Decimal output is only for readability. The expected final slack in equation (30) is

```
302210151463190650597142633/16826479497581128100000000000000
```

The script checks the parameter domain, (14), the two exponential comparisons used in Section 8, the substitution in (29) and (30), consistency with (7), and the numerical example in Proposition 7. It does not construct tours or verify the proof for general inputs.

## Compile

The bibliography is embedded. `main.tex` is the sole source file. One local build option is `tectonic main.tex`. A conventional LaTeX installation can use `pdflatex main.tex` twice. The supplied PDF was built with Tectonic.

## Feedback requested

- Section 2: rank counting with one erased path coordinate per substitution.
- Sections 3–4: the shrinking rule in (4), preservation of tight constraints and the cut argument for deleting an entire pair.
- Sections 5–7: the two parity choices, the price induction, and the integrated component bound (19), especially bridge monotonicity and the exposure forest.
- Section 8: simultaneous reservations on nested regions and the conditional denominator in (27).

For a proposed correction, please name the equation or paragraph and state the violated hypothesis or give a concrete counterexample. The standalone inequality in Theorem 1 and the algebraic limitation in Proposition 7 can be reviewed independently of the proposed global bound.
