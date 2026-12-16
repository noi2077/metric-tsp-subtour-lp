# Expected-load allocation and directional certificates for metric TSP

**Preprint (v1):** [Read and cite the archived version on Zenodo](https://doi.org/10.5281/zenodo.25270537).

**Ziheng Xie** · Weiyang College, Tsinghua University, Beijing, China

Research proof draft, for independent mathematical review. The proposed bound is 3/2 - 3.03e-17 for the subtour LP integrality gap. No optimality claim, algorithmic sampling claim, or independent certification.

## Reproduce

Run `python -B verify.py` with Python 3.10 or later (standard library only, assertions enabled). It checks numerical inequalities by exact rational arithmetic and prints floors, not floating point estimates. It does not prove the cited theorems, probabilistic hypotheses or geometric reductions. Compile `main.tex` with Tectonic or run pdfLaTeX twice. The bibliography is included inline.

## Review priorities

- Sections 2–4: the transfer from local inputs to a common-tree layering bound.
- Section 6: rank and directional conditioning, especially good half bundles and exceptions.
- Section 7: interior parity under the two separate tree factorizations; the disjoint tail integral.
- Section 8: ancestor factorization for the actual exterior payments, sharing prefix/suffix payments, and charging four internal intervals per link.

References: arXiv:2007.01409v6, arXiv:2105.10043v3, arXiv:2609.34600v1 and Gu revision 26dd1581e2fedf207b281a1715d4e0b8a48dc394 (linked in the paper). No license is implied.

The Gu number in Section 9 is a project benchmark, not a verified current record. The proof uses the interior-event estimate (Section 8) instead of the numerical interval bounds of that manuscript.
