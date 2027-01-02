# Separable Completion by Mismatch Populations

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Separable-Completion-by-Mismatch-Populations.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Separable-Completion-by-Mismatch-Populations.bib) · [RIS citation](../papers/cite/Separable-Completion-by-Mismatch-Populations.ris)

The paper gives a sharp separable completion for ordinary shareability that adds populations only to unequal basis outcomes. It also derives a quadratic-in-inverse-receiver-count bound for full-support rank-one matched states with a balanced-cut PPT Bose extension. In the PPT qutrit case, the exact minimum depends on at most one directed cycle and can be computed by raising its smallest populations to a common level.

## Reproduce locally

Run from this directory with Python 3.8 or newer, pdfLaTeX, and BibTeX.

~~~sh
python3 tests/check_repairs.py
sh paper/build.sh --check
~~~

The independent checks verify ordinary saturation over eight dimension and receiver-count pairs, the mismatch-population corrections for published rational examples, the exact qutrit optimum, and the Jacobi polynomial sign used in the seven-receiver comparison. The examples are synthetic. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and build script.
