# Minimum Environment for Optimal Mixed Stabilizer Recovery

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Minimum-Environment-for-Optimal-Mixed-Stabilizer-Recovery.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The paper gives an exact integer formula for the smallest environment needed to reach optimal recovery fidelity for a sharp stabilizer state after erasure. It applies to mixed states and arbitrary cyclic site dimensions. The proof reduces the recovery to a matrix balance problem between Weyl sectors, with a constructive decision rule.

A worked state needs a two-dimensional discarded environment to attain its fidelity cap \(1/4\). Two copies can attain their joint cap \(1/16\) by a collective isometry with no discarded system. These are ideal-model predictions.

## Reproduce locally

Run from the project directory with Python 3 and NumPy, and with pdfLaTeX and BibTeX for the PDF.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_fixture.py
OPENBLAS_NUM_THREADS=1 python3 tests/validate_balance.py
sh paper/build.sh --check
```

The checks generate their own matrices and states. The PDF check assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to the original code in the tests and build script.
