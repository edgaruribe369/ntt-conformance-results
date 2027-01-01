# Finite-Environment Fidelity of Mixed Stabilizer Recovery

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Finite-Environment-Fidelity-of-Mixed-Stabilizer-Recovery.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The paper gives the optimal squared fidelity of stabilizer recovery at every dimension of the discarded environment. It reduces the recovery to Gram-matrix spectra and gives a linear feasibility formulation and a finite exact evaluation. In the support regime the optimum is given by interpolation at two adjacent admissible rational slopes, including when the input and output multiplicities differ.

A worked qutrit model gives optimal squared fidelity \((15+6\sqrt6)/90\) with an isometric recovery and \(1/3\) with a two-dimensional environment. The examples are ideal-model predictions.

## Reproduce locally

Run from the project directory with Python 3, NumPy, and SciPy. The PDF check also uses pdfLaTeX and BibTeX.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_closed_form.py
python3 tests/check_general_interpolation.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_fidelity.py
sh paper/build.sh --check
```

The tests generate all matrices locally, with fixed pseudorandom seeds where applicable. The PDF check assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code in the tests and build script.
