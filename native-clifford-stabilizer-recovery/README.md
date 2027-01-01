# Native Clifford Recovery in Prime and Square Cyclic Dimensions

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Native-Clifford-Recovery-in-Prime-and-Square-Cyclic-Dimensions.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

In prime local dimensions, a Clifford circuit attains unrestricted stabilizer recovery fidelity at every whole-qudit discard budget. In perfect-square cyclic dimensions the paper gives an exact separation. For two copies of its ququart example, the optimal native Clifford squared fidelities with zero, one, and two discarded ququarts are \(1/16\), \(1/4\), and \(1\). An unrestricted isometry already attains one with no discard. A separate repeated-prime example retains a gap at every discard budget. These are ideal-model circuit predictions.

## Reproduce locally

Run from the project directory with Python 3 and NumPy, and with pdfLaTeX and BibTeX for the PDF.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_native_gap.py
python3 tests/check_composite.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_permanent_gap.py
sh paper/build.sh --check
```

Inputs and circuits are generated locally. Randomized tests use fixed seeds. The PDF check assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies only to the original tests and build script.
