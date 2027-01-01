# Classical Feedback for Native Cyclic Stabilizer Recovery

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Classical-Feedback-for-Native-Cyclic-Stabilizer-Recovery.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The preprint determines the best squared fidelity for compressed measurement feedback in a family of native cyclic stabilizer states. With four possible input labels and three messages, deterministic feedback gives \((2+\sqrt2)^2/16\). A Pauli measurement can generate the needed randomness internally so that three adaptive schedules attain \(3/4\). Additive readout noise has an exact fidelity determined by its most likely error. These are ideal-model predictions.

## Reproduce locally

Run from the project directory with Python 3 and NumPy, and with pdfLaTeX and BibTeX for the PDF.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_records.py
python3 tests/check_cardinality.py
sh paper/build.sh --check
```

Inputs are generated locally. Randomized tests use fixed seeds. The PDF check assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to the original tests and build script.
