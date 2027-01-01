# Optimal Pauli Assistance for Mixed Stabilizer Entanglement

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Optimal-Pauli-Assistance-for-Mixed-Stabilizer-Entanglement.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The paper gives the optimal Bell-pair yield for every budget of commuting Pauli checks on a helper holding one part of a mixed stabilizer state. The formula uses finite matrix ranks and holds at all prime dimensions, including qubits. All allowed outcomes have the same Bell yield.

In one ququint example, neither of two different rank-five sectors yields a Bell pair alone. Two jointly measured checks yield one Bell pair in every outcome. Identical copies of either sector still yield none in this measurement model. These are ideal-model predictions.

## Reproduce locally

Run from the project directory with Python 3 and NumPy, and with pdfLaTeX and BibTeX for the PDF.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_helper_measurement.py
python3 tests/check_budget.py
sh paper/build.sh --check
```

Input states and label spaces are generated locally, with fixed seeds for randomized checks. The PDF check assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to the original tests and build script.
