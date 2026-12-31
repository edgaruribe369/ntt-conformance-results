# Exact Phase Budgets for Binary Chirp Tomography

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Exact-Chirp-Phase-Budgets.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Reproduction tests](tests/check_budgets.py)

This preprint determines the optimal least Fisher eigenvalue for every phase-setting cap in balanced dimension-16 binary chirp tomography at the maximally mixed state. Six through nine settings attain one third of the real parent’s least positive eigenvalue. Ten through twelve attain half. A six-vertex graph proof establishes the first plateau for any positive parent in the family.

For dimensions $d=4^m\ge16$, the paper also proves exact values for prescribed isotropic omissions, for the $d-1$ cap, and for the $d-2$ cap when the two odd-axis increments are equal and exceed twice the real parent’s bulk eigenvalue. Uniformly sampling any proper support gives less than half. All Fisher values are model predictions for the specified measurement.

## Reproduce locally

Run these commands from the project directory.

```sh
python3 tests/check_budgets.py
sh paper/build.sh
sh paper/build.sh --check
```

The standard-library tests use Python 3.10 or later. They check all 11,440 seven-label omission sets in dimension 16 and enumerate gate-conjugated Pauli spectra with exact arithmetic. The larger checks cover both branches of the two-omission optimum, including balanced dimensions 64 and 256. The gate labels and spectral parameters are constructed in the tests, and no external data are needed.

The build uses pdfLaTeX and BibTeX. The byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers the original code only.
