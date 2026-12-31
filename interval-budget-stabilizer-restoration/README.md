# Interval Budgets for Stabilizer Erasure Restoration

Edgar Uribe · 31 December 2026

[Preprint PDF](paper/Interval-Budget-Stabilizer-Restoration.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [BibTeX citation](Interval-Budget-Stabilizer-Restoration.bib) · [RIS citation](Interval-Budget-Stabilizer-Restoration.ris)

On a fixed erasure envelope, the preprint optimizes the number of optional sites that can be withheld from the erasure mask using at most a given number of intervals while a specified logical loss persists. Each interval union uses a common logical representative. The proofs give a fixed-budget Poisson limit and growing-budget Gaussian or cutoff-modified limits, with transfer by whole-family approximation to the random stabilizer ensemble. The worked examples are conditional ensemble-model calculations.

## Reproduce

Run the checks with Python 3 and compile with pdfLaTeX and BibTeX.

```sh
python3 tests/check_interval_budgets.py
sh paper/build.sh
sh paper/build.sh --check
```

The byte comparison assumes the same TeX toolchain. The MIT license applies to original code only.
