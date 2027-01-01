# Block Measurements of Cyclic Prime-Square Stabilizers

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Cyclic-Prime-Square-Block-Measurements.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

For a uniform free stabilizer of cyclic \(p^2\)-level qudits, the preprint determines the joint law of the surviving stabilizer type and the number of supported measurement records after measuring a block. It gives an independent sequential law in which nonfree modes can appear or disappear, a finite-width comparison, a rare-defect asymptotic, and an exact measurement-record collision probability.

When two of three cyclic ququarts are measured, exhaustive enumeration gives a final nonfree survivor with probability \(7/96\). A nonfree mode appears at the first measurement and disappears at the second with probability \(1/60\). These are ideal-model predictions.

## Reproduce locally

From the project directory, run these checks with Python 3.10 or later.

```sh
python3 tests/check_transitions.py
python3 tests/check_block_vs_sequential.py
sh paper/build.sh
sh paper/build.sh --check
```

The first script enumerates primitive measurement directions across 21 module orbits, all 8640 free three-ququart modules, and additional binary and odd-prime lift fibers. The second compares 162 exact block and sequential joint laws and tests the feasible support pairs and measurement-record collision formula. Both scripts generate all data locally and use only the Python standard library.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers original code only.
