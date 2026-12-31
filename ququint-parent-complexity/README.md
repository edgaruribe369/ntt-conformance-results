# Parent Measurement Complexity of Five-Dimensional Chirp Triples

Edgar Uribe · 31 December 2026

[Preprint PDF](paper/Ququint-Parent-Complexity.pdf) · [LaTeX source and proofs](paper/main.tex) · [References](paper/references.bib) · [BibTeX citation](Ququint-Parent-Complexity.bib) · [RIS citation](Ququint-Parent-Complexity.ris)

At boundary points exposed by strictly positive weights, the two five-dimensional Weyl chirp triples have unique tuple parents with 25 and 100 outcomes respectively. Stochastic classical postprocessing cannot lower these counts. The paper proves the separation at matched visibilities and an outcome-count drop at a limiting pair boundary.

## Reproduce

Run with Python 3, pdfLaTeX, and BibTeX.

```sh
python3 tests/check_ququint_parents.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests reproduce the cyclotomic determinant certificate with exact integer coefficients, check a finite-field specialization and verify the modeled equal-weight marginals and pair limit. The byte comparison assumes the same TeX toolchain. The MIT license applies to original code only.
