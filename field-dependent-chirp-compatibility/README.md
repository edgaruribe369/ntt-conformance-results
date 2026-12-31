# Field-Dependent Compatibility of Three Chirp Measurements

Edgar Uribe · 31 December 2026

[Preprint PDF](paper/Field-Dependent-Chirp-Compatibility.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [BibTeX citation](Field-Dependent-Chirp-Compatibility.bib) · [RIS citation](Field-Dependent-Chirp-Compatibility.ris)

The paper derives exact joint-measurability criteria for independently noisy position, Fourier and quadratic chirp measurements in hyperbolic binary dimensions and for both chirp triples in dimension five. For canonical cyclic chirps in every odd prime dimension at least seven, a quantitative certificate separates the compatible score from the weighted spectral ceiling.

The examples include an exact four-dimensional parent and an explicit gap certificate in dimension thirteen. The checks use model data only.

## Reproduce

Run with Python 3, pdfLaTeX, and BibTeX.

```sh
python3 tests/check_field_chirps.py
sh paper/build.sh
sh paper/build.sh --check
```

The byte comparison assumes the same TeX toolchain. The MIT license applies to original code only.
