# Symmetric Extensions at Singular Weyl Slopes

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Symmetric-Extensions-at-Singular-Weyl-Slopes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Symmetric-Extensions-at-Singular-Weyl-Slopes.bib) · [RIS citation](../papers/cite/Symmetric-Extensions-at-Singular-Weyl-Slopes.ris)

We give an exact symmetric-extension criterion for outputs of pure helper effects at every midpoint matrix. Singular receiver coefficients force a product across their nilpotent and invertible sectors. Entangled pure-effect outputs have no three-copy extension on either receiver.

A five-level model with both receiver coefficients singular has zero one-way distillation from Alice to Bob, at least 1/4 ebit per receiver copy in reverse, and an exact Bell filter with success probability 1/10. These are ideal-model predictions.

## Reproduce locally

Use Python 3.8 or newer with NumPy, and TeX Live with pdfLaTeX and BibTeX. Run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_singular_shareability.py
sh paper/build.sh --check
~~~

The script compares Weyl tests with direct common-support linear systems and checks the directional example. It uses synthetic inputs and no network services. The PDF build checks exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and the build script.
