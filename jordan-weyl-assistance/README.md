# Jordan Blocks and Separable Outcomes in Weyl Assistance

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Jordan-Blocks-and-Separable-Outcomes-in-Weyl-Assistance.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Jordan-Blocks-and-Separable-Outcomes-in-Weyl-Assistance.bib) · [RIS citation](../papers/cite/Jordan-Blocks-and-Separable-Outcomes-in-Weyl-Assistance.ris)

The pure helper effects that give separable receivers have an exact Weyl-label classification for every invertible midpoint matrix over an odd prime field, including nontrivial Jordan blocks. The largest dimension of a linear space of always-separable pure effects is p raised to the larger geometric multiplicity of the eigenvalues +1 and −1. The paper also gives a local readout for arbitrary joint logical states in the two sign codes.

For two qutrit sites and a length-two +1 Jordan block, a flat first site tensored with an arbitrary pure second site gives a separable receiver state. The flat superposition along the moving coordinate line instead yields a qutrit Bell factor. Coupling two sign quotients through a joint logical Bell state yields an exact Bell pair under the specified readout. These statements concern ideal mathematical models.

## Reproduce locally

Use Python 3.8 or newer with NumPy, and TeX Live with pdfLaTeX and BibTeX. Run from this directory.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_singular_blocks.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_logical_transport.py
sh paper/build.sh --check
```

The tests use synthesized inputs and compare the finite-field predictions with numerical matrix calculations. They use no measured data or network services. The PDF rebuild check compares bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in `tests/` and `paper/build.sh`.
