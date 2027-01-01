# Joint Norm and Entanglement Laws for Stabilizer Repeater Chains

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Stabilizer-Repeater-Norm-Laws.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Tests](tests)

The preprint gives the joint distribution of the normalized squared contraction norm and endpoint EPR rank for uniform stabilizer tensors on a line. The critical law is obtained by Poisson marking of the limiting rank process, with an explicit finite-width error bound. Large positive norms favor small ranks. Even all integer norm moments within every rank class leave the limiting joint law undetermined.

In a binary chain, permuting the widths from (1,2,1) to (1,1,2) removes the norm-four atom while preserving the endpoint rank distribution conditional on nonzero contraction. At binary critical exposure one, the ideal-model norm-one and norm-two probabilities are about 0.665875 and 0.131173.

## Reproduce locally

Run from the project directory.

```sh
python3 tests/check_norm.py
python3 tests/check_finite_pgf.py
python3 tests/check_rounded.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests use Python 3.10 or later and only its standard library. They check exact binary and ternary contractions, rational finite generating functions, and critical probabilities with controlled numerical truncation. No external datasets are required.

The build uses pdfLaTeX and BibTeX. The byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers the original code only.
