# Entanglement Survival in Random Stabilizer Repeater Chains

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Stabilizer-Repeater-Survival.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Reproduction tests](tests/check_chain.py)

An exact transform gives the endpoint EPR distribution for a line of unequal-width links with uniformly random complete stabilizer measurements. The distribution is invariant under permutations of the link widths. For prime local dimension q, the sum of q^(-b) over link widths b determines the critical length. The paper gives a finite-width error bound, explicit survival series, and an intermediate-scale bandwidth law.

For binary links carrying b EPR pairs, the probability of retaining at least one pair after 2^b helpers tends to about 0.508126. These are ideal-model predictions with recorded outcomes.

## Reproduce locally

Run from the project directory.

```sh
python3 tests/check_chain.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests use Python 3.10 or later and only its standard library. They enumerate small binary and ternary networks by exact tableau projection, check all outcomes of a two-helper binary example by Gaussian-integer contraction, and independently evaluate the transform, field-matrix comparison, and scaling predictions. No external datasets are required.

The build uses pdfLaTeX and BibTeX. The byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers the original code only.
