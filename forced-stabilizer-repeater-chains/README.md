# Postselection Bias in Stabilizer Repeater Chains

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Forced-Stabilizer-Repeater-Chains.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Contraction tests](tests/check_contractions.py) · [Spectral tests](tests/check_spectral.py)

The preprint gives the exact probability of nonzero contraction and the joint endpoint EPR distribution for a line of EPR links with independent uniform stabilizer tensors. Permuting link widths preserves the conditional EPR distribution. For binary chains near 2^b helpers at width b, the ideal model gives a nonzero probability of about 0.813385 and a positive EPR yield among the nonzero contractions of about 0.537086. The Born-sampled positive yield tends to about 0.508126.

The paper also gives the exact second moment of the normalized squared contraction norm and shows that moment weighting changes the endpoint rank by likelihood-ratio order.

## Reproduce locally

Run from the project directory.

```sh
python3 tests/check_contractions.py
python3 tests/check_spectral.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests use Python 3.10 or later and only its standard library. They check exact binary and ternary contractions by affine quadratic amplitudes, and independently evaluate the spectral formulas, norm moments, and critical probabilities. The tests construct all inputs locally and require no external datasets.

The build uses pdfLaTeX and BibTeX. The byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers the original code only.
