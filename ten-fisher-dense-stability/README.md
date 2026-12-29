# Stability of Dense Weights at a Pauli Fisher Crossing

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Dense-Fisher-Weight-Stability.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Dense-Fisher-Weight-Stability.bib) · [RIS](Dense-Fisher-Weight-Stability.ris) · [Test results](test-results.txt)

For the exceptional 60-member ten-score Pauli orbit, the paper proves unique optimality over a spectral region of dense positive inverse weights and gives an explicit quadratic loss penalty. It also identifies all weights that exactly decouple the soft plane, with an exact coupling spectrum under independent Haar frames.

The companion tests use integer and rational arithmetic for the additive rank calculation, rotation inequalities, and nonlinear stability constants. The coefficient concerns the collective Gaussian limit model.

Run the tests with Python 3 and build the PDF with pdfLaTeX and BibTeX.

```sh
./test.sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
