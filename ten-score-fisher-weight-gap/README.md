# An Unattainable Fisher Bound at the Ten-Score Pauli Crossing

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Ten-Score-Fisher-Weight-Gap.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Ten-Score-Fisher-Weight-Gap.bib) · [RIS](Ten-Score-Fisher-Weight-Gap.ris) · [Test results](test-results.txt)

For the exceptional 60-member ten-score Pauli orbit, this paper derives the exact tilted soft Gram law, solves the row-factor weight problem, and proves an explicit positive separation between any fixed weight and the integrated pointwise optimum. The unrestricted optimum is bounded on both sides.

The tests use the public Pauli labels, exact rational moments and interval enclosures, local Gaussian and rotation calculations, and deterministic quadrature. The numerical estimates concern the collective Gaussian limit model.

Run the tests with Python 3 and NumPy. Build the PDF with pdfLaTeX and BibTeX.

```sh
./test.sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
