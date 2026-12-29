# Global Weight Optimality at the Ten-Score Pauli Crossing

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Global-Ten-Score-Fisher-Weights.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Global-Ten-Score-Fisher-Weights.bib) · [RIS](Global-Ten-Score-Fisher-Weights.ris) · [Test results](test-results.txt)

This preprint proves unrestricted global optimality of the effective inverse weight for the exceptional 60-member ten-score Pauli orbit, with an explicit uniform quadratic loss penalty. The key step is a sharp Haar rotation-coordinate bound for polynomials, applied to the compressed trace under the squared-defect tilt.

The tests use exact rational beta and quaternion moments and independent deterministic quadrature for a weight outside the earlier spectral region. The coefficient and the numerical example concern the collective Gaussian limit model.

Run the tests with Python 3 and NumPy. Build the PDF with pdfLaTeX and BibTeX.

```sh
./test.sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
