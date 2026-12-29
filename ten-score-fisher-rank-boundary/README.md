# Rank Thresholds for Singular Pauli Fisher Weights

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Ten-Score-Fisher-Rank-Boundary.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Ten-Score-Fisher-Rank-Boundary.bib) · [RIS](Ten-Score-Fisher-Rank-Boundary.ris) · [Test results](test-results.txt)

This preprint determines the minimum rank of an effective singular inverse weight with finite Fisher boundary coefficient in the exceptional ten-score Pauli orbit. It proves a single-logarithm ridge law for almost every rank-two support and an exact squared-logarithmic law for a fixed rank-two projector.

The tests cover exact frame identities and Haar moments, direct and elliptic phase integration, and local quadrature. Their outputs describe the collective Gaussian model.

Run the tests with Python 3, NumPy and SciPy. Build the PDF with pdfLaTeX and BibTeX.

```sh
./test.sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
