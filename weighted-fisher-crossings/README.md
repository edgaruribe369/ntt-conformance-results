# Optimal Retained Weights at Fisher Crossings

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Fisher-Crossing-Weights.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Fisher-Crossing-Weights.bib) · [RIS](Fisher-Crossing-Weights.ris) · [Test results](test-results.txt)

For product-Pfaffian Gaussian Fisher models, the inverse weight compressed to a two-dimensional null plane determines how the leading omitted-loss coefficient changes. The paper proves the transport formula, solves the fixed-plane optimization with or without a condition-number bound, and gives an exact chi-square law for full-complement Pauli paths. In a 360-member two-qubit Pauli orbit with moving null planes, assigning weight 3/4 to the unique degree-one retained Pauli globally minimizes the leading coefficient. In a separate 90-member orbit with moving planes, identity is optimal.

The numerical examples evaluate the Gaussian limit model. The inputs are Pauli labels and standard Gaussian laws specified in the paper.

Run the tests with Python 3 and NumPy. The tests check weighted skew singular values, Pauli-label identities, the moving-plane conditional moments, and convergence of deterministic quadrature.

```sh
./test.sh
python3 tests/check_pauli_paths.py
```

Build the PDF with pdfLaTeX and BibTeX, or verify the release with the checksum manifest.

```sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
