# Optimal Weights and Stability for Moving Fisher Planes

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Moving-Fisher-Plane-Stability.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Moving-Fisher-Plane-Stability.bib) · [RIS](Moving-Fisher-Plane-Stability.ris) · [Test results](test-results.txt)

For the 90-member eight-score Pauli orbit in the collective Gaussian Fisher model, the paper gives the complete family of optimal inverse retained weights, the full transverse loss spectrum, and a minimal 13-plane exact certificate. The linear-space and spectral results extend to product planes built from arbitrary real sphere dimensions.

The tests use exact rational sphere moments, modular rank computations, and finite sphere cubature computed locally. The worked example is a deterministic evaluation of the mathematical limit model. Pauli labels, input laws, and the certificate points are in the paper.

Run the tests with Python 3, NumPy, and SymPy. Build the PDF with pdfLaTeX and BibTeX.

```sh
./test.sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
