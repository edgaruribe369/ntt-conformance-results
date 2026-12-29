# The First Nonanalytic Ridge Term in Jacobi Compressions

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Jacobi-Ridge-Nonanalytic.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Ridge-Nonanalytic.bib) · [RIS](Jacobi-Ridge-Nonanalytic.ris) · [Test results](test-results.txt)

This paper gives the exact first fractional-power or power-logarithm term after the finite Taylor part for a trace-weighted Jacobi compression. It includes real and complex Haar projectors, codimension-forced unit eigenvalues, the unregularized power-tail constant, and a worked Pauli Fisher extrapolation error.

The tests use exact rational and gamma checks, local quadrature for real and complex soft-plane examples, and independent validation of a boundary tail coefficient. The Pauli application evaluates a collective Gaussian model.

Run the tests with Python 3, NumPy and SciPy. Build the PDF with pdfLaTeX and BibTeX.

```sh
./test.sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
