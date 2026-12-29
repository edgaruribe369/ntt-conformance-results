# Ridge Asymptotics of Haar Projector Compressions

Edgar Uribe · 29 December 2026 · Research preprint

[PDF](paper/Haar-Projector-Ridge-Laws.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Haar-Projector-Ridge-Laws.bib) · [RIS](Haar-Projector-Ridge-Laws.ris) · [Test results](test-results.txt)

The paper gives exact power, logarithmic, and finite ridge limits for the mean determinant-normalized trace of a real Haar projector compression. In the finite regime it derives square-root, ridge-times-logarithm, and linear first correction coefficients. The results include compressions with forced unit eigenvalues and give an ensemble calibration for an exceptional two-qubit Pauli Fisher crossing.

The tests check beta moments and critical coefficients, independent two-plane Jacobi quadrature, and a three-plane codimension-one square-root correction. All examples are evaluations of the stated mathematical model.

Run the tests with Python 3, NumPy and SciPy. Build the PDF with pdfLaTeX and BibTeX.

```sh
./test.sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The [MIT license](LICENSE) applies to the original software. The manuscript and test outputs are excluded.
