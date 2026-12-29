# Fisher Penalties at Intersecting Pfaffian Zeros

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Product-Pfaffian-Fisher.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Product-Pfaffian-Fisher.bib) · [RIS](Product-Pfaffian-Fisher.ris)

When a scored Pfaffian is a product of linearly independent Gaussian factors, the skew Pfaffian adjugate times the omitted coupling determines which intersections contribute to the precision tradeoff. The paper gives the exact logarithmic degree and leading coefficient. An exact enumeration certifies the squared logarithm for 360 six-score Pauli sets on two qubits. A separate Gaussian quadrature checks a worked support coefficient.

- Run **sh test.sh --examples** with Python 3 and NumPy to reproduce [test-results.txt](test-results.txt).
- Run **sh paper/build.sh** with LaTeX and BibTeX.
- Run **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. The calculations use exact Pauli algebra and mathematical models.
