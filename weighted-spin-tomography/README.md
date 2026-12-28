# Weighted Fisher Deficits in Collective Qubit Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Weighted-Spin-Tomography.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Weighted-Spin-Tomography.bib) · [RIS](Weighted-Spin-Tomography.ris)

The paper gives a finite-spin lower bound for every positive Fisher weight and an explicit variable-width measurement for axial weights. At fixed tolerance in the leading coefficient, a pure ancillary dimension independent of copy count suffices. The same bound determines the whole limiting deficit matrix at an attaining weight. An exact spin-one calculation shows how the finite optimum differs from the large-spin coefficient.

- Run **sh test.sh** with Python 3 and NumPy 2.0 or later to check the compact frame, weighted Fisher contraction and exact Schur average.
- Run **sh test.sh --examples** to reproduce the modeled numerical results in [test-results.txt](test-results.txt).
- Run **sh paper/build.sh** with LaTeX and BibTeX, or **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. The examples use modeled measurement probabilities and contain no hardware data.
