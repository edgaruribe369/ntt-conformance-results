# Singular Fisher Faces and the Cost of Ignoring Parameters

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Singular-Fisher-Faces.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Singular-Fisher-Faces.bib) · [RIS](Singular-Fisher-Faces.ris)

A singular Fisher weight can have a finite optimum or can force loss in the omitted parameters to diverge. The paper gives a full face criterion, a Gaussian rigidity theorem, and parity-dependent rates under full internal support. Worked qutrit and five-level models illustrate the kernel and inverse-moment obstructions. Another full-qudit example has finite contact outside the full-support hypothesis.

- Run **sh test.sh** with Python 3 and NumPy 2.0 or later for the Schur, covariance and rank-defect checks.
- Run **sh test.sh --examples** to reproduce model calculations in [test-results.txt](test-results.txt).
- Run **sh paper/build.sh** with LaTeX and BibTeX, or **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. The examples concern mathematical models.
