# The Attainable Fisher Deficit Region for Collective Qubit Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Fisher-Deficit-Region.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Fisher-Deficit-Region.bib) · [RIS](Fisher-Deficit-Region.ris)

The paper characterizes the complete finite matrix region of leading Fisher deficits at the maximally mixed qubit state. It proves that each finite boundary has a unique positive definite weight up to scale. A terminal projective construction realizes prescribed positive semidefinite increments using recorded reflection branches. The two-direction tradeoff quantifies how the third score must deteriorate near the singular optimum.

- Run **sh test.sh** with Python 3 and NumPy to check reflected score matrices, finite coherent-cubature resolution, weighted support and singular slopes.
- Run **sh test.sh --examples** to reproduce [test-results.txt](test-results.txt). The checks use modeled spin measurements.
- Run **sh paper/build.sh** with LaTeX and BibTeX, or **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. Mathematical sources are credited in the preprint.
