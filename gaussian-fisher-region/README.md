# Gaussian Covariance Representation of the Collective Fisher Deficit Region

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Gaussian-Fisher-Region.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Gaussian-Fisher-Region.bib) · [RIS](Gaussian-Fisher-Region.ris)

The paper characterizes the full leading Fisher deficit matrix region for fixed finite-dimensional tracial models. It proves equivalence with the expectation of a random Gaussian covariance constraint and realizes prescribed positive semidefinite increments by coarse-graining scores on rare recorded branches. Two qutrit examples have identical isotropic cost and incomparable matrix regions.

- Run **sh test.sh** with Python 3 and NumPy to check the qutrit Grams, Gaussian primal and dual covariance witnesses, and conditional score quantization.
- Run **sh test.sh --examples** to reproduce [test-results.txt](test-results.txt). These are model calculations.
- Run **sh paper/build.sh** with LaTeX and BibTeX, or **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. Mathematical sources are credited in the preprint.
