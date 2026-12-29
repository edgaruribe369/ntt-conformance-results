# Eight Retained Pauli Scores in Two-Qubit Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Eight-Two-Qubit-Fisher.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Eight-Two-Qubit-Fisher.bib) · [RIS](Eight-Two-Qubit-Fisher.ris)

For collective two-qubit tomography at the maximally mixed state, the paper classifies all 6,435 ways to retain eight Pauli scores. The omitted Fisher deficit grows logarithmically in 6,225 choices, as a cubed logarithm in 90, and inversely with slack in 120. These orders hold for all positive retained weights. The paper gives exact orbit certificates and a leading coefficient for the cubed-logarithm orbit.

- Run **sh test.sh --examples** with Python 3 to reproduce [test-results.txt](test-results.txt).
- Run **sh paper/build.sh** with LaTeX and BibTeX.
- Run **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. The enumeration and examples concern the mathematical Gaussian model.
