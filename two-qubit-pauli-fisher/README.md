# Classifying Fisher Loss for Six Pauli Scores on Two Qubits

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Two-Qubit-Pauli-Fisher.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Two-Qubit-Pauli-Fisher.bib) · [RIS](Two-Qubit-Pauli-Fisher.ris)

For full collective two-qubit tomography at the maximally mixed state, the paper classifies all 5,005 ways to retain six Pauli scores. Among them, 2,730 have logarithmic omitted Fisher loss, 2,160 have squared-logarithmic loss, and 115 have inverse-slack loss. The orders hold for all positive weights on the retained space. The proof gives a graph rule, integer rank and coupling witnesses, and a leading-coefficient integral for the Gaussian determinant class.

- Run **sh test.sh --examples** with Python 3 to reproduce [test-results.txt](test-results.txt). The verifiers use the standard library.
- Run **sh paper/build.sh** with LaTeX and BibTeX.
- Run **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. The enumeration is exact and concerns a mathematical tomography model.
