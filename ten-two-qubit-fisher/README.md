# Completing the Two-Qubit Pauli Fisher Classification

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Ten-Two-Qubit-Fisher.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Ten-Two-Qubit-Fisher.bib) · [RIS](Ten-Two-Qubit-Fisher.ris)

In collective two-qubit tomography at the maximally mixed state, 2,937 of the 3,003 ten-score Pauli choices have logarithmic omitted Fisher loss, 60 have squared-logarithmic loss, and six have inverse-slack loss. The proof treats dependent factors at a transverse crossing and uses exact Gaussian conditioning for the ordinary cases. A census covers all 32,766 nonempty proper retained Pauli subsets.

- Run **sh test.sh --examples** with Python 3 to reproduce [test-results.txt](test-results.txt).
- Run **sh paper/build.sh** with LaTeX and BibTeX.
- Run **sha256sum -c SHA256SUMS** to verify the released files.

MIT applies to the original code. The exact computations concern the mathematical model.
