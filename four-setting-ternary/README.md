# Four-Setting Ternary Chirp Guessing at Optimal Dimension

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Four-Setting-Ternary.pdf) · [BibTeX](Four-Setting-Ternary.bib) · [RIS](Four-Setting-Ternary.ris)

A twelve-dimensional memory attains the guessing bound simultaneously for position and all three scalar ternary chirp settings in Hilbert dimension \(3^{11}\). This meets a lower bound that holds for unrestricted labels. More generally, the paper constructs optimal-dimensional chirp realizations from compatible signed ternary phase families of order \(3m^2\) for even \(m\) coprime to three.

An exact finite enumeration classifies eight fourth bases extending the displayed fixed phase pair. The paper also proves that three regular ternary Hadamard matrices of order 12 cannot have the required relative phase cosets.

## Reproduce

From this directory, with Python 3, pdfLaTeX and BibTeX:

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The standard-library tests enumerate normalized ternary words, check the exact extension graph, and verify concrete physical phase exponents in 11 field coordinates. The scores are model predictions. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
