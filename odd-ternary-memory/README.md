# Optimal Ternary Dimension for Twelve-Dimensional Quantum Memory

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Odd-Ternary-Memory.pdf) · [BibTeX](Odd-Ternary-Memory.bib) · [RIS](Odd-Ternary-Memory.ris)

A twelve-dimensional receiver memory attains the ternary position, Fourier and quadratic-chirp guessing bound exactly in odd ambient exponent at least eleven. The general lower bound comes from an Eisenstein determinant valuation. A compatible ternary Hadamard pair and deletion of a hyperbolic plane provide a matching realization.

For the displayed phase family, individually isotropic labels require exponent thirteen with arbitrary ternary rephasings, or fifteen with the original phase tables fixed. The bounds allow arbitrary within-setting pairings.

## Reproduce

From this directory, with Python 3, pdfLaTeX and BibTeX:

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The tests check exact residue counts, phase compatibility, finite-field Gram ranks and explicit labels for both form classes and nonzero slopes. The modeled scores use no hardware data. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
