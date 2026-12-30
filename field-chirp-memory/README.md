# Finite-Field Chirps and Non-Prime-Power Quantum Memory

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Field-Chirp-Memory.pdf) · [BibTeX](Field-Chirp-Memory.bib) · [RIS](Field-Chirp-Memory.ris)

The paper characterizes exactly which prime-power quantum memories reach the position/Fourier/chirp guessing bound over odd-characteristic vector spaces. It classifies attaining affine label triples and shows how compatible prime-root phase transitions can be realized inside a split quadratic space.

A construction using Tao's order-six ternary Hadamard matrix reaches the bound with memory size 36 in dimension \(3^{28}\). More generally, split chirp triples attain at memory size \(4p^2\) for every odd prime \(p\) in a sufficiently large dimension. In dimension 25, five-dimensional memory reaches the bound for the vector-space construction and falls strictly short for the cyclic construction.

## Reproduce

From this directory, with Python 3, pdfLaTeX and BibTeX installed:

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The tests use integer arithmetic for the phase identities and reconstruct the 108-by-108 Gram matrix of the ternary example from 28 coordinates. They also check quinary coordinate labels and ternary affine labels. The examples are modeled. No hardware data or external computation is used.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
