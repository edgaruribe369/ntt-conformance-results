# Fourier Guessing with Bounded Quantum Memory

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Fourier-Memory-Uncertainty.pdf) · [BibTeX](Fourier-Memory-Uncertainty.bib) · [RIS](Fourier-Memory-Uncertainty.ris)

The exact criterion for attaining the weighted two-basis guessing bound with a \(k\)-dimensional quantum memory is the existence of a Hadamard transition minor of size \(k\). In prime-power cyclic dimension, optimal receiver label sets have reflected digit-tree branch levels. A rounding argument gives an explicit deficit when no spectral minor exists.

The paper compares cyclic and tensor Fourier measurements at dimension 81. Six-dimensional memory attains the bound for four qutrits with tensor Fourier measurements, while the cyclic pair has a strict deficit. A separate worked Schmidt-number test gives ideal-model sampling guarantees under trusted basis choices.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use Python 3 and its standard library. They check finite spectral pairs, weighted maximizing states and their memory marginals, the ternary construction, the quantitative gap example and modeled sampling. The PDF uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
