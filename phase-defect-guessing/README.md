# Phase Defects in Quantum-Memory Guessing

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Phase-Defect-Guessing.pdf) · [BibTeX](Phase-Defect-Guessing.bib) · [RIS](Phase-Defect-Guessing.ris)

A weighted guessing-score deficit bounds how far the selected transition minors can be from consistent unitary transitions. The bound covers arbitrary receiver POVMs. For cyclic chirps in cubic prime-power dimensions, the phase spectrum of the cycle is given by the middle digits, and the optimal phase discrepancy among pairwise-unitary label triples can be computed exactly.

In dimension 27 with nine-dimensional memory, the exact fair score for pairwise-unitary supports is about 0.712386. The paper also gives an independent, smaller certified gap from the comparison bound for completely unrestricted receiver POVMs. These are modeled scores.

## Reproduce

From this directory, using Python 3, a C++17 compiler named `c++`, pdfLaTeX and BibTeX:

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The mask certificate uses rational bounds for trigonometric functions and enumerates integer lower bounds across all size-nine masks containing zero. The tests also check the exact phase constructions against direct complex phase sums. The PDF uses a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
