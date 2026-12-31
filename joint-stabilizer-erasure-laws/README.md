# Joint Erasure Laws for Overlapping Stabilizer Supports

**Edgar Uribe · 31 December 2026**

[Preprint](paper/Joint-Stabilizer-Erasure-Laws.pdf) · [BibTeX](Joint-Stabilizer-Erasure-Laws.bib) · [RIS](Joint-Stabilizer-Erasure-Laws.ris)

The preprint gives a joint model of different erasure patterns applied to one uniform random stabilizer code of prime local dimension. A single random alternating form tracks the commutators across all erased supports. An explicit error bound controls the entire family. Forward and reverse kernels describe nested erasures.

In the binary critical window, the first imperfect erasure exposes two new logical Pauli dimensions with limiting probability about 0.341 for an even check count and 0.159 for an odd count. Worked overlapping erasures show how two choices can leave different, noncommuting classical observables. These are mathematical ensemble predictions.

## Reproduce

Run with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

Standard-library tests enumerate finite constraint matrices and shared forms, compare forward and reverse transition laws, and check the first-failure and overlap examples. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
