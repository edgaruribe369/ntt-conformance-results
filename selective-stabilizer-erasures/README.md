# Selective Erasure Thresholds for Random Stabilizer Codes

**Edgar Uribe | 31 December 2026**

[Preprint PDF](paper/Selective-Stabilizer-Erasures.pdf) | [Source](paper/manuscript.md) | [BibTeX](Selective-Stabilizer-Erasures.bib) | [RIS](Selective-Stabilizer-Erasures.ris)

For a fixed erasure core and optional sites, the preprint derives the smallest erased support that preserves a specified logical loss of a uniform random prime-qudit stabilizer code. The Gaussian law counts candidate representatives while retaining the correlations of coherent-loss planes.

With a binary one-dimensional quotient and two optional sites, the probability that at most one optional erasure suffices is 175/256 with one local stabilizer and 112/256 without one. These are exact ensemble-model probabilities.

## Reproduce

Run with Node.js, using only the standard library.

    node tests/check.mjs
    node paper/render.mjs --check

Run the renderer without the flag to regenerate the PDF from the manuscript source. The tests enumerate finite site maps and check the count polynomial, dependence and coherent-loss example. The MIT license applies to original code only.
