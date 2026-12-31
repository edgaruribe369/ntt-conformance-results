# Conditioned Joint Erasure Laws with Local Stabilizers

**Edgar Uribe · 31 December 2026**

[Preprint](paper/Conditioned-Stabilizer-Erasures.pdf) · [BibTeX](Conditioned-Stabilizer-Erasures.bib) · [RIS](Conditioned-Stabilizer-Erasures.ris)

The preprint gives an exact conditional coordinate sampler for multiple erasures of a single uniform stabilizer code of prime local dimension. Keeping the local stabilizer subgroup yields a reverse Markov description with explicit fixed-logical-size approximation error. The quotient size and form alone can lose this Markov property.

In a finite binary example, a shared logical bit persists after removing one site from the erased support with conditional probability 1/5 without a local stabilizer and 2/5 with one. For a single logical qubit, the limiting probability of bypassing a shared classical stage along the entire erasure sequence is approximately 0.161720 for an even number of checks and 0.123994 for an odd number. These are mathematical ensemble predictions.

## Reproduce

Run with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The standard-library tests enumerate small stabilizer and flagged-space instances and check the limiting parity formula with rational intervals. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
