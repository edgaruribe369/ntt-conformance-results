# Three-Basis Guessing and Chirp Parity

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Chirp-Memory-Parity.pdf) · [BibTeX](Chirp-Memory-Parity.bib) · [RIS](Chirp-Memory-Parity.ris)

A receiver with bounded quantum memory reaches the weighted guessing bound for mutually unbiased bases exactly when the selected transition minors are unitary after normalization and compose consistently across every triple. For cyclic position, Fourier and quadratic-chirp bases in odd prime-power dimension \(d=p^a\), a memory of size \(k>1\) reaches the bound exactly when \(k=p^r\) and \(a-r\) is even.

At dimension 27, a nine-dimensional memory can reach the bound for every pair of settings, while the triple has a strict deficit. A separate worked example gives a modeled sampling test for certifying Schmidt number at least three. The paper includes proofs, and the checks use synthetic inputs from the stated bases.

## Reproduce

From this directory, run these commands with Python 3, pdfLaTeX and BibTeX installed.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The PDF uses a fixed default build timestamp. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
