# Uniform-Dimension Embeddings for Finite-Field Chirps

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Uniform-Chirp-Embedding.pdf) · [BibTeX](Uniform-Chirp-Embedding.bib) · [RIS](Uniform-Chirp-Embedding.ris)

For every odd prime \(p\), the construction attains the position/Fourier/chirp guessing bound at quantum-memory size \(4p^2\). It uses a split quadratic space of dimension 28 over \(\mathbb F_p\) when \(p\equiv3\pmod4\), or dimension 30 when \(p\equiv1\pmod4\).

The label Gram decomposes by polynomial degree. Its two nondegenerate parts are split and have ranks 12 and either 16 or 18. The resulting dimensions are exact for these transition tables when each setting's labels span a totally isotropic space, even after rephasing each basis vector by a \(p\)-th root of unity.

## Reproduce

From this directory, with Python 3, pdfLaTeX and BibTeX installed:

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The tests use Python's standard library. They verify the Hadamard and cycle identities by residue counts, reconstruct the full label Gram at small primes, and check its split rank and rephasing lower bound. The scores are exact model predictions. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
