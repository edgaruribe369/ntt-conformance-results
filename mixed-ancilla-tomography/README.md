# Mixed Ancillas and Projective Limits in Quantum Tomography

Edgar Uribe · 28 December 2026 · Research preprint

[Paper (PDF)](paper/Mixed-Ancilla-Tomography.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Mixed-Ancilla-Tomography.bib) · [RIS](Mixed-Ancilla-Tomography.ris)

For every fixed local dimension, projective readout has a strictly larger asymptotic Fisher trace deficit than unrestricted measurement, even with a maximally mixed ancilla of arbitrary dimension. The proof permits arbitrary Schur mixing and also covers a flat ancilla with a small unused fraction of Hilbert space.

For qubit tomography and rank-\(r\) flat initialization, the optimal physical dimension scales as \(r\min\{\sqrt n,\log(2/\varepsilon)\}\) at relative tolerance \(\varepsilon\), up to constants. At exact attainment the dimension scales as \(r n^{d(d-1)/4}\) for every initialized spectrum of rank \(r\), with constants that depend only on the local dimension.

The worked qutrit example is a lower bound within a fixed irrep. Reproduction checks concern mathematical models and do not use device measurements.

## Reproduce

Run from this directory with Python 3, NumPy and SciPy. The paper uses pdfLaTeX, BibTeX and the standard AMS packages.

    sha256sum -c SHA256SUMS
    sh test.sh
    sh paper/build.sh

[test-results.txt](test-results.txt) records the reference output. The original code is MIT licensed. Cite Edgar Uribe using the BibTeX or RIS entry above.
