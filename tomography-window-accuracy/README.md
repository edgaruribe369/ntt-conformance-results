# A Sharp Accuracy Law for Compact Quantum Tomography Windows

Edgar Uribe · 28 December 2026 · Research preprint

[Paper (PDF)](paper/Tomography-Window-Accuracy.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Tomography-Window-Accuracy.bib) · [RIS](Tomography-Window-Accuracy.ris)

The relative excess of the best translated window supported on a radius \(R\) falls at the sharp exponential rate \(\sqrt{2}\pi\) in \(R\). The spin readout converts this into a pure ancillary dimension of order \(\log(1/\varepsilon)\) for a relative tolerance \(\varepsilon\) on the limiting Fisher trace deficit. The lower bound concerns the window radius within the stated family.

For 1,024 qubit copies, the modeled excess deficit is 1.34% at ancillary dimension four and 0.41% at dimension eight. These examples concern a local statistical model at the maximally mixed state.

## Reproduce

Run from this directory. The validator uses Python 3, NumPy, and mpmath. The manuscript uses pdfLaTeX, BibTeX, and the standard AMS packages.

    sha256sum -c SHA256SUMS
    sh test.sh
    sh paper/build.sh

[test-results.txt](test-results.txt) records the reference output. The original code is MIT licensed. Cite Edgar Uribe using the BibTeX or RIS entry above.
