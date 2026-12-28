# One Pure Ancillary Qubit Reaches the Optimal Fisher Loss Order

Edgar Uribe · 28 December 2026 · Research preprint

[Paper (PDF)](paper/One-Qubit-Tomography.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](One-Qubit-Tomography.bib) · [RIS](One-Qubit-Tomography.ris)

One pure ancillary qubit gives a fixed projective readout for local mixed-state qubit tomography with a limiting Fisher trace deficit about 1.136 times the unrestricted deficit. The proof uses twofold overlapping polar windows, gives an explicit implementation in the Schur basis, and bounds all three Fisher eigenvalues. A second construction uses finite orthogonal packets and square subdivisions to give an \(O(n^{3/5})\) deficit guarantee on the copies alone.

The numerical examples are local model calculations. The unassisted upper bound improves the previous asymptotic guarantee. At the worked finite sizes, the earlier hard-bin projective construction can achieve higher trace than the new packet construction.

## Reproduce

Run from this directory. The checks use Python and NumPy. The paper uses pdfLaTeX, BibTeX and the standard AMS LaTeX packages.

    sha256sum -c SHA256SUMS
    sh test.sh
    sh paper/build.sh

[test-results.txt](test-results.txt) records the reference output. The original code is MIT licensed. Cite Edgar Uribe using the BibTeX or RIS entry above.
