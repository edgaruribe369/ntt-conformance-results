# A Persistent Fisher Gap for Projective Qubit Tomography

Edgar Uribe · 28 December 2026 · Research preprint

[Paper (PDF)](paper/Projective-Fisher-Obstruction.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Projective-Fisher-Obstruction.bib) · [RIS](Projective-Fisher-Obstruction.ris)

A projective measurement on the copies alone has a strictly larger leading Fisher trace deficit than unrestricted measurements at the maximally mixed qubit state. The proof allows arbitrary mixing of spin sectors and multiplicities.

A second proof relates the deficit to the rank-one outcome budget, also allowing spin mixing. Combined with earlier upper bounds, the minimum pure ancillary dimension for a finite-copy readout whose deficit is within a factor \(1+\varepsilon\) of the unrestricted minimum is \(\Theta(\min\{\sqrt n,\log(2/\varepsilon)\})\), uniformly for sufficiently large \(n\) and \(0<\varepsilon\le1\).

The numerical checks concern the mathematical model. The explicit constants are certificates for lower bounds.

## Reproduce

Run from this directory. The tests use Python 3, NumPy and SciPy. The manuscript uses pdfLaTeX, BibTeX and the standard AMS packages.

    sha256sum -c SHA256SUMS
    sh test.sh
    sh paper/build.sh

[test-results.txt](test-results.txt) records the reference output. The original code is MIT licensed. Cite Edgar Uribe using the BibTeX or RIS entry above.
