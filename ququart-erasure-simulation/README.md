# Phase-Dependent Qubit Simulation of Erasure-Flagged Ququart Measurements

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Ququart-Erasure-Simulation.pdf) · [BibTeX](Ququart-Erasure-Simulation.bib) · [RIS](Ququart-Erasure-Simulation.ris)

The preprint gives the full region of setting-dependent erasure efficiencies for exact simulation of three mutually unbiased ququart measurements using a qubit and a classical flag. A fixed-size semidefinite program uses the edges and enabled triangles of a four-vertex graph. There are four classes, distinguished by the number of enabled triangles.

With one enabled triangle, the largest common click efficiency is 5/12. A continuous change of one basis phase can disable the triangle and lower the exact threshold to about 0.3573. For two enabled triangles, rational certificates place the common threshold between 21/50 and 725/1719. The paper also gives a probability-error bound for reusing the reference simulator under a small phase change.

## Reproduce

Run with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The standard-library tests check the phase table, construct and verify the one-triangle simulator outcome by outcome, and check the two-triangle certificates using exact arithmetic. The results are modeled. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
