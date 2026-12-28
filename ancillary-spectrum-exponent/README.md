# A Reverse-Entropy Law for Mixed Ancillas in Quantum Tomography

Edgar Uribe · 28 December 2026 · Research preprint

[Paper (PDF)](paper/Ancillary-Spectrum-Exponent.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Ancillary-Spectrum-Exponent.bib) · [RIS](Ancillary-Spectrum-Exponent.ris)

For independent copies of a full-rank, nonuniform ancillary state with spectrum \(p\), the optimal relative excess in Fisher trace deficit decays with exponent \(D(U\|p)\), where \(U\) is uniform on the single-register spectrum. This holds at the maximally mixed tomography center in every fixed local dimension when the logarithm of the number of tomographed copies is sublinear in the number of ancillary copies.

Finite-copy upper and lower bounds use ordered spectral tails. The same comparison gives a normalized free-energy rate for suitable local Gibbs registers, including Hamiltonians with noncommuting interaction terms across groups. The numerical examples evaluate ranked spectral masses and finite partition functions.

## Reproduce

Run from this directory with Python 3, NumPy and SciPy. The paper uses pdfLaTeX, BibTeX and the standard AMS packages.

    sha256sum -c SHA256SUMS
    sh test.sh
    sh paper/build.sh

[test-results.txt](test-results.txt) records the reference output. The original code is MIT licensed. Cite Edgar Uribe using the BibTeX or RIS entry above.
