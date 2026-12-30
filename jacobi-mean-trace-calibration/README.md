# Mean-Trace Calibration for Dilute Haar Fisher Scores

Edgar Uribe · Research preprint · December 29, 2026

[Paper PDF](paper/Jacobi-Mean-Trace-Calibration.pdf) ·
[LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) ·
[Shape estimates](paper/concentration.tex) · [Saddle and limit proof](paper/saddle.tex) ·
[Worked example](paper/example.tex)

A closed rational mark gives Gaussian variance of order \(1/(m^3r)\) as
the residual rank grows throughout \(r=o(m)\). It follows by expanding
the conditional radial saddle at the exact mean trace. The former
first-order correction acquires an additional variance term at rank
of order \(m^{3/5}\). The example compares both calibrations at this
threshold while preserving the target mean under normalized marks.

## Reproduce

Run the exact rational and conditional-score quadrature checks with Python 3
and the standard library.

    ./test.sh

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

    ./paper/build.sh
    sha256sum -c SHA256SUMS

The numerical checks use modeled Jacobi conditional densities.

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Mean-Trace-Calibration.bib) ·
[RIS](Jacobi-Mean-Trace-Calibration.ris)

MIT applies to original code under [LICENSE](LICENSE).
