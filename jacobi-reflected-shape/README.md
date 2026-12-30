# Reflection Conditioning for Haar Measurement Scores

Edgar Uribe · Research preprint · December 29, 2026

[Paper PDF](paper/Jacobi-Reflected-Shape.pdf) · [LaTeX](paper/main.tex) ·
[Bibliography](paper/references.bib) ·
[Expansion and density weights](paper/expansion.tex) · [Limit proof](paper/limit.tex) ·
[Rank-four example](paper/example.tex) · [Radius conditioning](paper/radius.tex)

A density-weighted average over opposite residual spectra lowers the variance
of a calibrated real Haar Fisher score from order \(m^{-3}\) to \(m^{-4}\).
The limit combines quartic shape with a sixth-degree term from unequal
reflection probabilities. In the rank-four example, the pure moving-axis
mark has lower variance after reflection than exact finite-dimensional
quadratic cancellation. Conditioning further on the spectral radius gives
a smaller, explicitly calculable variance.

## Reproduce

Run the deterministic quadrature and arithmetic checks with Python 3 and
the standard library.

    ./test.sh

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

    ./paper/build.sh
    sha256sum -c SHA256SUMS

The calculations use the stated Jacobi model for randomized measurement
settings. The variance constants assume exact conditional averaging.

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Reflected-Shape.bib) ·
[RIS](Jacobi-Reflected-Shape.ris)

MIT applies to the original code under [LICENSE](LICENSE).
