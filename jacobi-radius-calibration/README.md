# Radius Calibration for Growing-Rank Haar Fisher Scores

Edgar Uribe · Research preprint · December 29, 2026

[Paper PDF](paper/Jacobi-Radius-Calibration.pdf) · [LaTeX](paper/main.tex) ·
[Bibliography](paper/references.bib) · [Jacobi trace proof](paper/traces.tex) ·
[Calibration proof](paper/calibration.tex) · [Worked example](paper/example.tex)

At residual rank of order \(m^{1/3}\), exact quadratic cancellation at equal
eigenvalues leaves a quadratic fluctuation from the quartic response at the
typical spectral radius. Reducing the common-axis mark by \(c_2r/m\) restores
the cubic Gaussian variance of order \(1/(m^3r)\) for \(r=o(\sqrt m)\). The
mean-preserving example gives both the predicted variance penalty and a
direct quadrature check of the correction.

## Reproduce

Run the exact beta arithmetic and score quadrature checks with Python 3
and the standard library.

    ./test.sh

The optional seeded simulation uses NumPy, tested with version 2.3.5.
It samples exact Jacobi shapes and compares fourth-order score proxies.

    python3 tests/benchmark_critical_shapes.py --samples 5000 --seed 448

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

    ./paper/build.sh
    sha256sum -c SHA256SUMS

The variances describe exact conditional averages in a modeled
random-setting experiment.

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Radius-Calibration.bib) ·
[RIS](Jacobi-Radius-Calibration.ris)

MIT applies to the original code under [LICENSE](LICENSE).
