# Sharp Two-Control Variance Rates for Haar Fisher Scores

Edgar Uribe · Research preprint · December 30, 2026

[Paper PDF](paper/Jacobi-Two-Control-Optimum.pdf) · [LaTeX](paper/main.tex) ·
[Bibliography](paper/references.bib) · [Generic variance](paper/generic.tex) ·
[Moment proof](paper/moments.tex) · [Exceptional mark](paper/exception.tex) ·
[Worked example](paper/example.tex)

With only the first two exactly centered beta controls, the optimal
proportional-rank variance is generically of order \(r^{-6}\). The exact
\(1:5\) effective mass ratio yields order \(r^{-8}\), which is also
sharp when the unit-sum mark and both control weights are optimized
together. All the controls preserve the finite-dimensional mean.

## Reproduce

Run the ten deterministic exact-arithmetic checks with Python 3.

    ./test.sh

The optional modeled Jacobi quadrature benchmark requires NumPy and SciPy
(tested with versions 2.3.5 and 1.17.0).

    python3 tests/benchmark_two_control_optimum.py --samples 1600 --seed 28071

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

    ./paper/build.sh
    sha256sum -c SHA256SUMS

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Two-Control-Optimum.bib) ·
[RIS](Jacobi-Two-Control-Optimum.ris)

MIT applies to the original code under [LICENSE](LICENSE).
