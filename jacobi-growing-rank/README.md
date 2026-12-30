# Gaussian Crossover for Growing-Rank Haar Measurement Scores

Edgar Uribe · Research preprint · December 29, 2026

[Paper PDF](paper/Jacobi-Growing-Rank.pdf) · [LaTeX](paper/main.tex) ·
[Bibliography](paper/references.bib) · [Calibration and expansion](paper/expansion.tex) ·
[Shape estimates](paper/shape.tex) · [Limit proof](paper/proof.tex) ·
[Worked example](paper/example.tex)

The calibrated real Haar measurement score has a simultaneous Gaussian limit
when residual rank \(r\) increases with \(r^3/m\to0\). Its variance is of order
\(1/(m^3r)\). The theorem quantifies the extra variance from mark error at
order \(1/\sqrt{mr}\), with a calibration example that preserves the exact
mean.

## Reproduce

Run the exact arithmetic and quadrature checks with Python 3 and the
standard library.

    ./test.sh

The optional seeded Bartlett simulation uses NumPy, tested with version 2.3.5.
It computes a cubic proxy from modeled Jacobi shapes.

    python3 tests/benchmark_growing_shapes.py --samples 6000 --seed 2208

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

    ./paper/build.sh
    sha256sum -c SHA256SUMS

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Growing-Rank.bib) ·
[RIS](Jacobi-Growing-Rank.ris)

MIT applies to the original code under [LICENSE](LICENSE).
