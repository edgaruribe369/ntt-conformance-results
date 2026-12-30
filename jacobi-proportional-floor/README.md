# Variance Floors for Proportional-Rank Haar Fisher Scores

Edgar Uribe · Research preprint · December 29, 2026

[Paper PDF](paper/Jacobi-Proportional-Floor.pdf) · [LaTeX](paper/main.tex) ·
[Bibliography](paper/references.bib) · [Jacobi traces](paper/traces.tex) ·
[Score limit](paper/score.tex) · [Variance floor and example](paper/floor.tex)

At proportional residual rank, the calibrated real Haar Fisher score
has a limiting Gaussian term plus a centered chi-square term. The
paper calculates the best nonnegative, mean-preserving mark and the
positive variance floor, and connects the result to the dilute-rank
Gaussian limit.

## Reproduce

Run six deterministic arithmetic and quadrature checks with Python 3
and the standard library.

    ./test.sh

The optional conditional-score simulation requires NumPy and SciPy,
tested with versions 2.3.5 and 1.17.0.

    python3 tests/benchmark_proportional_scores.py --samples 1600 --seed 14027

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

    ./paper/build.sh
    sha256sum -c SHA256SUMS

The results describe the modeled real Haar setting distribution.

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Proportional-Floor.bib) ·
[RIS](Jacobi-Proportional-Floor.ris)

MIT applies to the original code under [LICENSE](LICENSE).
