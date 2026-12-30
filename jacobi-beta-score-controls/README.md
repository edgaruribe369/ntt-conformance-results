# Exact Beta Controls for Haar Fisher Scores

Edgar Uribe · Research preprint · December 29, 2026

[Paper PDF](paper/Jacobi-Beta-Score-Controls.pdf) · [LaTeX](paper/main.tex) ·
[Bibliography](paper/references.bib) · [Limit laws](paper/limits.tex) ·
[Moment proof](paper/proof.tex) · [Worked example](paper/example.tex)

Shape-conditioned overlap powers have exact scalar beta means. Subtracting
their centered versions gives a hierarchy of variance reductions at
proportional rank. The paper derives the limiting laws, shows when a mark
saves a control, and proves that a further weighting adjustment removes
the leading fluctuation while preserving the target mean.

## Reproduce

Run the eight deterministic exact-arithmetic checks with Python 3.

    ./test.sh

The optional seeded conditional-score simulation requires NumPy and SciPy,
tested with versions 2.3.5 and 1.17.0.

    python3 tests/benchmark_spectral_control.py --samples 1600 --seed 14027

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

    ./paper/build.sh
    sha256sum -c SHA256SUMS

The numerical results concern the modeled Haar setting distribution.

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Beta-Score-Controls.bib) ·
[RIS](Jacobi-Beta-Score-Controls.ris)

MIT applies to the original code under [LICENSE](LICENSE).
