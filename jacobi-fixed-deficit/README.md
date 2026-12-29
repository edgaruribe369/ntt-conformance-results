# Fixed-Deficit Limits for Haar Sphere Averages

Edgar Uribe · 29 December 2026

[Preprint](paper/Jacobi-Fixed-Deficit.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Fixed-Deficit.bib) · [RIS](Jacobi-Fixed-Deficit.ris)

The real rank-three shape estimator has a fixed-deficit limit governed by the conditional trace of a rank-two Wishart matrix at its eigenvalue gap. A pure moving-axis mark cancels first-order noise. A common-axis weight proportional to the inverse ambient dimension yields a second-order crossover with an explicit limiting variance and tail. The paper includes the exact gap sampler, finite-dimensional quadrature, and comparison to the proportional-dimension limit.

## Reproduction

Run ./test.sh with Python 3 for deterministic checks of the mathematical ensembles. Run ./paper/build.sh with pdfLaTeX and BibTeX to regenerate the preprint. Run sha256sum -c SHA256SUMS to verify the archived files.

The MIT license applies to the original code.
