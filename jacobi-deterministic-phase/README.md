# Deterministic Phase Sampling of Critical Haar Compressions

Edgar Uribe · 29 December 2026

[Preprint](paper/Jacobi-Deterministic-Phase.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Deterministic-Phase.bib) · [RIS](Jacobi-Deterministic-Phase.ris)

A fixed phase grid is unbiased over Haar projectors. Its Gaussian limit has a transition at log N phases per projector, with a cluster-based standard error. With a fixed cap and linear computational budget T, the mean-square optimal phase count is instead proportional to the square root of log T. The dimension-four model gives an explicit covariance correction for the deterministic grid and a lower optimized risk than independent random phases at the same costs. The paper gives a special-function formula for exact phase integration.

## Reproduction

Run ./test.sh with Python 3 for the deterministic arithmetic and quadrature checks. The inputs are mathematical ensembles. Run ./paper/build.sh with pdfLaTeX and BibTeX to regenerate the preprint. Run sha256sum -c SHA256SUMS to verify the archived files.

The MIT license applies to the original code.
