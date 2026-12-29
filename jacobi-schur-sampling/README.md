# Schur Conditioning for Jacobi Phase Averages

Edgar Uribe · 29 December 2026

[Preprint](paper/Jacobi-Schur-Sampling.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Schur-Sampling.bib) · [RIS](Jacobi-Schur-Sampling.ris)

Integrating the shared-axis Schur pivot and the residual spectral scale preserves the phase-averaged target and leaves a scalar shape sampler. The paper proves exponential tail asymptotics for real and complex Haar compressions, direct quantiles for the complex circle, and an explicit real shape sampler and large-dimension limit. It also treats phase-dependent marks, where a polynomial prefactor reflects the slowest exponential rate. Numerical tests compare the shape and phase-only variances.

## Reproduction

Run ./test.sh with Python 3 for the deterministic calculations. The inputs are mathematical ensembles. Run ./paper/build.sh with pdfLaTeX and BibTeX to regenerate the preprint. Run sha256sum -c SHA256SUMS to verify the archived files.

The MIT license applies to the original code.
