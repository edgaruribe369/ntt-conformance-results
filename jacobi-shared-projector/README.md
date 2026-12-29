# Shared-Projector Sampling at the Jacobi Hard Edge

Edgar Uribe · 29 December 2026

[Preprint](paper/Jacobi-Shared-Projector.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Shared-Projector.bib) · [RIS](Jacobi-Shared-Projector.ris)

Two distinct fixed compression planes have a finite mixed moment under a shared critical Haar projector, even though the individual variances diverge. For real two-planes the logarithmic separation bound makes the full phase-averaged Pauli Fisher coefficient square integrable. When estimating it with random phases, the paper proves an explicit transition at log N phases per projector, along with a cluster-based standard error. The worked cases include exact cross moments, sharp near-coincidence asymptotics, and a nested benchmark with explicit variance. All examples are mathematical models.

## Reproduction

Run ./test.sh with Python 3 to check the exact examples, angular kernels and nested variance formulas. Run ./paper/build.sh with pdfLaTeX and BibTeX to regenerate the preprint. Run sha256sum -c SHA256SUMS to verify the archived files.

The MIT license applies to the original code.
