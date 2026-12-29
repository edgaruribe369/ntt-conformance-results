# Exact Tails of Phase-Averaged Jacobi Compressions

Edgar Uribe · 29 December 2026

[Preprint](paper/Jacobi-Phase-Tail.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Phase-Tail.bib) · [RIS](Jacobi-Phase-Tail.ris)

In the critical real Haar model, averaging the moving frame axis gives an exact cubic tail when that axis carries positive weight. A complex rank-two compression has a quartic tail, with a logarithmic factor when two projection lengths can collapse together. The paper proves the edge constants, identifies which marks remove the leading singularity, and derives the corresponding sample-variance limits. The real dimension-four example reduces to the known Rogers–Wan–Zucker cubic elliptic moment. Complex examples include numerical phase-circle constants and exact full-sphere constants.

## Reproduction

Run ./test.sh with Python 3. The checks use standard-library beta calculations and quadrature of mathematical ensembles. Run ./paper/build.sh with pdfLaTeX and BibTeX to regenerate the preprint. Run sha256sum -c SHA256SUMS to verify the archived files.

The MIT license applies to the original code.
