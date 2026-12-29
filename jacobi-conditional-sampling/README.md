# Conditional Sampling at the Jacobi Hard Edge

Edgar Uribe · 29 December 2026

[Preprint](paper/Jacobi-Conditional-Sampling.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Conditional-Sampling.bib) · [RIS](Jacobi-Conditional-Sampling.ris)

The marked Jacobi observable has an inverse-square tail at the variance threshold. Integrating the smallest eigenvalue against its conditional law gives an unbiased estimator with finite variance and ordinary square-root sample-size convergence. The paper proves the exact remaining tail for integration over any number of lowest eigenvalues and identifies extra cancellation on a fully collapsing trace.

Three worked cases cover an exact cubic tail, a trace cancellation that gives exponent twelve, and the bounded two-qubit Pauli Fisher estimator. The Pauli calculation includes error control for the scalar integrals and a finite-sample confidence bound. All examples use theoretical models. The reported variances are deterministic quadrature results.

## Reproduction

Run ./test.sh with Python 3 to check the exact examples and two independent Pauli quadratures. Run ./paper/build.sh with pdfLaTeX and BibTeX to regenerate the preprint. Run sha256sum -c SHA256SUMS to verify the archived files.

The MIT license applies to the original code.
