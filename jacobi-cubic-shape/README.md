# Cubic Shape Fluctuations in Marked Haar Compressions

Edgar Uribe · Research preprint · December 29, 2026

[Paper PDF](paper/Jacobi-Cubic-Shape.pdf) · [LaTeX](paper/main.tex) ·
[Bibliography](paper/references.bib) · [Proof of the conditioned expansion](paper/expansion.tex) ·
[Limit proofs](paper/limits.tex) · [Quantum measurement example](paper/measurement.tex)

For a marked two-axis compression of a real Haar projector, conditioning on the
normalized residual eigenvalues usually gives variance of order \(m^{-2}\).
A calibrated nonnegative mark cancels the quadratic term and gives variance
of order \(m^{-3}\). The paper proves the cubic law, the transition under small
calibration errors, and a rational finite-dimensional mark adjustment. An
explicit two-parameter quantum measurement realizes the modeled Fisher score.
At residual rank three and \(p/m=1/11\), the limiting variance of the centered
score scaled by \(m^{3/2}\) is \(4489/504\).

## Reproduce

Run the deterministic checks with Python 3 and the standard library.

```sh
./test.sh
```

Build the PDF with pdfLaTeX, BibTeX, AMS-LaTeX and hyperref. Use the same TeX
distribution and fonts to reproduce the exact PDF bytes.

```sh
./paper/build.sh
sha256sum -c SHA256SUMS
```

The checks use local quadrature over the stated beta and angular laws and
exact Gaussian moment identities. The numerical examples describe the model
over randomized settings.

## Cite

[Citation File Format](CITATION.cff) · [BibTeX](Jacobi-Cubic-Shape.bib) ·
[RIS](Jacobi-Cubic-Shape.ris)

MIT applies to the original code under [LICENSE](LICENSE).
