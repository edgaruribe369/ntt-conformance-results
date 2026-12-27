# The Cost of Rotating an Odd-Cycle Erasure Encoder

Research preprint by Edgar Uribe, 26 December 2026.

Odd-cycle path rotations have exact guarantees under support limits, entropy limits, and equiprobable seeds. The paper derives a sharp majorization bound and works out the five-qubit threshold for outperforming deterministic winding.

- [Preprint PDF](paper/Rotation-Budget.pdf)
- [Proofs](paper/proof.tex) and [worked examples](paper/applications.tex)
- [BibTeX](Rotation-Budget.bib) and [RIS](Rotation-Budget.ris)

## Reproduction

Run `sh test.sh` in this directory. The reference run used Python 3.12.16, NumPy 2.3.5, and SciPy 1.17.0. The tests include exact rational and integer certificates, finite support LPs, and a simulated five-qubit partial trace. The calculations use no hardware data.

Run `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the PDF. Run `sha256sum -c SHA256SUMS` before rebuilding to verify the distributed files.

The MIT license applies to the original software.

