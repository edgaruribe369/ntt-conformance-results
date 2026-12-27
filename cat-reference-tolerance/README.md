# Reference Error and Two-Quadrature Coherence after Pair Erasure

Research preprint by Edgar Uribe, 27 December 2026.

A small error on the decoded cat reference can increase one coherence matrix element even when the minimum transverse-quadrature gain barely changes. The paper proves finite bounds, a limit for a vanishing minority branch, and the distinction between the two readouts.

- [Preprint PDF](paper/Reference-Tolerance.pdf)
- [Finite bounds](paper/bounds.tex), [scaling limits](paper/limits.tex), and [12-qubit worked example](paper/assay.tex)
- [BibTeX](Reference-Tolerance.bib) and [RIS](Reference-Tolerance.ris)

## Reproduction

Run `sh test.sh` from this directory. The reference run used Python 3.12.16 and NumPy 2.3.5. The script validates controlled branch rotations, phase-cycled readout, and synthetic state-vector examples. The results use no device measurements.

Run `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the PDF. Run `sha256sum -c SHA256SUMS` before rebuilding to verify the distribution.

The MIT license applies to the original software.

