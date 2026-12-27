# Disk Packing and Guaranteed Coherence after Pair Erasure

Research preprint by Edgar Uribe, 26 December 2026.

The maximum guaranteed coherence after flagged pair erasure has an exact disk-packing formulation. For all possible pairs, the paper derives the leading squared-coherence correction at balanced and unequal cat weights, and constructs explicit small encoders.

- [Preprint PDF](paper/Disk-Packing-Coherence.pdf)
- [Packing reduction](paper/reduction.tex), [logarithmic asymptotic](paper/unequal.tex), and [quantum examples](paper/examples.tex)
- [BibTeX](Disk-Packing-Coherence.bib) and [RIS](Disk-Packing-Coherence.ris)

## Reproduction

Run `sh test.sh` in this directory. The reference run used Python 3.12.16 and NumPy 2.3.5. The program checks finite packing reconstructions, ideal state-vector partial traces, and the annulus estimates. The results use no device data.

Run `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the PDF. Run `sha256sum -c SHA256SUMS` before rebuilding to verify the release files.

The MIT license applies to the original software.

