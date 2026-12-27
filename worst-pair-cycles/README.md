# Worst-Pair Coherence on Odd Qubit Cycles

Research preprint by Edgar Uribe, 26 December 2026.

Uniform winding maximizes the weakest surviving pair's coherence on every odd ring under ideal flagged erasure and exact return of the prescribed cat reference. The mean-optimal path can improve average coherence while sacrificing its weakest pairs. With a shared independent rotation label, each pair attains the optimal mean after averaging over the label.

- [Preprint PDF](paper/Worst-Pair-Cycles.pdf)
- [Cycle proof](paper/cycle.tex), [triangle proof](paper/triangle.tex), and [worked comparison](paper/comparison.tex)
- [BibTeX](Worst-Pair-Cycles.bib) and [RIS](Worst-Pair-Cycles.ris)

## Reproduction

Run `sh test.sh` in this directory. The proof-constant check uses Python's standard library. The synthetic phase checks and simulated partial traces use NumPy. The reference run used Python 3.12.16 and NumPy 2.3.5.

Run `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the PDF. Run `sha256sum -c SHA256SUMS` before rebuilding to verify the distributed files.

The MIT license applies to the original software.

