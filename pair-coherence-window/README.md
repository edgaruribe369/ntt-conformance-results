# The Balance Window for Guaranteed Pair Coherence

Research preprint by Edgar Uribe, 27 December 2026.

The paper gives the exact limiting coherence correction when cat-weight imbalance is comparable to the inverse square root of the number of qubits. It identifies the unique continuum center distribution and scaled radius profile of every near-optimal packing. The accompanying finite encoders reproduce the crossover numerically and give a 12-qubit state-vector example.

- [Preprint PDF](paper/Pair-Coherence-Window.pdf)
- [Continuum proof](paper/limit.tex), [stability proof](paper/stability.tex), and [worked example](paper/evaluation.tex)
- [BibTeX](Pair-Coherence-Window.bib) and [RIS](Pair-Coherence-Window.ris)

## Reproduction

Run `sh test.sh` from this directory. The reference run used Python 3.12.16 and NumPy 2.3.5. The checks use radial quadrature, tiled triangular-lattice constructions, and full-state simulated partial traces. All validation is local and synthetic.

Run `sh paper/build.sh` with pdfLaTeX, BibTeX, NumPy, and Matplotlib to regenerate the figure and rebuild the paper. Run `sha256sum -c SHA256SUMS` before rebuilding to verify the distribution.

The MIT license applies to the original software.

