# Exact Critical Window for Cat Recovery on Odd Qubit Cycles

Research preprint by Edgar Uribe, 26 December 2026.

For every sufficiently large odd cycle, the scalar optimum for ideal two-survivor cat recovery is the larger of the uniform-winding and one-zero-bond path gains. The paper proves the exact crossover for the full range of cat weights, solves the restricted single-angle family at every odd length, and gives an exact triangle counterexample to the two-candidate formula at small sizes.

- [Preprint PDF](paper/Critical-Cat.pdf)
- [Proof source](paper/proof.tex) and [worked examples](paper/examples.tex)
- [BibTeX](Critical-Cat.bib) and [RIS](Critical-Cat.ris)

## Reproduce the checks

Run `sh test.sh` from this directory. The reference runs use Python 3.12.16, NumPy 2.3.5, and SciPy 1.17.0. The seeded constrained optimizations are numerical and results may vary slightly across library versions. The rational tests use the Python standard library. All computed data are from the stated scalar model.

Run `sh paper/build.sh` with pdfLaTeX, BibTeX, and the LaTeX packages listed in `paper/main.tex` to rebuild the PDF. Run `sha256sum -c SHA256SUMS` to check the distributed files before rebuilding.

The MIT license applies to the original software.

