# The Critical Copy Scale for Local Quantum Tomography

Edgar Uribe · Research preprint · 27 December 2026

[Read the paper](paper/Critical-Tomography-Fisher.pdf) · [BibTeX](Critical-Tomography-Fisher.bib) · [RIS](Critical-Tomography-Fisher.ris)

The preprint gives the exact limiting share of isotropic Fisher information when a collective block grows proportionally to the squared dimension. The curve is strictly increasing and strictly concave. At one copy per squared dimension it retains about 57.35% of the ideal trace. The paper proves the sixth-order logarithmic term at that ratio, gives sharp rates below and above the critical scale, and derives an exact rule for allocating capped measurement blocks.

Run `sh test.sh` with Python 3, NumPy, and SciPy. The checks use deterministic quadrature, exact shape enumeration, Charlier kernels, seeded random-word simulations, and exact block-allocation tests. Use `sh paper/build.sh` with those Python dependencies plus Matplotlib, pdfLaTeX, and BibTeX to rebuild the paper and its figure. From this folder, `sha256sum -c SHA256SUMS` checks the distributed files.

The MIT license applies to original code. See the bibliography for prior work.
