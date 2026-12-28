# Counting Shape Labels in Covariant Quantum Tomography

Edgar Uribe · Research preprint · 27 December 2026

[Read the paper](paper/Shape-Label-Fisher.pdf) · [BibTeX](Shape-Label-Fisher.bib) · [RIS](Shape-Label-Fisher.ris)

A covariant tomography measurement reports a continuous orientation and a discrete shape label. The paper gives the exact optimum over covariant orbit types under a discrete label budget, reducing the Fisher loss to quantization of a Schur–Weyl partition. It gives qubit one-bit and label-free limits, and proves that the relative cost of discarding the label vanishes when dimension and copy count both grow.

Run `sh test.sh` with Python 3, NumPy, and SciPy. The suite checks exact Schur distributions, exhaustive label quantizers, Maxwell integrals, sampled covariant seeds, paired random words, and deterministic Poissonized Charlier calculations. Use `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the paper. From this folder, `sha256sum -c SHA256SUMS` checks the distributed files.

The MIT license applies to original code. The paper's bibliography credits earlier work.
