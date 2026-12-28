# Gaussian Commutator Law for Collective Fisher Information

Edgar Uribe · Research preprint · 27 December 2026

[Read the paper](paper/Gaussian-Commutator-Fisher.pdf) · [BibTeX](Gaussian-Commutator-Fisher.bib) · [RIS](Gaussian-Commutator-Fisher.ris)

At a maximally mixed operating point, the sharp leading Fisher loss for collective measurement of a fixed number of scores is determined by a skew Gaussian matrix of pairwise commutators. The paper proves matching bounds and constructs an adaptive readout that attains the coefficient. It also gives an exact Schur–Weyl spacing formula for isotropic tomography, with explicit qubit and qutrit benchmarks.

Run `sh test.sh` with Python 3, NumPy, and SymPy. The checks integrate coarse meters, evaluate finite-dimensional adaptive pointer errors, verify spin sums, compute exact Schur–Weyl weights, and evaluate Gaussian spacing constants. These checks use model data. To rebuild the preprint, use `sh paper/build.sh` with pdfLaTeX and BibTeX. From this folder, `sha256sum -c SHA256SUMS` checks the distributed files.

The MIT license applies to original code. See the bibliography for prior work.
