# Seven-Pair Bell Verification Beyond Stabilizers: Perturbations and Pauli Bases

Edgar Uribe · Research preprint · December 26, 2026

[Read the paper](paper/Seven-Frames.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Seven-Frames.bib)

## What changed

The [previous study](../bell-block/) showed an advantage over stabilizer measurements up to a fidelity cutoff near 0.696. Two questions remained. Does the advantage disappear above that cutoff? Can the earlier test use ordinary orthonormal bases in the two laboratories?

**The strict advantage persists.** For each cutoff from 1/2 to 1 (exclusive), an explicit perturbation of a seven-qubit wheel state gives a one-way test with smaller worst false acceptance than any test whose first measurement has effects in the stabilizer cone. At cutoff 0.90 its gain is only about 2.33 × 10⁻¹² in absolute probability. This resolves an exact mathematical comparison. It does not establish a useful hardware gain.

**The earlier test can use a basis.** A nonlinear choice of Pauli operators produces 128 orthogonal vectors from the icosahedral family. At the parameters used for verification, affine label lists produce at most 64. The two sides can measure before exchanging outcomes. For the new perturbation only 40 orthogonal Pauli translates fit. Its all-cutoff proof uses a generalized measurement.

Both comparisons assume ideal trusted measurements, perfect completeness and seven independent copies of the same state. The unrestricted optimum remains open here.

## Reproduce

Run `sh test.sh` from this folder with Python 3.10+ and the standard library. Tested with Python 3.12.16. The command checks each script against its corresponding text file. No quantum hardware or outside datasets are involved.

- [wheel.py](wheel.py) reconstructs the four polynomials using integer partial traces.
- [certify.py](certify.py) computes Pauli expectations independently, checks the 528 symmetric overlap bounds and the affine obstruction, and prints [exact gains](certify.txt).
- [basis.py](basis.py) checks all 16,384 inner products symbolically for the entire real family.
- [seven.py](seven.py) reproduces the earlier real-state comparison from its amplitudes.
- [packing.py](packing.py) checks the skew Pauli construction and binary Gauss sums through 64 residual bits.

Check the release with `sha256sum -c SHA256SUMS` before rebuilding. Use `sh paper/build.sh` with pdfLaTeX and BibTeX. Generated timestamps can vary. The [MIT license](LICENSE) covers original code only. The manuscript and data are excluded.

