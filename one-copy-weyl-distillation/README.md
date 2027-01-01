# One-Copy Distillation in Weyl Assistance

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/One-Copy-Distillation-in-Weyl-Assistance.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/One-Copy-Distillation-in-Weyl-Assistance.bib) · [RIS citation](../papers/cite/One-Copy-Distillation-in-Weyl-Assistance.ris)

Every entangled output from a pure helper effect admits a one-copy local filter to an NPT two-qubit state in this Weyl assistance model. The proof applies to every midpoint matrix, including singular matrices and opposite-sign Jordan blocks. Local Fourier flags allow the receivers to implement the basis change that turns a nonzero helper Weyl defect into a two-level projection.

The worked three-qutrit-per-party example has global receiver rank 27 and both local ranks 18. No original position-pair minor detects its phase-only entanglement. The protocol recovers an exact Bell pair with modeled success probability 2/81. A second example combines a nilpotent block with both signs.

## Reproduce locally

Use Python 3.8 or newer with NumPy, and TeX Live with pdfLaTeX and BibTeX. Run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_clock_basis_distillation.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_rotated_witness.py
sh paper/build.sh --check
~~~

The scripts check synthesized finite-field examples, local flag intertwiners, position-pair witnesses, and Bell projection probabilities. They use no measured data or network services. The PDF build checks exact bytes when TeX tools and fonts match.

The [MIT license](LICENSE) covers the original code in the tests directory and the build script.
