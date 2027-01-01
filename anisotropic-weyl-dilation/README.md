# Anisotropic Weyl Dilation and Stabilizer-Assisted Entanglement

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Anisotropic-Weyl-Dilation-and-Stabilizer-Assisted-Entanglement.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Anisotropic-Weyl-Dilation-and-Stabilizer-Assisted-Entanglement.bib) · [RIS citation](../papers/cite/Anisotropic-Weyl-Dilation-and-Stabilizer-Assisted-Entanglement.ris)

An invertible matrix over an odd prime field transforms the half-difference of the helper's matrix indices and determines the receivers' partial-transpose spectrum. When both the matrix and its shifts by ±I are invertible, a pure helper effect gives a separable receiver state exactly when its stabilizer support and phase satisfy the compatibility conditions. The paper gives a quantitative fidelity bound for effects with sufficiently small output negativity and the exact spectrum for every pure stabilizer effect.

With two five-level sites per party and midpoint matrix diag(2,3), a flat seed on the line spanned by (1,1) yields one five-level Bell pair. A full-support chirp with phase proportional to the product of the two coordinates also yields one Bell pair, through the alternating form of the transformed phase. A full-support product chirp yields a separable state under the same midpoint matrix. These are predictions for ideal stabilizer states and measurements.

## Reproduce locally

Use Python 3.8 or newer with NumPy, and TeX Live with pdfLaTeX and BibTeX. Run from this directory.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_receiver_spectrum.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_stabilizer_norm.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_compatible_fidelity.py
sh paper/build.sh --check
```

The tests use finite-field index calculations and dense numerical spectra. They check explicitly constructed receiver states, synthetic stabilizer seeds, and seeded fidelity perturbations. They use no measured data or network services. The PDF is compared byte for byte when the TeX toolchain and fonts match.

The [MIT license](LICENSE) covers the original code in `tests/` and `paper/build.sh`.
