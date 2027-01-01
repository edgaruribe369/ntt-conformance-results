# Wigner Negativity and Assisted Entanglement in Mixed Stabilizer States

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Wigner-Negativity-and-Assisted-Entanglement-in-Mixed-Stabilizer-States.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Wigner-Negativity-and-Assisted-Entanglement-in-Mixed-Stabilizer-States.bib) · [RIS citation](../papers/cite/Wigner-Negativity-and-Assisted-Entanglement-in-Mixed-Stabilizer-States.ris)

For the balanced mixed-stabilizer model, the normalized helper effect's Wigner values are the eigenvalues of the receivers' partially transposed state. We optimize the resulting qutrit measurement problem exactly. One Strange-state projector of weight one and four Norrell-state projectors of weight one-half form a five-outcome POVM. Each outcome gives negativity 1/3, which is the largest attainable average. Five outcomes are necessary. With two outcomes the best average negativity is 1/9.

For nonzero transpose slope, a linear map rescales each off-diagonal index about its midpoint. In the model with five levels per site and three sites per party, a uniform superposition on the five points `(x,x²,x³)` gives conditional partial-transpose trace norm 5 in every outcome of its Weyl-orbit POVM at slope `s=3`. The results are mathematical predictions for ideal states and measurements.

## Reproduce locally

Run from this directory with Python 3.8 or newer, NumPy, and a TeX Live installation with pdfLaTeX and BibTeX.

```sh
python3 tests/check_qutrit_outcomes.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_helper_spectrum.py
sh paper/build.sh --check
```

The qutrit script uses integer arithmetic in the cyclotomic ring and enumerates the witnesses and candidate outcome sets. The NumPy script compares matrix spectra at fixed random seeds and checks the heralded Bell protocol and finite-field outputs. It uses no input data or network services. The build script compares a fresh PDF against the checked-in copy when the TeX toolchain and fonts match.

The [MIT license](LICENSE) covers the original code in `tests/` and `paper/build.sh`.
