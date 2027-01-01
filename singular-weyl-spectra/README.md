# Partial Wigner Spectra and Coherent Readout at Singular Weyl Slopes

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Partial-Wigner-Spectra-and-Coherent-Readout-at-Singular-Weyl-Slopes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Partial-Wigner-Spectra-and-Coherent-Readout-at-Singular-Weyl-Slopes.bib) · [RIS citation](../papers/cite/Partial-Wigner-Spectra-and-Coherent-Readout-at-Singular-Weyl-Slopes.ris)

The partial-transpose spectrum at an arbitrary midpoint matrix splits into Fourier blocks whose size is determined by matrix rank. For a pure helper effect, the projector identity of these blocks gives a classification of separable outputs, including arbitrary mixtures of nilpotent and sign Jordan sectors. The paper also computes a cyclic-matrix count and gives a coherent local readout for effects on transverse coordinate supports.

In the two-qutrit nilpotent model, exactly 117 pure rays yield separable output. A two-point nonstabilizer effect on the moving line gives deterministic readout of an entangled state with partial-transpose trace norm 1 + √3/2. These are predictions for an ideal model.

## Reproduce locally

Use Python 3.8 or newer with NumPy, and TeX Live with pdfLaTeX and BibTeX. Run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_singular_spectra.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_cyclic_count.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_coset_readout.py
sh paper/build.sh --check
~~~

The scripts compare synthetic receiver spectra, enumerate finite-field Lagrangians and check local coset decoding. They use no network services or measured data. The PDF rebuild compares bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and the build script.
