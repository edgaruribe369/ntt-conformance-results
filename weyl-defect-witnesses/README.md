# Weyl Moment Defects as Witnesses of Assisted Entanglement

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Weyl-Moment-Defects-as-Witnesses-of-Assisted-Entanglement.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Weyl-Moment-Defects-as-Witnesses-of-Assisted-Entanglement.bib) · [RIS citation](../papers/cite/Weyl-Moment-Defects-as-Witnesses-of-Assisted-Entanglement.ris)

Three commuting Weyl expectations and a purity estimate bound the negativity of the assisted receiver state. Two-copy Weyl moments give a complete PPT test for mixed effects when all labels are used, and finite subsets give sound certificates. The sharp mean-square bound is attained by a qutrit Strange effect. The paper also gives a fidelity bound to compatible stabilizer states for pure effects in a regime that includes singular midpoint matrices.

For a depolarized qutrit Strange effect of pure-state weight t, the two-copy single-setting witness certifies NPT for t > 2/3. The full Wigner spectrum gives the exact transition t > 1/4. These are ideal-model predictions.

## Reproduce locally

Use Python 3.8 or newer with NumPy, and TeX Live with pdfLaTeX and BibTeX. Run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_weyl_defects.py
sh paper/build.sh --check
~~~

The test uses synthesized matrices and checks dense spectra, mixed noise, twisted Gram positivity, and sharpness. It uses no input data or network services. The PDF build checks exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and the build script.
