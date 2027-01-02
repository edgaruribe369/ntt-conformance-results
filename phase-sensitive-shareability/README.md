# Phase-Sensitive Shareability of Correlated Qudits

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Phase-Sensitive-Shareability-of-Correlated-Qudits.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Phase-Sensitive-Shareability-of-Correlated-Qudits.bib) · [RIS citation](../papers/cite/Phase-Sensitive-Shareability-of-Correlated-Qudits.ris)

The paper derives the real nonnegative equicorrelation boundary for every dimension and extension count. It also gives the exact phase-dependent three-extension boundary for cyclic qutrit signals mixed with white noise. In the modeled comparison, reversing the coherence sign changes the extension threshold despite identical basis populations and partial-transpose spectra.

## Reproduce locally

Run from this directory in the repository with Python, NumPy, SciPy, pdfLaTeX, and BibTeX. The numerical checks reuse the full extension operator implementation from the adjacent mismatch-noise project.

~~~sh
export PYTHONPATH=../mismatch-noise-shareability/tests
export OPENBLAS_NUM_THREADS=1
python3 tests/check_real_bounds.py
python3 tests/check_qutrit_phase.py
sh paper/build.sh --check
~~~

The qutrit tests compare threshold predictions with independent full-Hilbert-space dual brackets and directly trace 216 explicit boundary states. The real tests compare the closed formula with numerical dual brackets across dimensions and extension counts. The data are generated locally. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and build script.
