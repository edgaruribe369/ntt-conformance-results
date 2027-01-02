# Parity in the Shareability of Negatively Correlated Qudits

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Parity-in-the-Shareability-of-Negatively-Correlated-Qudits.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Parity-in-the-Shareability-of-Negatively-Correlated-Qudits.bib) · [RIS citation](../papers/cite/Parity-in-the-Shareability-of-Negatively-Correlated-Qudits.ris)

This paper gives the exact negative real coherence boundary of axisymmetric states for every local dimension and receiver count. Two occupation patterns suffice to construct extensions and certify the boundary. The modeled qutrit simplex signal has exact white-noise signal-weight thresholds of \(13/22\) for four receivers and \(11/20\) for five. The paper also gives a rational point on the even-count curved branch and explains a constrained-minimum issue in Ranade's arXiv v1 two-copy analysis.

## Reproduce locally

Run from this directory in the repository with Python, NumPy, SciPy, pdfLaTeX, and BibTeX. The full extension operator implementation is reused from the adjacent mismatch-noise project.

~~~sh
export PYTHONPATH=../mismatch-noise-shareability/tests
export OPENBLAS_NUM_THREADS=1
python3 tests/check_negative_bounds.py
python3 tests/check_witnesses.py
sh paper/build.sh --check
~~~

The tests compare the formula with independent numerical dual brackets at 345 occupation-spectrum points and nine full-Hilbert-space points, trace out a constructed qutrit extension, and verify all witness blocks at 866 sampled points. All inputs are synthetic and generated locally. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and build script.
