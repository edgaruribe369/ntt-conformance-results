# PPT-Preserving Separable Approximation of Rank-One Matched States

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/PPT-Preserving-Separable-Approximation-of-Rank-One-Matched-States.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/PPT-Preserving-Separable-Approximation-of-Rank-One-Matched-States.bib) · [RIS](../papers/cite/PPT-Preserving-Separable-Approximation-of-Rank-One-Matched-States.ris)

The paper computes the maximum separable substate weight with a PPT remainder for rank-one matched states. It gives a cycle test for coherence extraction, identifies the invariant optimum, proves a tensor-product law, and gives exact results for balanced orientations and asymmetric qutrits.

## Reproduce locally

Use Python 3 with NumPy and SciPy, plus pdfLaTeX and BibTeX. Run from this directory.

~~~sh
python3 tests/test_optima.py -v
sh paper/build.sh --check
~~~

The tests use generated model populations. They verify rational certificates, compare the Horodecki branches and a third cyclic branch against independent numerical optimization, and test a phase perturbation of the asymmetric example. The numerical checks ran with NumPy 2.3.5 and SciPy 1.17.0. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) applies to the original test code and build script.
