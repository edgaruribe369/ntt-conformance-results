# Dimensions of PPT-Preserving Separable Optimizer Faces

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/Dimensions-of-PPT-Preserving-Separable-Optimizer-Faces.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/Dimensions-of-PPT-Preserving-Separable-Optimizer-Faces.bib) · [RIS](../papers/cite/Dimensions-of-PPT-Preserving-Separable-Optimizer-Faces.ris)

The paper computes the affine dimension of the optimal separable extractions with a PPT remainder for full-support rank-one matched states. It gives an exact clique count for zero matched extraction and a Fourier linear-algebra construction for positive matched extraction.

## Reproduce locally

Use Python 3 with NumPy, plus pdfLaTeX and BibTeX. Run from this directory.

~~~sh
python3 tests/test_optimizer_faces.py -v
sh paper/build.sh --check
~~~

The six tests check exact rational nullities, the sharp graph count, a strictly PPT example, and an explicit numerical phase-ensemble construction. They use generated model operators. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) applies to the original test code and build script.
