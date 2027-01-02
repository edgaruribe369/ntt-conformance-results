# Optimal Weak-Dephasing Recovery for Occupation Codes

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/Optimal-Weak-Dephasing-Recovery-for-Occupation-Codes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/Optimal-Weak-Dephasing-Recovery-for-Occupation-Codes.bib) · [RIS](../papers/cite/Optimal-Weak-Dephasing-Recovery-for-Occupation-Codes.ris)

The paper derives the leading optimal entanglement infidelity for weak random phase noise on disjoint occupation words with matching moments. It gives weighted-input and worst-case coefficients.

## Reproduce locally

Use Python 3.8 or newer with its standard library, pdfLaTeX, and BibTeX.

~~~sh
python3 tests/test_dephasing_quadrature.py -v
sh paper/build.sh --check
~~~

Three tests evaluate the optical kernels, compare pairwise lower bounds with a common recovery for qutrits, and verify the binary and uniform phase examples. All data are generated from the specified models. The PDF check compares exact bytes with matching TeX tools and fonts.

MIT applies to the original code identified in [LICENSE](LICENSE).
