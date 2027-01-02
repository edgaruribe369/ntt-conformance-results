# Rational Orbit Quadratures for Bosonic Loss Codes

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/Rational-Orbit-Quadratures-for-Bosonic-Loss-Codes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/Rational-Orbit-Quadratures-for-Bosonic-Loss-Codes.bib) · [RIS](../papers/cite/Rational-Orbit-Quadratures-for-Bosonic-Loss-Codes.ris)

The paper constructs fixed-total-photon two-mode codes correcting six and ten losses using rational quadrature orbits. It counts orbit denominators, bounds the dimension of sparse-support codes, and computes the first mode-resolved loss statistic that distinguishes the constructed words.

## Reproduce locally

Use Python 3.8 or newer with its standard library, pdfLaTeX, and BibTeX.

~~~sh
python3 tests/test_mobius_loss_codes.py -v
sh paper/build.sh --check
~~~

Five tests use exact rational data to compare three weight formulas, verify loss-product compressions, check denominator reductions including the sextic conjugation, and evaluate the first distinguishing loss statistic. All data come from the model. The PDF check compares exact bytes with matching TeX tools and fonts.

MIT applies to the original code identified in [LICENSE](LICENSE).
