# Divisor Laws for Two-Term Bosonic Loss Codes

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/Divisor-Laws-for-Two-Term-Bosonic-Loss-Codes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/Divisor-Laws-for-Two-Term-Bosonic-Loss-Codes.bib) · [RIS](../papers/cite/Divisor-Laws-for-Two-Term-Bosonic-Loss-Codes.ris)

The paper gives a divisor classification and a sharp photon-budget dimension law for fixed-total-photon, two-mode bosonic codes with two Fock terms per word. It also derives the leading optimal entanglement infidelity for symmetric pure loss in the spacing-four model.

## Reproduce locally

Use Python 3.8 or newer with its standard library, plus pdfLaTeX and BibTeX.

~~~sh
python3 tests/test_two_term_codes.py -v
sh paper/build.sh --check
~~~

The five tests check exact separated-support minima, two-loss Knill–Laflamme conditions, exact three-loss branch weights, the resulting fidelity coefficient, and the unequal-transmissivity no-loss obstruction. All examples are generated from the loss model. The PDF check compares exact bytes with matching TeX tools and fonts.

MIT covers only the original code identified in [LICENSE](LICENSE).
