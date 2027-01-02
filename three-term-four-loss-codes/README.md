# Quadrature and Integer Supports for Four-Loss Codes

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/Quadrature-and-Integer-Supports-for-Four-Loss-Codes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/Quadrature-and-Integer-Supports-for-Four-Loss-Codes.bib) · [RIS](../papers/cite/Quadrature-and-Integer-Supports-for-Four-Loss-Codes.ris)

The paper bounds the dimension of fixed-total-photon, two-mode four-loss codes with at most three occupations per word. It constructs growing codes from rational cubic quadrature rules and gives a finite 68-photon qutrit with separation at least five.

## Reproduce locally

Use Python 3.8 or newer with its standard library, a C++17 compiler, pdfLaTeX, and BibTeX. Run from this directory.

~~~sh
python3 tests/test_three_term_codes.py -v
c++ -std=c++17 -O2 tests/check_separated_span.cpp -o check_separated_span
./check_separated_span
sh paper/build.sh --check
~~~

The Python checks cover the rational orbit, loss error products, lattice minimum, the 68-photon code, and the fifth-loss fidelity calculation. The C++ check exhausts possible separated qutrit supports up to the first width that admits common moments. All test data are generated locally. The PDF check compares exact bytes with matching TeX tools and fonts.

MIT applies to the original code identified in [LICENSE](LICENSE).
