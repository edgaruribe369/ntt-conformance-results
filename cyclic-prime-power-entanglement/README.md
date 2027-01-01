# Entanglement Laws for Cyclic Prime-Power Stabilizer States

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Cyclic-Prime-Power-Entanglement.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

Conditioning a uniform free cyclic stabilizer on its entanglement modulo a prime leaves a uniform rectangular matrix for the higher Smith layers. The preprint gives the exact bipartite profile, an exact discrepancy from finite uniform matrices, and a bound of order \(p^{-(a+b)}\) against the infinite-width rank process that is uniform in the lifting depth. It also derives mean subsystem purity and a quantitative entropy-deficit limit.

For two cyclic ququarts, exact enumeration gives Schmidt ranks 1, 2, and 4 with probabilities \(3/10\), \(3/10\), and \(2/5\). The ideal mean subsystem purity is \(11/20\). It can be tested using two-copy SWAP measurements. The preprint reports modeled probabilities and exact local checks.

## Reproduce locally

From the project directory, run the checks with Python 3.10 or later.

```sh
python3 tests/check_entanglement.py
python3 tests/check_probabilities.py
sh paper/build.sh
sh paper/build.sh --check
```

The first test enumerates every free two-ququart stabilizer label module and checks each reduced projector using exact cyclotomic arithmetic. It checks two other cuts with symplectic charts and verifies a case with a nonzero Schur correction. The second script checks 144 finite parameter cases and compares the width and geometric formulas with exact rational calculations. Both tests use only the Python standard library and generate their own data.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code only.
