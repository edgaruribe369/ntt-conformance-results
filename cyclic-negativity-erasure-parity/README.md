# Parity Laws for Negativity below Half-System Erasure

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Cyclic-Negativity-Erasure-Parity.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

For a uniform free cyclic stabilizer, the preprint gives the limiting logarithmic negativity when the retained registers exceed the erased register by a fixed number of sites. An odd surplus adds an independent geometric contribution from a uniform element of a rectangular p-adic cokernel. The paper gives joint width and depth error bounds, a rare positive-partial-transpose probability, and separate laws when one retained party stays small.

For binary cyclic qudits with a surplus of three sites, the limiting probability of exactly the centered negativity is \(105/127\). In a finite three-ququart experiment, the exact probabilities of zero, one, and two bits after erasing one site are \(101/120\), \(1/8\), and \(1/30\). These are ideal-model predictions.

## Reproduce locally

From the project directory, run with Python 3.10 or later.

```sh
python3 tests/check_parity.py
python3 tests/check_local_gram.py
sh paper/build.sh
sh paper/build.sh --check
```

The scripts enumerate all 8640 free three-ququart modules, check alternating valuation laws and finite-depth elimination, and compare fixed-party predictions and rare-event coefficients with exact finite arithmetic. They generate their own data locally and use only the Python standard library.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code only.
