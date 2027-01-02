# Finite PPT Extension Gaps with Rank-One Matched Qutrits

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Finite-PPT-Extension-Gaps-with-Rank-One-Matched-Qutrits.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Finite-PPT-Extension-Gaps-with-Rank-One-Matched-Qutrits.bib) · [RIS citation](../papers/cite/Finite-PPT-Extension-Gaps-with-Rank-One-Matched-Qutrits.ris)

For each finite receiver count, the paper constructs a rational two-qutrit entangled marginal with a fully PPT Bose extension and a full-support rank-one matched block. It characterizes the extension cone through parity moment matrices and connects weighted cycle inequalities with sums of squares. The exact three-receiver example has mismatch-cycle ratio approximately 0.128586, below the separability bound of 1.

## Reproduce locally

Run with Python 3.8 or newer, pdfLaTeX, and BibTeX from this directory.

~~~sh
python3 tests/check_moment_ppt.py
sh paper/build.sh --check
~~~

The checker uses only the Python standard library. It constructs rational moments, validates charge blocks at two, three and four receivers, reconstructs the complete ordered matrices and partial traces for the three-receiver example, and checks parity-class coverage through twelve receivers. To construct and test another receiver count, pass it as a positional argument. All states are synthetic. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and build script.
