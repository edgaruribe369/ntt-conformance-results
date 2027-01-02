# Separable Weight and Tensor Products of Rank-One Matched States

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Separable-Weight-and-Tensor-Products-of-Rank-One-Matched-States.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Separable-Weight-and-Tensor-Products-of-Rank-One-Matched-States.bib) · [RIS citation](../papers/cite/Separable-Weight-and-Tensor-Products-of-Rank-One-Matched-States.ris)

The paper computes the optimal separable and PPT substates of rank-one matched states and proves multiplicativity of both weights on untwirled tensor products. It gives an exact criterion for attainment by a bounded entanglement witness and a certification bound with measured matched-block leakage. A Horodecki-family calculation distinguishes the unrestricted separable approximation from the optimization with a PPT residual.

## Reproduce locally

Run with Python 3.8 or newer, pdfLaTeX, and BibTeX from this directory.

~~~sh
python3 tests/check_weights.py
sh paper/build.sh --check
~~~

The exact rational checks cover single-copy cycle thresholds, a direct PPT dual certificate for the tensor example, cycle synchronization, the Horodecki calculation, and a bounded witness on a state with no exactly attaining finite witness. All examples are generated locally. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and build script.
