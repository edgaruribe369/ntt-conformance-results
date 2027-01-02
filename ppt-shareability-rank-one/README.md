# PPT Symmetric Extensions with a Rank-One Matched Block

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/PPT-Symmetric-Extensions-with-a-Rank-One-Matched-Block.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/PPT-Symmetric-Extensions-with-a-Rank-One-Matched-Block.bib) · [RIS citation](../papers/cite/PPT-Symmetric-Extensions-with-a-Rank-One-Matched-Block.ris)

The paper gives an exact Alice-PPT occupation test at any receiver count, and an exact test for two-receiver extensions that are PPT across every cut. Both tests are equivalent for permutation-invariant and Bose-supported extensions in their respective settings. The explicit qutrit marginal is entangled even though its Bose two-extension is PPT across all cuts. The paper supplies a cyclic mismatch certificate and a corresponding linear entanglement witness.

## Reproduce locally

Run from this directory with Python 3.11 or newer, pdfLaTeX, and BibTeX.

~~~sh
python3 tests/check_ppt_extensions.py
python3 tests/check_occupation_ppt.py
sh paper/build.sh --check
~~~

The two-copy script checks full rational matrices and their three partial transposes for two examples. It compares the reduced and full-matrix tests in 30 cases. The occupation script compares the Alice-PPT test with full rational matrices in 10 cases. The scripts also check the reported marginal and the Bose replacement on an explicit extension. All cases are synthetic. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and build script.
