# Odd Loss Sectors in Weak Bosonic Dephasing

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/Odd-Loss-Sectors-in-Weak-Bosonic-Dephasing.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/Odd-Loss-Sectors-in-Weak-Bosonic-Dephasing.bib) · [RIS](../papers/cite/Odd-Loss-Sectors-in-Weak-Bosonic-Dephasing.ris)

The paper proves a joint weak-noise expansion for symmetric photon loss and Gaussian dephasing on separated occupation codes. It gives the odd-sector coefficients and identifies the optimal worst-case input at leading order.

## Reproduce locally

Use Python 3.8 or newer with its standard library, pdfLaTeX, and BibTeX.

~~~sh
python3 tests/test_joint_loss_dephasing.py -v
sh paper/build.sh --check
~~~

Four tests compute exact branch norms and compare predicted coefficients against high-precision lower and upper recovery bounds in the five noise-scaling windows. Input data are generated from the model. The PDF check compares exact bytes with matching TeX tools and fonts.

MIT applies to the original code identified in [LICENSE](LICENSE).
