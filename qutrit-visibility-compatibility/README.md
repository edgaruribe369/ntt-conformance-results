# Exact Visibility Tradeoffs for Four Qutrit Measurements

Edgar Uribe · 31 December 2026

[Preprint PDF](paper/Qutrit-Visibility-Compatibility.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [BibTeX citation](Qutrit-Visibility-Compatibility.bib) · [RIS citation](Qutrit-Visibility-Compatibility.ris)

The preprint gives an exact joint-measurability test for all four mutually unbiased qutrit measurements with independent visibilities. It derives the support cubic and the exposed faces and constructs a joint measurement at the rational boundary point (7/10, 2/5, 2/5, 2/5). An unequal example passes every three-setting compatibility test and fails the four-setting test. The probabilities are model predictions.

## Reproduce

Run the checks with Python 3 and compile with pdfLaTeX and BibTeX.

```sh
python3 tests/check_qutrit_visibility.py
sh paper/build.sh
sh paper/build.sh --check
```

The byte comparison assumes the same TeX toolchain. The MIT license applies to original code only.
