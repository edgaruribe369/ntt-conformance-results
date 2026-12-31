# Parent Measurement Complexity of Binary Chirp Triples

Edgar Uribe · 31 December 2026

[Preprint PDF](paper/Binary-Chirp-Parent-Complexity.pdf) · [LaTeX source and proofs](paper/main.tex) · [References](paper/references.bib) · [BibTeX citation](Binary-Chirp-Parent-Complexity.bib) · [RIS citation](Binary-Chirp-Parent-Complexity.ris)

At positive exposed boundary weights in dimension d = 4^m, the three binary chirp measurements have a unique tuple parent. Its d²(d + √d)/2 distinct rank-one effects are all needed, even with stochastic classical postprocessing. The paper also counts the perturbations left by two marginal constraints and gives a stability certificate. The dimension-16 example is an exact model with 2560 parent outcomes.

## Reproduce

Run with Python 3, pdfLaTeX, and BibTeX.

```sh
python3 tests/check_binary_chirp_parents.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests verify the modeled marginal effects, count affine cosets, and check ranks of the marginal equations with exact modular arithmetic. The byte comparison assumes the same TeX toolchain. The MIT license applies to original code only.
