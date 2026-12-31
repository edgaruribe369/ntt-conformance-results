# Contiguous Restoration in Random Stabilizer Codes

Edgar Uribe · 31 December 2026

[Preprint PDF](paper/Contiguous-Stabilizer-Restoration.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [BibTeX citation](Contiguous-Stabilizer-Restoration.bib) · [RIS citation](Contiguous-Stabilizer-Restoration.ris)

Given a fixed erasure core and optional sites, the preprint studies the longest contiguous interval that can be left out of the erasure mask while a specified logical loss persists. It gives a joint Poisson bound for overlapping or nested representatives, an explicit leading covariance for nested run-start counts, and lattice laws for the optimal lengths. In the binary example with four coherent and three commuting planes, the two best lengths tie with limiting probability 0.6284894 along the stated size sequence. The calculations use the conditional independent-coordinate model and give bounds for transferring its conclusions to the random stabilizer ensemble.

## Reproduce

Run the standard-library tests with Python 3. Run the build with pdfLaTeX and BibTeX.

```sh
python3 tests/check_runs.py
sh paper/build.sh
sh paper/build.sh --check
```

The byte comparison in the last command assumes the same TeX toolchain. The MIT license applies to original code only.
