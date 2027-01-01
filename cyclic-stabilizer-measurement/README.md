# Nonfree Stabilizers from Cyclic Qudit Measurements

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Cyclic-Stabilizer-Measurement.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

A computational-basis measurement of one cyclic qudit can create a nonfree stabilizer among the surviving qudits of a uniform free stabilizer input. The preprint derives the exact joint law of the residual module type and the number of supported outcomes. It gives a sharp bound on balanced-cut Schmidt rank, an exact subsystem purity law, and a fixed commuting measurement whose outcome collision probability identifies the type in the ideal model.

For two cyclic ququarts, the nonfree output probability is \(1/20\). Among inputs that support two outcomes it is \(1/3\). Measuring one of three cyclic ququarts gives two survivors with mean one-survivor purity \(89/160\). Exhaustive local calculations check these predictions.

## Reproduce locally

Run from the project directory with Python 3.10 or later.

```sh
python3 tests/check_measurement.py
python3 tests/check_output_purity.py
sh paper/build.sh
sh paper/build.sh --check
```

The first script enumerates free two-ququart stabilizers and verifies their output modules and Born probabilities in exact cyclotomic arithmetic. It independently counts the joint quotient law over several prime powers. The second enumerates all 8,640 free three-ququart modules and verifies the purity, rank and torsion predictions. Both scripts use only the Python standard library and generate their own data.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code only.
