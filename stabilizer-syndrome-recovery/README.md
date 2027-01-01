# Optimal Recovery of Noisy Stabilizer Syndromes

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Optimal-Recovery-of-Noisy-Stabilizer-Syndromes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The paper characterizes which stabilizer syndrome distributions can be reconstructed on three parties after erasing one party and operating on just one of the remaining parties. The exact characterization applies to mixtures of sectors in cyclic qudit dimensions, including composite dimensions. It gives an attainable fidelity bound with an explicit channel, and closed-form average and worst-case fidelities when a single channel must serve several targets that share a sharp input syndrome.

In one ququart model, recovering a copied noisy syndrome has optimal squared fidelity \(1/2\). Requiring the output to preserve the input marginal reduces that value to \(1/3\) for the distribution \((1/2,1/6,1/6,1/6)\). These are ideal-model predictions.

## Reproduce locally

Run from the project directory with Python 3 and NumPy, and with pdfLaTeX and BibTeX for the PDF.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/validate.py
sh paper/build.sh --check
```

The tests generate their own groups, density matrices, probabilities, and channels. The randomized checks use fixed seeds and the build comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to the original code in the test files and build script.
