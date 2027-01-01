# Minimum Environment for Flat-Marginal Quantum Markov Recovery

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Minimum-Environment-for-Flat-Marginal-Quantum-Markov-Recovery.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The minimum dimension of a discarded environment for exact recovery of a quantum Markov state depends only on the ratio of the ranks of its flat \(B\) and \(BC\) marginals. The paper gives an exact arithmetic formula, a construction, and consequences for cyclic stabilizers and recovery with two environment dimensions.

In a worked stabilizer model, a two-dimensional environment gives optimal squared fidelity \((8+4\sqrt 3)/15\). Exact recovery needs a three-dimensional environment, while product recovery across the prime factors needs dimension \(15\). These are ideal-channel predictions.

## Reproduce locally

From the project directory, run with Python 3 and NumPy. The PDF check also uses pdfLaTeX and BibTeX.

```sh
OPENBLAS_NUM_THREADS=1 python3 tests/validate.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_rank_two.py
sh paper/build.sh --check
```

All matrices and input states are constructed locally. Randomized checks use fixed seeds. Byte comparison of the PDF assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code in the tests and build script.
