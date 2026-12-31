# Entanglement Yield from Random Stabilizer Measurements

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Random-Stabilizer-Helper-Measurements.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Reproduction tests](tests/check_yield.py)

The preprint gives the exact EPR yield for a fixed tripartite stabilizer state when a helper measures a uniformly random group of commuting Pauli generators. The law covers complete and incomplete measurements. It separates GHZ conversion from EPR swapping for complete bases, proves the optimum at each generator budget, and bounds a random-matrix approximation for partial measurements.

For qubits with one EPR link from each receiver to the helper and one GHZ block, two random helper generators give one EPR pair with probability 88/105. Three generators can yield two EPR pairs, with probability 16/45 under a uniform complete basis. These are ideal-model predictions.

## Reproduce locally

Run from the project directory.

```sh
python3 tests/check_yield.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests use Python 3.10 or later and only its standard library. They enumerate six complete and eight partial stabilizer measurement cases over qubits and qutrits, project global stabilizers directly, and check the random-matrix bounds with exact arithmetic. The tests construct all inputs and require no external data.

The build uses pdfLaTeX and BibTeX. The byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers the original code only.
