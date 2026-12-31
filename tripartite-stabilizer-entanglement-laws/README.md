# Exact Tripartite Entanglement Laws for Random Stabilizer States

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Tripartite-Stabilizer-Entanglement-Laws.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Reproduction tests](tests/check_laws.py)

The preprint counts local factors, pairwise EPR states, and GHZ blocks jointly for a uniform pure stabilizer state over a prime local dimension. It gives finite-size bounds for two limiting laws. In the interior, GHZ multiplicity approaches a parity-dependent alternating-matrix nullity law. Near a half-system partition, the largest party’s local deficit sets the size of the alternating matrix in the conditional limit.

For three one-qubit parties, the GHZ probability is exactly 2/5. For three one-qutrit parties it is 24/35. Among three two-qubit parties with maximally mixed local marginals, the probability of two GHZ blocks is 9/25. These are uniform-ensemble model predictions.

## Reproduce locally

Run these commands from the project directory.

```sh
python3 tests/check_laws.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests use Python 3.10 or later and only its standard library. They count every Lagrangian and its type for qubit and qutrit partitions of sizes (1, 1, 1) and (2, 1, 1). Additional exact checks cover consecutive GHZ masses, alternating matrix nullities, and boundary factors at positive, zero, and negative offsets. No external datasets are required.

The build uses pdfLaTeX and BibTeX. The byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers the original code only.
