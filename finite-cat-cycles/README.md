# Exact Finite-Weight Cat Recovery on Odd Qubit Cycles

Edgar Uribe · Research preprint · 26 December 2026

[Paper](paper/Finite-Cat.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Finite-Cat.bib)

A known adjacent pair survives on a qubit cycle. The reference is the all-zero and all-one cat with branch probability $p$. The receiver must return the logical zero exactly on the reference. Write $\epsilon=4p(1-p)$.

- **Exact balanced optimum.** For every odd length $n\ge3$, the maximum mean amplitude at balance is $\sqrt{n+\sqrt{n^2-1}}/n$. An explicit sufficient threshold extends this formula to unequal branch weights.
- **Sharp large-cycle transition.** For each fixed $0<\epsilon<4/\pi^2$, uniform winding is exactly optimal on all sufficiently long odd cycles. For fixed $\epsilon>4/\pi^2$, an encoder with one zero bond is exactly optimal on all sufficiently long odd cycles. An explicit weak-branch regime also guarantees the uniform result at finite lengths.
- **Any weighted pair graph.** Fixing edge phases leaves an exact convex primal and dual. A phase grid with $K$ equal steps gives a global multiplicative bracket with factor $\sec(\pi/(2K))$. The grid cost grows exponentially in the number of free phases.

At five sites the exact amplitude is about $0.62925287$ at both $p=1/4$ and $p=1/2$. The exact finite optimum in the critical window and for general nonuniform graphs remains open.

## Reproduce

Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, and Matplotlib 3.10.8.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

[check_cycle.py](check_cycle.py) checks 1,440 inequalities and compares 120 converged searches in the exact path regime. [check_dual.py](check_dual.py) checks 13 fixed-phase primal-dual brackets, 120 phase rounding comparisons, and 12 direct partial-trace encoders. The tests use synthetic states. Numerical searches check the formulas and examples. The global claims follow from the proofs.

Use `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the manuscript and figure. Check the distributed hashes before rebuilding because TeX records creation times.

The [MIT license](LICENSE) applies to the original software only. The manuscript, figure, and test outputs are excluded.
