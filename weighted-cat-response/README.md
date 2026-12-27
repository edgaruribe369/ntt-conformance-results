# Phase Frustration in Weighted Cat Erasure Response

Edgar Uribe · Research preprint · 26 December 2026

[Paper](paper/Weighted-Cat.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Weighted-Cat.bib)

A known pair of qubits survives, with a probability that can depend on the pair. The reference is the all-zero and all-one cat state with smaller branch probability $p$. The decoder must return the logical zero exactly on that reference.

The paper gives the exact first-order response of the optimal mean coherence $H(p)$ at $p=0$. If $M$ is the product-reference optimum, then $H(p)^2/M^2=1-\mathcal L p+O_G(p^2)$. The coefficient $\mathcal L$ is a minimum of a weighted phase-mismatch energy. It is independent of which maximizing product allocation is used. It vanishes exactly when the positive-mass support is bipartite.

On a weighted triangle with pair probabilities $(1/4,3/8,3/8)$, the loss coefficient is $13/77$. Increasing the probability of the first pair makes the optimal phases collinear at $1/(1+\sqrt3)$. Only at the larger threshold $1/(1+\sqrt2)$ does the third site leave the allocation and the product optimum become attainable. The paper also gives a monotone scalar rule for the coefficient on any odd cycle.

## Reproduce

Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8.

```sh
sha256sum -c SHA256SUMS
sh test.sh
python3 cycle.py .075 .23125 .23125 .23125 .23125
```

The last command gives the five-cycle solution for the displayed positive site masses, with pair probabilities proportional to the square roots of adjacent mass sums. [cycle.py](cycle.py) checks the scalar regimes using phase closure, constrained numerical searches and direct tensor scores. [validate.py](validate.py) checks seven weighted triangle cases and five nonunique allocations on a disjoint triangle and square. The tests use synthetic states.

Use `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the paper and plot. Check the distributed hashes before rebuilding because TeX records creation times. The asymptotic remainder is specific to the fixed graph and probabilities. The general optimum at nonzero $p$ remains open.

The [MIT license](LICENSE) applies to the original software only. The manuscript, figure, and test outputs are excluded.
