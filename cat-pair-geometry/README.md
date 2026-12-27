# Planar Distance Geometry of Two-Survivor Cat Recovery

Edgar Uribe · Research preprint · 26 December 2026

[Paper](paper/Pair-Geometry.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Pair-Geometry.bib)

The decoder learns which pair survives. It must return the reference exactly. The reference superposes the all-zero and all-one qubit strings with smaller branch probability $p$.

- **Any weighted pair graph.** One product encoding can simultaneously match or exceed the coherence on all pairs. The optima are equal exactly when some optimal product allocation has bipartite induced support.
- **Uniform pairs and a small second branch.** The derivative of the squared score, normalized by the product-reference score squared, is $-1+R_n^2/4$. Here $R_n$ is the largest average distance of $n$ planar points of mean-square radius one. Its large-size limit is $\pi/\sqrt6$.
- **Uniform pairs at balance.** A second distance formula uses a configuration paired with its reflection through the origin. The relative optimum tends to $\pi/\sqrt{12}$, about 90.69% of the product benchmark. The paper proves the first finite-size corrections for both distance problems.

At eight sites and $p=10^{-4}$, a heptagon and an origin in the hole layer beat every signal with uniform moduli within the two layers. Exact rational arithmetic certifies a gap exceeding $4.24\times10^{-8}$ in product-normalized amplitude. The optimization at arbitrary finite size and intermediate branch weights remains open.

## Reproduce

Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

- [verify.py](verify.py) compares 2,142 pair calculations to direct tensor traces and checks the graph saturation witnesses and both planar reductions.
- [certificate.py](certificate.py) verifies the eight-site comparison with rational arithmetic and needs only standard Python.
- [geometry.py](geometry.py) compares several explicit finite planar configurations. Its table reports feasible witness values.
- [plot.py](plot.py) regenerates the vector figure with the eight-site configurations.

Run `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the paper and figure. Verify distributed hashes first because TeX records creation times.

The tests use synthetic states and exact formulas. The [MIT license](LICENSE) applies to original software only. The manuscript, figure, and test outputs are excluded.
