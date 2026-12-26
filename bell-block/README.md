# When Stabilizer Measurements Fall Short in One-Way Bell Verification

Edgar Uribe · Research preprint · December 26, 2026

[Read the paper](paper/Bell-Blocks.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [Cite this work](Bell-Blocks.bib)

**Can Alice always use stabilizer measurements to verify Bell pairs?** In the one-way, perfect-completeness model with independent, identically prepared inputs, graph bases attain the optimum at lengths 1–6 and 8–12 for fidelity cutoffs from 1/2 up to 1 (exclusive). Seven is different.

At a cutoff of 1/2, the best stabilizer strategy has worst false acceptance 29/2187. A generalized measurement drawn from Lewis’s icosahedral family achieves 1760/133407. The absolute difference is 1/14823. Theorem 4 derives an interval of strict advantage. The unrestricted optimum at seven remains unresolved here. The advantage is small and the generalized measurement could be costly to implement.

## Reproduce the calculations

Run `sh test.sh` in this directory with Python 3.10+ and NumPy. Tested with Python 3.12.16 and NumPy 2.3.5. No network, external datasets or quantum hardware are required.

- [verify.py](verify.py) checks the shadow identities over a rational basis, graph support counts against binary cut ranks, and sample costs by dynamic programming.
- [seven.py](seven.py) computes the seven-site purity polynomials twice, using reduced matrices and all Pauli words. It also checks the analytic gap.
- [qubit.py](qubit.py) runs 72 dense matrix comparisons on lengths 1–6 with isotropic and coherent inputs. Floating residuals may vary. The tolerance is 1e-11.
- [results.txt](results.txt) contains the exact reference output. The row at seven in the graph list is the stabilizer benchmark.

Verify the distribution with `sha256sum -c SHA256SUMS` before rebuilding. Run `sh paper/build.sh` with pdfLaTeX and BibTeX to regenerate the paper. PDF timestamps can vary.

## Scope and credit

The [references](paper/references.bib) include the prior joint tests, extremal-graph and purity results, and the source of the seven-site family. All comparisons concern ideal operations. No physical performance was measured. The [MIT license](LICENSE) applies to original software only. The paper and data are excluded.
