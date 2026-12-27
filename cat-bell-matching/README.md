# Matching and Broadcast Bounds for Bell Recovery

**Edgar Uribe · 27 December 2026**

[Preprint](paper/Matching-Bell-Recovery.pdf) · [BibTeX](Matching-Bell-Recovery.bib) · [RIS](Matching-Bell-Recovery.ris)

The paper gives an exact joint population and coherence region for broadcast channels with one preserved pure input. Applying it to disjoint survivor pairs bounds Bell fidelity and worst-input entanglement fidelity. A minimum vertex cover attains the bounds for every bipartite survivor graph. The five-site ring has an exact winding optimum. On balanced odd rings of seven or more sites, a fourth-order perturbation improves uniform winding. A rational seven-site example verifies strict improvement while the exact seven-site optimum remains open.

The eight-site tree example attains Bell fidelity 5/8 on every eligible pair and guarantees worst-input entanglement fidelity 3/5. Results use ideal operations and local simulations.

## Reproduce

- Run `sh test.sh` with Python 3, NumPy, SymPy and mpmath. See `test-results.txt` for a reference run.
- Run `python3 tests/fidelity_seven.py` for the seven-site rational certificate using only the Python standard library.
- Run `sh paper/build.sh` with pdfLaTeX and BibTeX to typeset the proof.
- Run `sha256sum -c SHA256SUMS` to verify the released files before rebuilding.

The MIT license applies to the original Python and shell code. The preprint and its LaTeX source are copyright © 2026 Edgar Uribe.
