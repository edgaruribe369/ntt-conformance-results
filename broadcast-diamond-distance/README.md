# Exact Diamond Distance to Broadcast Compatibility

**Edgar Uribe · 27 December 2026**

[Preprint](paper/Broadcast-Diamond-Distance.pdf) · [BibTeX](Broadcast-Diamond-Distance.bib) · [RIS](Broadcast-Diamond-Distance.ris)

The paper gives the exact normalized diamond distance from an axisymmetric qudit channel to the set of (k)-receiver compatible channels. Three Choi probabilities give the metric. The closest channel can preserve the return rate, preserve one Choi coordinate, or land at a supporting contact. It also gives an exact semidefinite program for nonuniform phase-covariant channels, the exact Hausdorff spacing of finite receiver counts and the gap to entanglement breaking and a three-outcome confidence test.

In the qutrit example with return rate 20/21 and Bell probability 5/9, the nearest three-receiver compatible channel moves both coordinates and has distance 1/21. The results describe ideal channels and local simulations.

## Reproduce

- Run `sh test.sh` with Python 3, NumPy and SciPy for the full-occupation dual and primal checks, exact worked examples and explicit Choi tests. See `test-results.txt`.
- Run `sh paper/build.sh` with pdfLaTeX and BibTeX.
- Run `sha256sum -c SHA256SUMS` to verify the release before rebuilding.

The MIT license applies to the original Python and shell code. The preprint and LaTeX source are copyright © 2026 Edgar Uribe.
