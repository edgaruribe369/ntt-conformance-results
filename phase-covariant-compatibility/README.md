# Exact Broadcast Compatibility of Phase-Covariant Qubit Channels

**Edgar Uribe · 27 December 2026**

[Preprint](paper/Phase-Covariant-Compatibility.pdf) · [BibTeX](Phase-Covariant-Compatibility.bib) · [RIS](Phase-Covariant-Compatibility.ris)

The paper gives the exact coherence ceiling for a phase-covariant qubit channel to occur as the common marginal of a broadcast to any specified number of receivers. The four branches use exact basis-state return rates, and each has a constructive extension. Integer excitation weights matter. A channel with both return rates 5/8 and coherence 0.62 has depth three, even though its Bell fidelity is below the unrestricted four-receiver limit.

## Reproduce

- Run `sh test.sh` with Python 3, NumPy and SciPy to check the analytic certificates, the unrestricted-sector numerical optimization and the full Choi reductions. See `test-results.txt` for a reference run.
- Run `python3 tests/exact_depth.py 47/80 47/80 7/40` for the equilibrium-half damping example. The arguments are the two correct-bit probabilities and the squared coherence. Add `--receivers 172` to test a specified count. These tests use only Python's standard library.
- Run `sh paper/build.sh` with pdfLaTeX and BibTeX.
- Run `sha256sum -c SHA256SUMS` to verify the release before rebuilding.

The MIT license applies to original Python and shell code. The preprint and its LaTeX source are copyright © 2026 Edgar Uribe. The results are analytic and simulated for ideal channel models.
