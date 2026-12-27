# Occupation Counts and Exact Qudit Broadcast Compatibility

**Edgar Uribe · 27 December 2026**

[Preprint](paper/Qudit-Compatibility.pdf) · [BibTeX](Qudit-Compatibility.bib) · [RIS](Qudit-Compatibility.ris)

The paper gives an exact occupation-matrix test for a phase-covariant qudit channel to be the common marginal of a broadcast. It constructs a bosonic extension whenever the test passes. For uniform return and real coherence it gives four upper branches and a lower boundary from two spectra of order at most three.

The qutrit example with return probability 5/9 and coherence 0.55 is compatible with exactly two receivers. The third fails because the allowed occupation counts are integers. At return probability 3/4 and coherence magnitude 27/200, the two coherence signs give depths 100 and 74.

## Reproduce

- Run `sh test.sh` with Python 3 and NumPy. The tests check full Choi marginals, Gram reconstruction, spectral bounds and worked extension depths. See `test-results.txt`.
- Run `sh paper/build.sh` with pdfLaTeX and BibTeX.
- Run `sha256sum -c SHA256SUMS` to verify the release before rebuilding.

The MIT license applies to the original Python and shell code. The preprint and its LaTeX source are copyright © 2026 Edgar Uribe. The examples are for ideal channel models.
