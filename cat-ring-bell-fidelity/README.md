# Bell Fidelity and Maximum Cuts after Pair Erasure

**Edgar Uribe · 27 December 2026**

[Preprint](paper/Ring-Bell-Fidelity.pdf) · [BibTeX](Ring-Bell-Fidelity.bib) · [RIS](Ring-Bell-Fidelity.ris)

When an erasure flag names two surviving qubits of a cat encoding, the best decoder that returns the prescribed logical zero combines a population term and a coherence term. Maximum cuts control the population term. On odd rings with at least nine sites, weighting the maximum cuts produces one pure encoding that attains the optimal mean Bell fidelity on every surviving pair. The paper also gives the exact optimum on even rings and solves a separate worst-input objective for the averaged channel.

The balanced nine-site example gives a Bell fidelity of 0.555297555 on every pair. This exceeds the separable-state overlap threshold of one half. The numbers describe ideal erasures and local simulations.

## Reproduce

- Run `sh test.sh` with Python 3 and NumPy to reconstruct the pure states, take their reduced matrices, and verify the reported results. The output is compared with `check_fidelity_cycle.txt`.
- Run `sh paper/build.sh` with pdfLaTeX, BibTeX and the packages listed in `paper/main.tex` to build the PDF.
- Run `sha256sum -c SHA256SUMS` to verify the released files before rebuilding.

The MIT license applies to the original Python and shell code. The preprint and its LaTeX source are copyright © 2026 Edgar Uribe.
