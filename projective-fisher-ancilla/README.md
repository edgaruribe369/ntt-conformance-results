# Projective Readout and Pure Ancilla Cost in Local Quantum Tomography

Edgar Uribe · 27 December 2026 · Research preprint

[Paper (PDF)](paper/Projective-Fisher-Ancilla.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Projective-Fisher-Ancilla.bib) · [RIS](Projective-Fisher-Ancilla.ris)

A single projective measurement on the copies alone has a strict local Fisher-trace gap at the maximally mixed state. The exact two-qubit projective optimum is 8/3, compared with 3 for general measurements. For fixed local dimension d, attaining the unrestricted optimum with a single projective readout takes a pure ancillary Hilbert space of order n^(d(d−1)/4). A separate construction gives a projective readout on qubits alone with a fractional deficit of order at most n^(−1/3).

The PDF contains the proofs, including the operator-valued cubature bound and full four-dimensional two-qubit optimization. The numerical examples use a mathematical model with independently prepared copies. They give Fisher traces and ancillary dimensions at the maximally mixed point. Circuit depth and hardware noise are outside the model.

## Reproduce

Run these commands from this directory. The checks use Python 3 with NumPy and SciPy. The manuscript uses pdfLaTeX, BibTeX, and the standard AMS LaTeX packages.

```sh
sha256sum -c SHA256SUMS
sh test.sh
sh paper/build.sh
```

[test-results.txt](test-results.txt) records the reference output. The original code is MIT licensed. Cite Edgar Uribe using the BibTeX or RIS entry above.
