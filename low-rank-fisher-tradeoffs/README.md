# Singular Fisher Tradeoffs for Four and Six Quantum Scores

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Low-Rank-Fisher-Tradeoffs.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Low-Rank-Fisher-Tradeoffs.bib) · [RIS](Low-Rank-Fisher-Tradeoffs.ris)

For a generically invertible scored block in full collective tomography, four retained scores admit an exact criterion for ordinary versus squared-logarithmic omitted Fisher loss. With six retained scores the Jacobi covariance identity rules out binary harmonic cubics, and the loss grows as one of the first three powers of a logarithm. Examples on three qubits attain all three powers.

- Run **sh test.sh --examples** with Python 3 and NumPy to reproduce [test-results.txt](test-results.txt), including the exact enumeration of all 5,005 two-qubit Pauli score sets and modeled path frequencies.
- Run **sh paper/build.sh** with LaTeX and BibTeX.
- Run **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code.
