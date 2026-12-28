# Exact Priority and the Finite-Copy Fisher Gap

Edgar Uribe · Research preprint · 27 December 2026

[Read the paper](paper/Collective-Fisher-Priority.pdf) · [BibTeX](Collective-Fisher-Priority.bib) · [RIS](Collective-Fisher-Priority.ris)

For two noncommuting local scores at a maximally mixed center, the best simultaneous measurement has weighted total Fisher loss of order the square root of the number of copies. The paper proves matching orders using the collective Casimir and a Gaussian readout, and gives sharp asymmetric loss orders when one score has a stricter absolute loss budget. It also gives an exact priority law at a commuting full-rank center and a two-copy gain threshold for repeated qubit blocks.

Run `sh test.sh` with Python 3 and NumPy to reproduce the model calculations. The suite checks explicit two-copy POVMs, equal-eigenvalue pinching, the Casimir sector identities, and the sequential Gaussian construction. Use `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the preprint. From this folder, `sha256sum -c SHA256SUMS` checks the distributed files.

The MIT license applies to original code. See the paper for references and prior work.
