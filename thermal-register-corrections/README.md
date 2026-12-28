# Finite-Size Corrections for Thermal Registers in Quantum Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Thermal-Register-Corrections.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Thermal-Register-Corrections.bib) · [RIS](Thermal-Register-Corrections.ris)

The proof gives a two-sided bound on the optimized spectral rank certificate for an arbitrary positive, nonuniform finite product spectrum. It specifies the coefficient of the log-log correction to the register size and localizes the threshold within a bounded number of sites. It includes the case where the filler rank straddles the minimum-eigenvalue shell. A separate lower bound covers every terminal projective readout for centered qubit tomography.

The examples use exact integer spectra and certified threshold comparisons, including incommensurate surprisal gaps and a degenerate minimum. They evaluate the mathematical certificate without device data.

- Run **sh test.sh** with Python 3 for small brute-force comparisons and coefficient tests.
- Run **sh test.sh --examples** to reproduce the full table and additional sizes in [test-results.txt](test-results.txt). The largest nonlattice check orders about 200,000 types and can take longer than the unit tests.
- Run **sh paper/build.sh** with LaTeX and BibTeX to build the paper.
- Run **sha256sum -c SHA256SUMS** from this directory to verify the source, PDF and checks.

MIT applies to the original code. Mathematical and contextual sources are credited in the paper.
