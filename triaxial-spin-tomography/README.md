# Bounded-Ancilla Readout for Triaxial Qubit Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Triaxial-Spin-Tomography.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Triaxial-Spin-Tomography.bib) · [RIS](Triaxial-Spin-Tomography.ris)

An exactly resolving readout uses compact chirped spin windows and azimuth filters to approach the known unrestricted weighted Fisher coefficient for every fixed positive definite weight matrix. For fixed relative coefficient tolerance, its pure ancillary dimension is independent of spin and copy count. The examples evaluate modeled spin readouts and include no hardware measurements.

- Run **sh test.sh** with Python 3 and NumPy 2.0 or later to check the resolving identity, Fisher contraction, angular target and chirp.
- Run **sh test.sh --examples** to reproduce the smaller model comparisons. Run **sh test.sh --large** for the larger spins, which can take several minutes.
- Run **sh paper/build.sh** with LaTeX and BibTeX, or **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. Mathematical sources are credited in the preprint.
