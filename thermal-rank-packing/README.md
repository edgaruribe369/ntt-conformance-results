# Spectral Rank Packing for Thermal-Assisted Quantum Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Thermal-Rank-Packing.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Thermal-Rank-Packing.bib) · [RIS](Thermal-Rank-Packing.ris)

A deterministic projective measurement puts the most probable mixed-register eigenstates into useful ancilla slots and the least probable into filler slots. The remaining eigenstates enter a separately recorded measurement on the copies. For fixed readout templates, the Fisher deficit bound admits an exact binary search in each Schur sector. With thermal qubits, the two spectral tails give a strictly lower sufficient coefficient of logarithmic register size for the stated certificate.

At 1,024 modeled qubit copies, excitation probability 0.20 and 1% relative tolerance, the rank split certifies the target with 58 ancillary qubits. The matched prefix-only certificate requires 75. The model assumes a centered local problem and an arbitrary terminal projective readout. The proof treats all measurement outcomes. The finite comparison concerns sufficient bounds and does not measure hardware performance.

- Run `sh test.sh` with Python 3 and NumPy. A seeded dense check constructs the joint PVM and checks the bound on 207 small-spin cases. The tests compare exact shell totals and the rank optimizer against brute force at small sizes. The worked designs use every spin sector and exact integer and rational arithmetic, with a certified downward rounding of the fallback Fisher trace.
- Run `sh paper/build.sh` with LaTeX and BibTeX to build the preprint from its source.
- Run `sha256sum -c SHA256SUMS` from this directory to check the published source and PDF.

The MIT license applies to the original code in this directory. Sources and mathematical context are credited in the paper.
