# Localized Dilations Reduce the Thermal Cost of Quantum Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Localized-Thermal-Dilation.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Localized-Thermal-Dilation.bib) · [RIS](Localized-Thermal-Dilation.ris)

A localized completion of the compact spin-coherent frame controls Fisher loss when additional ancillary input columns are populated. A fixed Fourier rotation assigns the same nominal loss to every filler label. For binary thermal sites at 20% excitation and fixed relative tolerance, the resulting sufficient leading coefficient of log copy count is 0.74911, compared with 1.18547 under the generic filler bound. Finite modeled thresholds and the distinction between leading and finite-size effects are given in the paper.

- Run **sh test.sh** with Python 3 and NumPy to test explicit joint projective measurements, mixed-input Fisher bounds and complement equalization.
- Run **sh test.sh --examples** to reproduce the numerical examples. The schedule comparison reuses the exact spectrum and dyadic fallback code from the sibling **thermal-rank-packing** project.
- Run **sh paper/build.sh** with LaTeX and BibTeX, or **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code. The numerical examples evaluate a model without hardware data.
