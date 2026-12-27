# Finite Certificates for Cat Recovery on Odd Qubit Cycles

Research preprint by Edgar Uribe, 26 December 2026.

The triangle has three coherence regimes, while every odd cycle of length at least five has two. The paper supplies an analytical proof for lengths seven and up, a ten-interval rational certificate for five sites, and an explicit three-qubit encoder and measurement prediction.

- [Preprint PDF](paper/Odd-Cycle-Certificates.pdf)
- [Triangle proof](paper/triangle.tex) and [finite-cycle certificate](paper/certificate.tex)
- [Independent five-cycle verification](Independent-Pentagon.md)
- [BibTeX](Odd-Cycle-Certificates.bib) and [RIS](Odd-Cycle-Certificates.ris)

## Reproduction

Run `sh test.sh` from this directory. Both exact-arithmetic certificates use the Python standard library. The simulated partial traces and variance checks use NumPy. The reference run used Python 3.12.16 and NumPy 2.3.5. The independent subdivision certificate can take a few minutes.

Run `sh paper/build.sh` with pdfLaTeX, BibTeX, and the packages listed in `paper/main.tex` to rebuild the preprint. Check the distributed files with `sha256sum -c SHA256SUMS` before rebuilding.

The MIT license applies to the original software.

