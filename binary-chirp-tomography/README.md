# Tomography with Binary Chirp Parents

Edgar Uribe · 31 December 2026

[Preprint PDF](paper/Binary-Chirp-Tomography.pdf) · [LaTeX source and proofs](paper/main.tex) · [References](paper/references.bib) · [BibTeX citation](Binary-Chirp-Tomography.bib) · [RIS citation](Binary-Chirp-Tomography.ris)

The raw outcomes of the binary chirp joint measurement reconstruct the real symmetric part of a state in dimension 4^m. The paper gives the exact frame spectrum, the per-shot variance for estimating visible Pauli coordinates, and optimal weighting for that frame. It then gives a minimum-size parity phase schedule for full tomography, the best exposure allocation, and the joint optimum over exposing weights and exposure probabilities. The results are modeled.

## Reproduce

Run with Python 3, pdfLaTeX, and BibTeX.

```sh
python3 tests/check_spectrum.py
python3 tests/check_masks.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests independently sum integer characters in dimensions 4, 16, and 64, check phase-gate transforms and allocations, and verify the worked optimizer. The byte comparison assumes the same TeX toolchain. The MIT license applies to original code only.
