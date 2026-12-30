# Entanglement from Powers over Finite Rings

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Prime-Power-Phase-Entanglement.pdf) · [BibTeX](Prime-Power-Phase-Entanglement.bib) · [RIS](Prime-Power-Phase-Entanglement.ris)

Controlled product-of-powers phases give exact entanglement spectra over prime powers and their Chinese remainder products. The largest power determines the Rényi transition, while its multiplicity sets the logarithmic corrections and the polynomial factor in the concentration failure probability. A single power admits a sharper lattice prefactor.

Two modeled states in dimension 155 share Schmidt rank 12 with reversed optimal conversion probabilities at target ranks 7 and 10. The paper also gives a finite Fourier-readout purity calculation.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use standard-library Python 3.9 or later. They compare exact modular histograms with arithmetic predictions, check composite and dyadic examples, verify Rényi moments and compute finite concentration probabilities. The PDF uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
