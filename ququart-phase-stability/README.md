# Quadratic Stability of Qubit Simulation at a Ququart Phase Boundary

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Ququart-Phase-Stability.pdf) · [BibTeX](Ququart-Phase-Stability.bib) · [RIS](Ququart-Phase-Stability.ris)

The preprint bounds the optimal statistical error of simulating erasure-flagged ququart measurements with a qubit and a classical flag. Along a continuous basis deformation where exact simulability has a threshold jump, a Gram-gap witness and a phase-adjusted decoder give matching quadratic orders for the optimal error. The same quadratic order holds for the white noise needed to restore exact simulation at fixed erasure.

The witness uses correct and wrong clicks on twelve trusted basis-state preparations. For the worked phase in the paper, a concrete simulator attains a worst-case total variation error of 5/2709. The results are modeled.

## Reproduce

Run with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The standard-library tests check exact Gaussian-rational phase compensation, sign-averaged measurement effects, the leakage witness, and diagonal white-noise completion. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
