# Sampling at the Jacobi Variance Threshold

Edgar Uribe · 29 December 2026

[Preprint](paper/Jacobi-Critical-Ridge-Sampling.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Jacobi-Critical-Ridge-Sampling.bib) · [RIS](Jacobi-Critical-Ridge-Sampling.ris)

We prove a Gaussian limit for the studentized sample mean of a marked Jacobi projector compression at the infinite-variance threshold. For a row of N draws and ridge t, the sample variance grows as D times the smaller of log(1/t) and log N. The mean-square-optimal simple ridge is asymptotic to D/(4H²N), where H determines the mean bias. A correction using the same draw at two ridges halves the leading sampling variance at the chosen ridge scale and still gives a centered Gaussian limit for the unregularized target. The paper proves these statements and computes exact constants for a uniform one-edge model and an independently redrawn two-qubit Pauli Fisher model.

## Reproduction

Run `./test.sh` from this folder with Python 3. The suite uses standard-library arithmetic, simulation and quadrature to check the uniform examples, the scaling transition and the Pauli constants. Inputs are generated from the models in the paper. The recorded results contain no hardware measurements.

Run `./paper/build.sh` with pdfLaTeX and BibTeX to regenerate the preprint. Run `sha256sum -c SHA256SUMS` to verify the archived files.

The MIT license applies to the original code in this project.
