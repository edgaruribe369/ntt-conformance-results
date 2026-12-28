# The Sharp Collective Fisher Loss at a Maximally Mixed Center

Edgar Uribe · Research preprint · 27 December 2026

[Read the paper](paper/Sharp-Collective-Fisher.pdf) · [BibTeX](Sharp-Collective-Fisher.bib) · [RIS](Sharp-Collective-Fisher.ris)

For two noncommuting local scores at a maximally mixed point, the paper gives the exact leading loss when one measurement jointly reads many independent outputs. A lower bound localizes the collective commutator. A three-stage Gaussian readout with adaptive variance attains the coefficient. The paper also gives the sharp asymmetric budget law, the limit region of the Fisher deficit matrix, and the second-order locally unbiased covariance.

Run `sh test.sh` with Python 3 and NumPy to reproduce the model checks. The program integrates the explicit tensor-product measurements and compares the adaptive disturbance in the outcome and Fourier representations. It also verifies the Pauli spectral moment by binomial convolution. Use `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the preprint. From this folder, `sha256sum -c SHA256SUMS` checks the distributed files.

The MIT license applies to original code. The paper's bibliography credits prior work.
