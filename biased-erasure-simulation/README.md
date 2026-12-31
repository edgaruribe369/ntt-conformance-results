# Unequal Erasure Efficiencies in Quantum Measurement Simulation

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Biased-Erasure-Simulation.pdf) · [BibTeX](Biased-Erasure-Simulation.bib) · [RIS](Biased-Erasure-Simulation.ris)

The preprint gives the joint region of setting-dependent efficiencies for exact simulation of mutually unbiased measurements through a two-dimensional quantum register and a classical flag. For signed ternary overlap phases it also gives the three-dimensional region. The phase choice that minimizes normalization cost works for every set of weights on the three settings.

For the complete qutrit family, four ball constraints characterize the two-dimensional region. One setting can reach efficiency 2/3 while the other three each reach 2/5. The proof gives a nine-flag instrument attaining that boundary point.

## Reproduce

Run with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The standard-library tests check the unequal phase comparison with rational bounds, the dimension-twelve two-setting example, and the qutrit instrument in exact Eisenstein arithmetic. All results are from the mathematical model. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
