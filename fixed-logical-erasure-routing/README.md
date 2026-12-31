# Erasure Routing at Fixed Logical Dimension in Random Stabilizer Codes

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Fixed-Logical-Erasure-Routing.pdf) · [BibTeX](Fixed-Logical-Erasure-Routing.bib) · [RIS](Fixed-Logical-Erasure-Routing.ris)

The preprint gives the distribution of coherent and shared classical logical information after a specified erasure. It treats global uniform prime-qudit stabilizer codes with a fixed number of logical qudits and a fixed difference between the two physical block sizes. The finite distribution is an explicit tilt of the limit. The paper gives a total variation bound and its leading rate.

For one logical qubit and balanced blocks, the limiting probability of coherent recovery on the survivor is about 0.1690. A shared classical bit occurs with probability about 0.6619. The remaining probability is coherent recovery on the erased side. These are mathematical ensemble predictions.

## Reproduce

Run with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The standard-library tests compare the finite count to exhaustive binary generator enumeration, verify exact finite reweighting over several prime fields, and check the probability and moment formulas using rational enclosures. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
