# The Critical Erasure Window of Random Stabilizer Codes

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Random-Stabilizer-Erasure-Window.pdf) · [BibTeX](Random-Stabilizer-Erasure-Window.bib) · [RIS](Random-Stabilizer-Erasure-Window.ris)

The preprint counts recoverable classical sectors and coherent dimensions for uniform prime-dimensional stabilizer codes after a fixed erasure. At the correction threshold, a rectangular random-matrix nullity controls full-code entanglement fidelity. Conditional on that nullity, a second alternating-matrix law controls the surviving algebra. The paper gives an explicit total variation estimate.

In a four-qubit example, conditioning on full-code fidelity \(1/4\) leaves two possibilities. A fraction \(35/53\) preserves a coherent qubit, and \(18/53\) preserves four one-dimensional classical sectors. The results are mathematical ensemble predictions.

## Reproduce

Run with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

Standard-library tests compare the finite counts to row-echelon enumeration, check the embedding product and both matrix laws, and verify exact cases of the total variation bound. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
