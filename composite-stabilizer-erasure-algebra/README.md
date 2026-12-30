# The Recoverable Algebra of Composite-Qudit Stabilizer Erasures

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Composite-Stabilizer-Erasure-Algebra.pdf) · [BibTeX](Composite-Stabilizer-Erasure-Algebra.bib) · [RIS](Composite-Stabilizer-Erasure-Algebra.ris)

After a known site erasure, arbitrary cyclic-dimension stabilizer codes induce a noiseless quantum factor in each surviving classical sector. The paper computes those dimensions using Smith invariants of projected generators and their restricted commutator. The result includes nonfree stabilizers and repeated-prime carrier dimensions.

If the survivor has \(z\) sectors of quantum dimension \(b\), its exact unassisted hybrid capacity is \(z\lfloor b/q\rfloor\) classical messages with a \(q\)-dimensional coherent payload per message. Two four-ququart codes have matching projected stabilizer image sizes and full-code entanglement fidelity \(1/32\), but different quantum dimensions. The examples are finite calculations from the stated codes.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use standard-library Python 3. They enumerate finite Pauli label groups, compare restricted Smith cardinalities against exact counts and verify concrete ququart examples. The PDF uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
