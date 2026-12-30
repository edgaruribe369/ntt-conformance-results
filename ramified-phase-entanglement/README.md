# Polynomial Phase Entanglement and Critical-Value Collisions

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Ramified-Phase-Entanglement.pdf) · [BibTeX](Ramified-Phase-Entanglement.bib) · [RIS](Ramified-Phase-Entanglement.ris)

The paper computes the modular value distributions of polynomial phase states by local isometric charts, including wild ramification. It gives a critical Rényi coefficient determined by the local ramification orders, critical values, and unit cosets. Branch collisions also affect concentration at a growing target rank.

Two quartics over the same prime have the same local orders. At modulus 81 their deterministic concentration ranks are four and nine. At modulus \(3^{4n}\) and target rank \(3^{3n}\), their optimal failure probabilities scaled by \(3^n\) tend to \(13/4\) and \(15/8\), respectively. The values are calculations for the stated models.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use standard-library Python 3. They compare arithmetic charts against exact modular histograms, including collisions, wild cases, and examples without critical points. They also check purity and exact Vidal conversion probabilities. The PDF uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
