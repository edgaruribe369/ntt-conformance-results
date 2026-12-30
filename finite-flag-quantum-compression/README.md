# Quantum Compression with a Finite Classical Register

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Finite-Flag-Quantum-Compression.pdf) · [BibTeX](Finite-Flag-Quantum-Compression.bib) · [RIS](Finite-Flag-Quantum-Compression.ris)

A sender compresses an \(m\)-dimensional quantum payload into a noiseless \(b\)-dimensional register with at most \(z\) classical labels. The paper gives the exact fidelity as a block-projection optimization and equivalent uniform-weight spectral problem. Two general dimension ranges admit closed formulas and explicit codes, and the three-label case also has a closed formula between them. Saturating \(b/m\) is equivalent to a tight fusion frame of rank-\(b\) projections.

Two labeled qubit sectors transmit a qutrit with optimized entanglement fidelity \((3+2\sqrt2)/9\). This also describes a two-site ququart parity-code erasure. The paper includes a two-sector formula with unequal register dimensions and the rate of fidelity decay under independent repetitions. The examples are calculations for the stated channel models.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use standard-library Python 3. They check the explicit encoder and fidelity certificates, bounded families of complement projectors, rank-bound constructions, random small projections, and the unequal-sector example. The PDF uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
