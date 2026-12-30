# Source-Dependent Quantum Compression with Finite Classical Labels

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Source-Dependent-Quantum-Compression.pdf) · [BibTeX](Source-Dependent-Quantum-Compression.bib) · [RIS](Source-Dependent-Quantum-Compression.ris)

For an arbitrary mixed source, the paper reduces optimal entanglement fidelity with a finite classical alphabet to a weighted spectral problem over projection averages. For two equal sectors, the exact formula pairs source eigenvalues. For two unequal sectors, a scalar concave optimization can be solved by checking finitely many principal-angle switches. Rank-one registers and rank-one complements admit exact finite-label formulas and exact minimum label counts for attaining unrestricted fidelity.

For a qutrit of spectrum \((9,8,6)/23\) and a qubit register, two labels attain \(361/529\). Three labels are necessary and sufficient for the unrestricted optimum \(362/529\). The examples are theoretical calculations with explicit encoders and decoders.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use standard-library Python 3. They verify principal-angle ordering, rational fidelity and budget certificates, Fourier constructions, concrete channel marginals and the unequal-sector switches. The PDF uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
