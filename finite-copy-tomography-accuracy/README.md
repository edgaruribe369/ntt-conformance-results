# Uniform Ancilla Bounds for Finite-Copy Quantum Tomography

Edgar Uribe · 28 December 2026 · Research preprint

[Paper (PDF)](paper/Finite-Copy-Tomography-Accuracy.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Finite-Copy-Tomography-Accuracy.bib) · [RIS](Finite-Copy-Tomography-Accuracy.ris)

For every copy count, the construction gives a finite-copy local Fisher trace deficit within a factor \(1+\varepsilon\) of the unrestricted minimum. The pure ancillary dimension is \(O(\log(2/\varepsilon))\) for qubits and \(O(d^2/\varepsilon)\) for arbitrary local dimension \(d\), using two different proofs.

At 1,024 qubit copies, the modeled Fejér grid measurements with ancillary dimensions 6, 8 and 10 have deficits 0.08975%, 0.00485% and 0.000994% above the unrestricted minimum, respectively. Compact-window and quadrature bounds in the paper give conservative analytic guarantees. The examples use separately specified smooth cutoff parameters and are model computations.

## Reproduce

Run from this directory. Tests use Python 3, NumPy, and SciPy. The paper uses pdfLaTeX, BibTeX, and the standard AMS LaTeX packages.

    sha256sum -c SHA256SUMS
    sh test.sh
    sh paper/build.sh

[test-results.txt](test-results.txt) records the reference output. The original code is MIT licensed. Cite Edgar Uribe using the BibTeX or RIS entry above.
