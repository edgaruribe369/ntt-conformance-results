# The Statistical Cost of Quantum Broadcast Compatibility

**Edgar Uribe · Research preprint · 27 December 2026**

[PDF](paper/Broadcast-Test-Cost.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Broadcast-Test-Cost.bib) · [RIS](Broadcast-Test-Cost.ris) · [Reference results](test-results.txt)

The paper gives exact least favorable compatible channels and statistical error exponents for signed axisymmetric broadcast tests. It proves a sharp high-return shot law and shows when simple single-system tests attain it. In an interior qutrit example the leading single-use reference-free miss exponent is half the Bell-readout exponent, even with arbitrary output POVMs and classical feedback.

Run the independent numerical routines with Python, NumPy, SciPy and mpmath:

    sh test.sh

The scripts check the probability projections, scalar face optima, large receiver-count regimes, and the Fisher bound. They use ideal channel models. The proofs and experimental assumptions are in the preprint.

Build the PDF with a standard LaTeX installation that supplies pdfLaTeX and BibTeX:

    sh paper/build.sh

Verify the distributed files:

    sha256sum -c SHA256SUMS

MIT applies to the original test and build code. Cite the preprint using the linked citation records.
