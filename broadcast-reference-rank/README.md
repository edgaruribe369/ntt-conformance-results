# Entangled Reference Rank for Axisymmetric Quantum Channel Tests

**Edgar Uribe · Research preprint · 27 December 2026**

[PDF](paper/Broadcast-Reference-Rank.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Broadcast-Reference-Rank.bib) · [RIS](Broadcast-Reference-Rank.ris) · [Reference results](test-results.txt)

The paper finds the exact directional Fisher information under a Schmidt-rank budget at complete depolarization. It also establishes an optimal Fourier subspace for flat Schmidt spectra on a signed family and a quantitative dimension deficit for finite full-support channel pairs.

Run the numerical checks with Python, NumPy and SciPy:

    sh test.sh

The checks use deterministic channel models, direct matrix computations and finite probability examples. The preprint gives analytic proofs and the allowed preparation and readout model.

Build the PDF with a LaTeX distribution supplying pdfLaTeX and BibTeX:

    sh paper/build.sh

Verify the distributed checksums:

    sha256sum -c SHA256SUMS

MIT applies to original test and build code. Cite the preprint using the linked citation records.
