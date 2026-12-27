# Quantum Channel Metrology with an Erased Reference

**Edgar Uribe · Research preprint · 27 December 2026**

[PDF](paper/Broadcast-Erasure-Metrology.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Broadcast-Erasure-Metrology.bib) · [RIS](Broadcast-Erasure-Metrology.ris) · [Reference results](test-results.txt)

The paper solves the local calibration problem at complete depolarization when a reference survives with known or estimable probability and erasure is heralded. It gives the exact rank-dependent SLD frontier, simultaneous measurement designs, and the different Schmidt-spectrum threshold that governs relative-entropy curvature.

Run the reproducible numerical checks with Python, NumPy and SciPy:

    sh test.sh

The scripts verify the analytic formulas using deterministic simulated channel inputs and rate comparisons. The preprint defines the memory-loss model and states the preparation and readout conditions.

Build the PDF with a LaTeX distribution supplying pdfLaTeX and BibTeX:

    sh paper/build.sh

Verify distributed checksums:

    sha256sum -c SHA256SUMS

MIT applies to original test and build code. Cite the preprint using the linked citation records.
