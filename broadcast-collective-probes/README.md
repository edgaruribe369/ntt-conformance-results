# Independent Probes and Collective Readout for Quantum Broadcast Tests

**Edgar Uribe · Research preprint · 27 December 2026**

[PDF](paper/Broadcast-Collective-Probes.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Broadcast-Collective-Probes.bib) · [RIS](Broadcast-Collective-Probes.ris) · [Reference results](test-results.txt)

The paper derives the optimal leading Stein and fixed-risk constants for independent preparations with collective output readout and classical feedback on the signed axisymmetric broadcast face. It also proves an exact transition for the best Stein probe families on a finite-displacement channel line.

Run the checks with Python, NumPy and SciPy:

    sh test.sh

The scripts use synthetic channel models and deterministic seeds to compare matrix formulas, bound finite divergences, and check broadcast-rate examples. The paper gives the analytic proofs and measurement assumptions.

Build the PDF with a LaTeX distribution supplying pdfLaTeX and BibTeX:

    sh paper/build.sh

Verify the distributed files:

    sha256sum -c SHA256SUMS

MIT applies to the original test and build code. Cite the preprint using the linked citation records.
