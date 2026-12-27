# Arithmetic Spacing in the Quantum Broadcast Hierarchy

**Edgar Uribe · Research preprint · 27 December 2026**

[PDF](paper/Broadcast-Residue-Spacing.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Broadcast-Residue-Spacing.bib) · [RIS](Broadcast-Residue-Spacing.ris) · [Reference results](test-results.txt)

The paper finds the leading separation between any two finite receiver counts under reference-free measurements, uniformly over the later count. It identifies the residue classes and short windows that enlarge the gap. It also gives the exact eventual separable optimum and its subleading correction in every dimension at least three.

Run the check suite with Python, NumPy and SciPy:

    sh test.sh

The two scripts enumerate occupation supports on small examples and compare finite optima, limiting constants, and signed crossover scores over larger windows. The numerical outputs concern modeled channels. The paper gives the analytic proofs.

Run the PDF build with a standard LaTeX installation that supplies pdfLaTeX and BibTeX:

    sh paper/build.sh

Verify the distributed files with the checksum manifest:

    sha256sum -c SHA256SUMS

MIT applies to the original test and build code. Cite the preprint using the linked citation records.
