# Broadcast Compatibility Without Entangled Probes

**Edgar Uribe · Research preprint · 27 December 2026**

[PDF](paper/Broadcast-Local-Distance.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Broadcast-Local-Distance.bib) · [RIS](Broadcast-Local-Distance.ris) · [Reference results](test-results.txt)

The paper gives an exact finite set of preparation and measurement settings for distinguishing axisymmetric quantum channels without retaining an entangled reference. It derives sharp comparison factors against separable and unrestricted measurements and exact distances to the entanglement-breaking region. A four-level example needs a three-coordinate superposition to reach the optimal contrast within the finite measurement library.

## Reproduce locally

Run `sh test.sh` with Python, NumPy and SciPy. The tests use deterministic seeds and analyze modeled channels using independent eigenvalue and linear-program computations.

Run `sh paper/build.sh` with a standard LaTeX installation that supplies pdfLaTeX and BibTeX. Run `sha256sum -c SHA256SUMS` to check the distributed files. The MIT license applies to the original test and build code. Cite the preprint using the linked citation records.
