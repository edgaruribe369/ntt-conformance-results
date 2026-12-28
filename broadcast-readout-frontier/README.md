# The Single-Copy Fisher Frontier of Noisy Reference Frames

Edgar Uribe · Research preprint · 27 December 2026

[Read the paper](paper/Broadcast-Readout-Frontier.pdf) · [BibTeX](Broadcast-Readout-Frontier.bib) · [RIS](Broadcast-Readout-Frontier.ris)

A single measurement of a quantum system and its noisy reference can lose population or coherence information. For an axisymmetric channel at complete depolarization and a flat constant-diagonal probe, the paper computes the full diagonal Fisher tradeoff and constructs an attaining readout. It gives sharp frame extrema, a rank-two construction for odd system dimensions, and a greatest-common-divisor formula at the equal-coefficient endpoint.

Run the numerical checks with Python 3 and NumPy using `sh test.sh`. The scripts build density-matrix tangents, construct projective readouts, and test the arithmetic and frame examples. The recorded values are model calculations. To rebuild the preprint, use `sh paper/build.sh` with Python 3, NumPy, Matplotlib, pdfLaTeX, and BibTeX. The script regenerates the figure. From this folder, run `sha256sum -c SHA256SUMS` to check the distributed files.

The MIT license applies to original code. See the paper for references and prior work.
