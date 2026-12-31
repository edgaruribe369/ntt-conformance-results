# Exact Low-Dimensional Simulation of Erasure-Flagged Mutually Unbiased Measurements

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Flagged-MUB-Simulation.pdf) · [BibTeX](Flagged-MUB-Simulation.bib) · [RIS](Flagged-MUB-Simulation.ris)

The preprint gives exact efficiency thresholds for simulating finite mutually unbiased readouts with a one- or two-dimensional quantum register and a classical flag. For signed ternary triple phases it also gives the exact three-dimensional threshold. The instrument selects outcome triples by their Bargmann phase before receiving the measurement setting.

For the four-setting twelve-dimensional ternary readout at efficiency \(83/324\), the exact simulation memory is three. The rank-three threshold is approximately \(0.2635144\).

## Reproduce

Run these commands with Python 3, pdfLaTeX and BibTeX.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The standard-library tests reproduce the published phase tables, check each phase-selected tuple set and its first three operator moments in Eisenstein arithmetic, and enclose the threshold using rational bounds. The results are modeled. The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
