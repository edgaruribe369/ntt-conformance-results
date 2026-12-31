# Loss Calibration and Schmidt-Number Witnesses from Chirp Readouts

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Compressed-Chirp-Witness.pdf) · [BibTeX](Compressed-Chirp-Witness.bib) · [RIS](Compressed-Chirp-Witness.ris)

The active readout of a compatible chirp family compresses to mutually unbiased measurements with state-independent erasure. The paper gives the exact joint efficiency region for isometric encodings, and a Schmidt-number witness that uses clicks and correct guesses to account for source leakage in the full trusted readout.

For the modeled 12-dimensional four-basis carrier, the certified raw gap against Schmidt number eleven is 31.125 times the unrestricted ambient comparison gap. The paper gives exact finite-sample thresholds for both ideal and operator-calibrated lossy trials.

## Reproduce

Run these commands with Python 3, pdfLaTeX and BibTeX installed.

    sha256sum -c SHA256SUMS
    ./test.sh
    ./paper/build.sh

The tests check the exact ternary basis data, weighted compression, efficiency geometry, and modeled binomial thresholds. No hardware data is used. The MIT license covers original code in this folder. The manuscript and cited works retain their respective terms.
