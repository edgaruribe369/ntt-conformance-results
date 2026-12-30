# Stable Spectral Witnesses for Quantum Broadcast Compatibility

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Principal-Minor-Witness-Stability.pdf) · [BibTeX](Principal-Minor-Witness-Stability.bib) · [RIS](Principal-Minor-Witness-Stability.ris)

The paper gives a sharp square-root bound for the distance between a unit-modulus Hermitian witness with nearly equal low-order principal minors and an exact model. The error bound for the corresponding quantum broadcast score stays bounded as the receiver count grows. The proof credits the exact classification to Huang and Oeding.

For the exceptional four-level conference matrix, three occupation profiles suffice for every receiver count and are already needed at five receivers. A worked example holds return and all coherence magnitudes fixed while changing the exact broadcast depth from three to two. A 13-setting difference-set average and binary coherence measurement give a test with explicit sampling guarantees. The worked values and detection probability are predictions of the stated model.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use Python 3 and its standard library. They exercise exact and perturbed normalized tournaments, exact Sylvester bounds at finite occupations, receiver-depth certificates, the conference symmetry, and the difference set and measurement calculation. The case enumeration uses generated matrices and exact rational arithmetic where applicable. The build uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
