# Complex Coherence in Qutrit Broadcast Compatibility

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Cyclic-Qutrit-Coherence.pdf) · [BibTeX](Cyclic-Qutrit-Coherence.bib) · [RIS](Cyclic-Qutrit-Coherence.ris)

The paper gives the exact fixed-return complex coherence region for cyclic qutrit channels that admit \(k\) identical outputs. Every directional bound uses three matrices of order three, independent of \(k\). A general ordered-phase witness in dimension \(d\) needs at most \(d\) occupation profiles, and all \(d\) can be necessary at large receiver counts.

At return \(3/4\) and coherence magnitude \(3/8\), rotating the coherence by \(\pi/6\) changes the exact broadcast depth from four to two. A seven-setting phase average derived from a difference set modulo seven gives a basis-and-Fourier measurement witness with a sampling bound. The examples are exact channel-model calculations.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use Python 3 and its standard library. They compare profile elimination with full enumeration over bounded ranges, check the exact example certificates and test the finite twirl and readout. The build uses pdfLaTeX and BibTeX. The source fixes a default build timestamp, and the published PDF was checked by rebuilding with the same toolchain. The checksum list covers the project files, including the compiled preprint.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
