# Exact Compatibility of Clifford Measurements with Unequal Erasures

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Clifford-Flag-Compatibility.pdf) · [BibTeX](Clifford-Flag-Compatibility.bib) · [RIS](Clifford-Flag-Compatibility.ris)

An exact criterion describes anticommuting quantum measurements with setting-dependent activity and recorded erasures. Three settings admit a closed support formula for every combination of activities and weights. A rational four-setting example forces a mixture of a singleton and its complementary triple.

The sign readout can be compressed using pairwise-independent finite-field characters. At the fully active boundary, every parent must induce pairwise-independent signs. A Paley matrix attains the exact minimum of twelve readouts for eight through eleven anticommuting settings. The paper gives model-based finite-sample witnesses for effects with arbitrary observed imperfections and trusted reference preparations.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use Python 3.10 or later and its standard library. They check exact parent marginals and Pauli anticommutation, compare the triple support formula against finite mask-polytope enumerations, and verify the rational unequal-rate certificate and compressed sign arrays. The PDF uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
