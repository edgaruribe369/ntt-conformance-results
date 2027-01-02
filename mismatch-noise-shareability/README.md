# Exact Mismatch-Noise Thresholds for Quantum Shareability

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Exact-Mismatch-Noise-Thresholds-for-Quantum-Shareability.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Exact-Mismatch-Noise-Thresholds-for-Quantum-Shareability.bib) · [RIS citation](../papers/cite/Exact-Mismatch-Noise-Thresholds-for-Quantum-Shareability.ris)

This paper gives an exact threshold on the probability of unequal local basis outcomes for a symmetric extension with a pure equal-outcome block. The threshold is an integer allocation in the Schmidt weights. The occupation criterion applies to mixed equal-outcome blocks and recovers the exact ordinary extension intervals of the two-qutrit Horodecki family previously proved by Yohtaro Soga in [Physics Commons result PCR-1046](https://openrsi.foundation/openrsi-physics/tasks/frontier-ppt2-antidegradable/). The established PPT-entangled example at parameter 4 extends to four copies on either side and fails at five. A modeled directional qutrit example extends to three copies of Bob and one copy of Alice.

The 1 January 2027 revision adds attribution for the Horodecki-family application. The threshold and proof are unchanged.

## Reproduce locally

Run from this directory with Python, NumPy, SciPy, pdfLaTeX, and BibTeX.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_mismatch_thresholds.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_extension_cones.py
sh paper/build.sh --check
~~~

The first test uses exact rational enumeration, occupation linear programs, and a direct partial trace. The second independently builds the full extension operator and the occupation dual blocks and compares numerical threshold brackets in 23 synthetic cases. The inputs are generated locally. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and the build script.
