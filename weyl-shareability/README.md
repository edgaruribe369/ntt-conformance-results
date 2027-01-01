# Symmetric Extensions and Directional Distillation in Weyl Assistance

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Symmetric-Extensions-and-Directional-Distillation-in-Weyl-Assistance.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](../papers/cite/Symmetric-Extensions-and-Directional-Distillation-in-Weyl-Assistance.bib) · [RIS citation](../papers/cite/Symmetric-Extensions-and-Directional-Distillation-in-Weyl-Assistance.ris)

The paper gives an exact Weyl criterion for symmetric extension of pure-effect receiver states when both receiver clock maps are invertible. Entangled states in that regime can extend to two copies of a receiver, with three copies ruled out. A support-intersection test covers all midpoint matrices.

In the worked one-site model at any prime p ≥ 5, midpoint slope 3 and an even parity seed give zero one-way distillation from Alice to Bob. A complete measurement by Bob achieves at least 1/2 ebit per receiver copy from Bob to Alice by one-way hashing. Two-way local filtering produces a Bell pair with probability 1/p. These are predictions for ideal states and measurements.

## Reproduce locally

Use Python 3.8 or newer with NumPy, and TeX Live with pdfLaTeX and BibTeX. Run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 tests/check_shareability.py
OPENBLAS_NUM_THREADS=1 python3 tests/check_extension_depth.py
sh paper/build.sh --check
~~~

The scripts compare the Weyl test to independent support intersections and check extension depth, Bell filter probabilities, and coherent information. They use synthetic inputs, with no measured data or network services. The PDF check compares exact bytes with matching TeX tools and fonts.

The [MIT license](LICENSE) covers the original code in the tests directory and the build script.
