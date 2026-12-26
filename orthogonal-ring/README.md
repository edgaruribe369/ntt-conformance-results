# Local Orthogonality Bounds Coherence Recovery on Qubit Graphs

Edgar Uribe · Research preprint · 26 December 2026

[Read the PDF](paper/Local-Orthogonality.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](Local-Orthogonality.bib)

A logical qubit is distributed across qubits. One pair survives and its identity is known to the decoder. The paper studies how much of one off-diagonal amplitude survives when the decoder must return the reference codeword exactly.

For a reference that superposes two product strings, suppose the strings are orthogonal at one site. If no triangle of possible surviving pairs passes through that site, the best product reference does at least as well for every distribution over the pairs. The theorem allows arbitrary local overlaps away from the marked site and arbitrary signals. The converse holds in the sense that any graph with a triangle through the marked site admits some positive loss probabilities and some reference that exceed the product bound.

## Worked examples

| Setting | Result |
|---|---|
| Uniform three-edge triangle | An exact decoder achieves about 0.82054, above the product value 0.81650. The exact gain is verified symbolically. |
| Five-cycle with unequal pair probabilities | The product optimum is approximately 0.68903943. One zero local overlap is sufficient for the upper bound at this loss distribution. |
| Five-cycle with overlaps `(1/1250, 3/5, 4/5, 5/13, 12/13)` | An explicit perturbation bound certifies a score strictly below the uniform product value. |
| Balanced orthogonal branches on five sites | A decoder using unequal moduli attains 0.62925287 to eight decimal places. The uniform winding construction gives 0.62466895. The proved upper bracket is 0.63106557496. |

The paper also gives a local stability calculation for uniform winding on odd rings. With unequal branch weights it can be a strict local maximum even when the path construction does better. At balance a fourth-order perturbation improves it. The general unrestricted five-qubit optimum remains open.

## Reproduce

Tested with Python 3.12, NumPy 2.3.5, and SymPy 1.14.0. From this folder run the following.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

- [graphs.py](graphs.py) exercises weighted projections on six graphs. It checks a support-space and an exact physical triangle witness.
- [gap.py](gap.py) checks the positive-overlap certificate with rational arithmetic and the quantitative odd-ring bound with 120 direct tensor cases. It also checks the nonuniform five-cycle example.
- [orthogonal.py](orthogonal.py) checks the scalar reduction, explicit decoders, local stability, and boundary cases.

The tensor inputs are seeded simulations. The triangle witness and the positive-overlap comparison have exact arithmetic checks. To rebuild the paper, run `sh paper/build.sh` with pdfLaTeX, BibTeX, and the packages in [main.tex](paper/main.tex), including pict2e. Verify the distributed checksums before rebuilding because TeX writes creation times in the PDF.

The [MIT license](LICENSE) applies to the original software only. The manuscript and its figure are excluded.

