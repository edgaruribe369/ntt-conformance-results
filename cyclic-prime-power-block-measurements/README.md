# Measurement Records and Survivor Types over Cyclic Prime Powers

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Cyclic-Prime-Power-Block-Measurements.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The preprint gives the joint law of the survivor stabilizer type and the support of a block measurement on a uniform free cyclic prime-power stabilizer. It derives a closed law for the measured subgroup, sharp support constraints, and a depth limit determined by a marked symmetric paired cokernel. Collision probabilities in fixed commuting measurements identify the survivor type.

At local dimension 16, two three-qudit preparations have the same measured subgroup type \((3,1)\) and 16 supported records. They leave survivors of depth one and two. The depth-two collision test gives probabilities \(1/2\) and \(1\) in the ideal model.

## Reproduce locally

Run from the project directory with Python 3.10 or later.

```sh
python3 tests/check_torsion.py
python3 tests/check_record_shapes.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests enumerate 9840 full two-site lifts and 1493 block chart cases, check the complete three-octit record law by a separate enumeration of 37 measured subgroups, and test sharp support feasibility, the depth-coupling boundary, and the dimension-16 distinction. They generate all data locally and use only the Python standard library.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) covers original code only.
