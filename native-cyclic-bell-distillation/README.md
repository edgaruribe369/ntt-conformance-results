# Native Bell-Pair Distillation from Cyclic Stabilizers

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Native-Cyclic-Bell-Distillation.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

For mixed cyclic stabilizers, the preprint determines the exact yield of full-dimension Bell pairs under local same-dimension Clifford and Weyl operations, with postselection allowed. It proves a branchwise bound on every cyclic layer of the local commutator and a sharp target-overlap bound. For random erasure, it gives the yield law from the deepest height of a rectangular \(p\)-adic cokernel.

At binary half-system erasure, the probability of a full-dimension pair is asymptotic to \((35/32)2^{-4s}\) when both retained registers grow, for local dimension \(2^s\). The coefficient is \(105/128\) with a fixed one-site receiver. In a finite example, two encoded Bell pairs in ququarts have unrestricted Schmidt rank four and zero native yield under the specified operations. These are ideal-model predictions.

## Reproduce locally

Run from the project directory with Python 3.10 or later.

```sh
python3 tests/check_native_pairs.py
python3 tests/check_native_bell.py
sh paper/build.sh
sh paper/build.sh --check
```

The first script checks 517 isotropic two-ququart subgroups, 16544 local Weyl measurement updates, exact density overlaps, and the Smith-height law. It also verifies the finite probability 1/408 by enumerating primitive ququart frames. The second tests the height split against independent rectangular rank paths and verifies the binary rare-yield coefficients. Both generate data locally and use only the Python standard library.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code only.
