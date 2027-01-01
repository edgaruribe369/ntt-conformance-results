# Stabilizer Conversion without Communication

Edgar Uribe · 1 January 2027 · Research preprint

[Preprint PDF](paper/Stabilizer-Conversion-Without-Communication.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The preprint derives the Bell rank and shared classical register size of a mixed cyclic stabilizer directly from its labels. Under product local channels, with perfectly matching local heralds and no supplied shared randomness, it gives the exact success probability and deterministic conversion divisibility criteria. It also gives exact deterministic fidelity by integer block allocation and the tensor-copy fidelity exponent.

In one ququart example, two states have equal logarithmic negativity. The state with a shared classical bit can be converted locally to the one without it. The reverse has exact success probability zero and maximum squared fidelity \(1/2\). A Bell-rank change from four to three has exact success \(3/4\) and deterministic fidelity \(5/6\). These are ideal-model predictions.

## Reproduce locally

From the project directory, run with Python 3.10 or later.

```sh
python3 tests/check_local_conversion.py
python3 tests/check_fidelity.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests enumerate exact conclusive allocations, check the fidelity block construction and exponent bounds, and compute ququart Weyl projectors and matched-copy moments in exact arithmetic. They generate their own data and use only the Python standard library.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code only.
