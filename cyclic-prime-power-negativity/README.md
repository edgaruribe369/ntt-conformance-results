# Negativity after Erasure in Cyclic Prime-Power Stabilizers

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Cyclic-Prime-Power-Negativity.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

The preprint gives the critical-window law of logarithmic negativity after tracing out a register of a uniform free cyclic stabilizer. The law uses an alternating matrix weighted by the cyclic lengths of a rectangular p-adic cokernel. Its finite-width error is uniform in local dimension, and its large-depth rare-event coefficient is explicit.

In the balanced binary width limit, nonzero logarithmic negativity has probability asymptotic to \((7/32)2^{-s}\) for local dimension \(2^s\). Conditional on nonzero negativity, the limiting survival probabilities have geometric ratio \(1/8\). In a finite ququart example with residual lengths \((2,1)\), exact frame enumeration gives one bit of logarithmic negativity with probability \(2/5\). These are ideal-model predictions.

## Reproduce locally

From the project directory, run with Python 3.10 or later.

```sh
python3 tests/check_negativity.py
python3 tests/check_negativity_depth.py
python3 tests/check_mark_tail.py
python3 tests/check_depth_tail.py
sh paper/build.sh
sh paper/build.sh --check
```

The scripts test exact partial-transpose matrices, primitive frame counts, the depth-two weighted rank sampler, and marked-order and high-depth constants with controlled probability truncation. They generate all data locally and use only the Python standard library.

The PDF build uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code only.
