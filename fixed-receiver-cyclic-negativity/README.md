# Negativity with a Fixed Receiver in Cyclic Stabilizers

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Fixed-Receiver-Cyclic-Negativity.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [Reproduction tests](tests)

For free cyclic stabilizers, the preprint gives the odd-surplus logarithmic negativity law when a retained receiver stays at fixed width. It proves independence of the Pfaffian loss and the content of a primitive radical direction. At and above half-system erasure, a fixed receiver reduces the leading probability of nonzero negativity by an explicit factor. The finite-width error is controlled on the scale of the rare event.

For binary cyclic qudits with a two-site receiver and a retained surplus of three, the logarithmic negativity exceeds its nominal value with limiting probability \(256/6477\). With a one-site receiver exactly at half-system erasure, the nonzero-negativity probability is asymptotic to \((21/124)2^{-s}\) for local dimension \(2^s\). These are ideal-model predictions.

## Reproduce locally

From the project directory, run with Python 3.10 or later.

```sh
python3 tests/check_fixed_receiver.py
python3 tests/check_receiver_constants.py
sh paper/build.sh
sh paper/build.sh --check
```

The first script checks exact loss and content counts, weighted Smith elimination, and rational enclosures of the two probabilities. The second independently checks residue and lift counts, weighted minors for a one-site receiver, and truncated critical width sums with probability bounds. All data are generated locally using only the Python standard library.

The PDF uses pdfLaTeX and BibTeX. Byte comparison assumes the same TeX distribution and fonts. The [MIT license](LICENSE) applies to original code only.
