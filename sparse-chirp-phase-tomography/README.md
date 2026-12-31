# Sparse Phase Schedules for Binary Chirp Tomography

Edgar Uribe · 31 December 2026 · Research preprint

[Preprint PDF](paper/Sparse-Chirp-Phase-Tomography.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Reproduction tests](tests/check_schedules.py)

The phase schedule randomizes the setting of a fixed binary chirp parent and records each setting. For support up to one quarter of the dimension, the smallest Fisher eigenvalue equals half the real frame's bulk eigenvalue times one minus the largest absolute Fourier bias. For the balanced parent, exceeding half the bulk eigenvalue takes at least $d-\sqrt{d}+1$ settings, and a Lagrangian complement attains that support bound.

In dimension 16 a quadratic construction attains half the bulk eigenvalue with 10 settings, while the first strict improvement requires 13. In dimension 64 a cubic graph gives the best possible eight-setting eigenvalue. These are exact model predictions at the maximally mixed state.

## Reproduce locally

From this project directory, run:

```sh
python3 tests/check_schedules.py
sh paper/build.sh
sh paper/build.sh --check
```

The tests use Python 3.10 or later and only its standard library. They enumerate the Pauli spectrum by gate conjugation using rational arithmetic, evaluate Walsh biases in finite fields, and check the worked allocations. No external datasets are required. The PDF build uses pdfLaTeX and BibTeX. The byte comparison uses the same TeX distribution and fonts as the PDF build.

The [MIT license](LICENSE) covers the original software only.
