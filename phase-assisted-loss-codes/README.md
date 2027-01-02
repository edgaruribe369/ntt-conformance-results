# Phase-Assisted Two-Loss Bosonic Codes

Edgar Uribe · 2 January 2027 · Research preprint

[PDF](paper/Phase-Assisted-Two-Loss-Bosonic-Codes.pdf) · [LaTeX source and proofs](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](../papers/cite/Phase-Assisted-Two-Loss-Bosonic-Codes.bib) · [RIS](../papers/cite/Phase-Assisted-Two-Loss-Bosonic-Codes.ris)

The paper classifies phase cancellation for fixed-total-photon, two-mode loss codes with at most two occupations per logical basis word. It gives sharp photon minima through dimension four and the leading optimal two-loss infidelity under phase mismatch.

## Reproduce locally

Use Python 3.8 or newer with its standard library, plus pdfLaTeX and BibTeX.

~~~sh
python3 tests/test_phase_assisted_loss.py -v
sh paper/build.sh --check
~~~

The four tests check exact error products, finite support enumeration, the phase-dependent overlap, and the binary recovery measurement. The tests generate all model data locally. The PDF check compares exact bytes with matching TeX tools and fonts.

MIT applies to the original code identified in [LICENSE](LICENSE).
