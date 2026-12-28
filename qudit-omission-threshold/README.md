# The Omission Threshold for Full Qudit Tomography

Edgar Uribe, 28 December 2026. Research preprint.

[Paper PDF](paper/Qudit-Omission-Threshold.pdf) · [LaTeX source](paper/main.tex) · [BibTeX](Qudit-Omission-Threshold.bib) · [RIS](Qudit-Omission-Threshold.ris)

In full collective tomography at the maximally mixed `d`-level state, any omission of at most `d-2` score directions allows a finite total Fisher deficit at the scored optimum. At `d-1` omissions the best omitted deficit grows logarithmically as scored slack tends to zero, for every omitted subspace and positive scored weight. The paper proves both bounds and gives an exact qutrit inverse moment and a two-level rotation example.

- Run **sh test.sh --examples** with Python 3 and NumPy 2.0 or later to check the weighted compression and reproduce the modeled values in [test-results.txt](test-results.txt).
- Run **sh paper/build.sh** with LaTeX and BibTeX.
- Run **sha256sum -c SHA256SUMS** to verify the published files.

MIT applies to the original code.
