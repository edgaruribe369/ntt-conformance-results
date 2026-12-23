# How Many Deliveries Were on Time?

Edgar Uribe · Working paper · 23 December 2026

[Paper](Shared-Clock.pdf) · [LaTeX source and references](paper/main.tex) · [Results](results.json) · [Citation](../papers/cite/Shared-Clock.bib)

With a common uncertain correction, the number of records that must be inside a timing window can exceed the number identifiable in advance. In a replay of 6,298 matched optical observations, the 20 ps half-window and 20 ps correction radius give 23 individually certain agreements, at least 702 with one fixed shared correction, and at least 203 with one correction per hour. The example sets independent jitter to zero.

The calculation uses centered branch differences from OPNT.h5, expressed in half-picosecond ticks. It bounds timing agreements under a declared clock model. The archive has no corresponding per-delivery service outcomes. The shared correction, jitter bounds and deadlines are assumptions. The result cannot certify a named transaction or a cryptographic guarantee.

## Run the checks

An enumerator compares both extrema against 2,343 exhaustive small instances and 750 seeded cases. The measured replay checks the returned witness histories. The tests use the Python standard library. The measurement replay additionally needs h5py and NumPy. The recorded environment used Python 3.12.16.

```sh
python3 -B test_clock.py
python3 -m pip install h5py==3.16.0 numpy==2.3.5
python3 -B replay.py metro.zip --download > reproduced.json
cmp reproduced.json results.json
```

If you have the archive already, replace `metro.zip` with its path and omit `--download`. The optional download retrieves only the public data file if missing. The loader verifies its size and SHA-256 before reading. Build the paper with a TeX Live installation including Latin Modern and the AMS packages.

```sh
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

## Source and terms

A. Stolk et al., [4TU.ResearchData, version 1](https://doi.org/10.4121/983e4771-1d12-457f-a98e-fab3a2959288.v1), 2024. See the [experimental article](https://doi.org/10.1126/sciadv.adp6442). The source data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Derived tables apply the transformations and modeled assumptions described above and in the paper. The original archive is not bundled.

The [MIT license](LICENSE) applies only to original Python code. The paper and third-party material remain separate.
