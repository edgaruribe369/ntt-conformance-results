# What Arrived Before the Deadline?

Edgar Uribe · Working paper · 23 December 2026

[Paper](Timely-Fidelity.pdf) · [LaTeX and references](paper/main.tex) · [Results](results.json) · [Algorithm](parity.py) · [Tests](test.py)

The seven-class sweep contains 5,077 raw target-parity matches on requests completed in at most 100 ms. Independent signed-setting counts without their time association permit 4,244 through 6,308. The paper proves the sharp bounds and constructs a minimum-size list of additional rank counts for a per-cohort tolerance.

A raw parity match is a binary score for one measurement setting. It does not certify a state or assign an individual fidelity. We include every scheduled row, flag the interpretation risk of conditional fractions and make no privacy claim about the checkpoint locations.

## Reproduce

Use Python 3.12 and the standard library. The first command tests generated cases without network access. The second retrieves the original 75.7 MB public archive if missing, verifies SHA-256 before use and compares the complete JSON with the checked result. For offline use supply the path of an existing archive and omit --download.

```sh
python3 -B test.py
python3 -B parity.py link.zip --download > replay.json
cmp results.json replay.json
```

The suite checks 384 count and prefix combinations. It tests all 174,762 partitions of binary words through length nine against a direct enumeration of feasible match counts, covering 4,778 checkpoint problems.

From the paper directory run pdflatex twice on main.tex. Tables, diagrams and citations are in the source.

## Data and attribution

The source is the [Pompili, Delle Donne et al. dataset, version 1](https://doi.org/10.4121/16912522.v1) and [related article](https://doi.org/10.1038/s41534-022-00631-2). The deposit is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We join client and server outcomes to the fidelity sweep by run, repetition, requested class and signed basis. Scores retain raw device values without measurement-error or charge-state correction. The client timestamps are integer microseconds on the laboratory clock. [Source verification](readout.py) pins the original ZIP bytes.

The [MIT license](LICENSE) covers original software only. Cite the manuscript as Edgar Uribe, *What Arrived Before the Deadline?*, working paper, 2026. This is a retrospective analysis of the 30 September 2021 experiments. It does not establish a commercial performance or security guarantee.
