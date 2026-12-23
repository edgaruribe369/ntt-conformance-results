# Room for a Maintenance Pause

Edgar Uribe · Working paper · 23 December 2026

[Paper](Maintenance-Pauses.pdf) · [LaTeX and references](paper/main.tex) · [Results](results.json) · [Algorithm](guards.py) · [Tests](test.py)

The model asks whether a single hypothetical operation could fit between historical client requests despite uncertainty in when it starts. For a 500 μs task and a one-second start deadline, increasing the modeled guard from ±70 to ±71 μs changes release-time coverage from 77.42% to 12.91% in the sweep. The recorded timeline has 5,045 gaps of exactly 640 μs.

The paper derives a tolerance curve and the minimum set of appointments preserving each tick’s available choices up to a specified cap. Client-side gaps can contain work hidden from the timing log. Neither physical availability nor one-microsecond device accuracy follows from these records.

## Reproduce

Use Python 3.12 and the standard library. The first command tests generated cases without network access. The second retrieves the original 75.7 MB public archive if missing, verifies SHA-256 before use and compares the complete JSON with the checked result. For offline use supply the path of an existing archive and omit --download.

```sh
python3 -B test.py
python3 -B guards.py link.zip --download > replay.json
cmp results.json replay.json
```

The checker enumerates 29,700 release and offset cases, 10,581 interval-selection problems and 1,188 inverse tolerance cases.

From the paper directory run pdflatex twice on main.tex. Tables, diagrams and citations are in the source.

## Data and attribution

The source is the [Pompili, Delle Donne et al. dataset, version 1](https://doi.org/10.4121/16912522.v1) and [related article](https://doi.org/10.1038/s41534-022-00631-2). The deposit is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We transform successive OK and creation events into candidate gaps and compute counterfactual release-time coverage in the sweep and tomography records. The client timestamps are integer microseconds on the laboratory clock. [Source verification](readout.py) pins the original ZIP bytes.

The [MIT license](LICENSE) covers original software only. Cite the manuscript as Edgar Uribe, *Room for a Maintenance Pause*, working paper, 2026. This is a retrospective analysis of the 30 September 2021 experiments. It does not establish a commercial performance or security guarantee.
