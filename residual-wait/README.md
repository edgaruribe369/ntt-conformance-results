# Which Wait Does a Customer See?

Edgar Uribe · Working paper · 23 December 2026

[Paper](Residual-Wait.pdf) · [LaTeX and references](paper/main.tex) · [Results](results.json) · [Algorithm](probes.py) · [Tests](test.py)

A uniformly timed observer could see more than one second of incumbent work remaining on 19.89% of the sweep timeline, although only 106 of 10,500 requests ran longer than a second. With a fixed population of 300 passive probes, one probe per 2.5 seconds permits at most 195 such observations. Four in any ten seconds permits all 300.

The paper proves an exact interval of hit counts under a fixed-total extension condition. Repeated timestamps are permitted, and probes do not change the historical timeline. The solver rejects totals above the stated sufficient condition.

## Reproduce

Use Python 3.12 and the standard library. The first command tests generated cases without network access. The second retrieves the original 75.7 MB public archive if missing, verifies SHA-256 before use and compares the complete JSON with the checked result. For offline use supply the path of an existing archive and omit --download.

```sh
python3 -B test.py
python3 -B probes.py link.zip --download > replay.json
cmp results.json replay.json
```

The exhaustive checker covers 48,156 timeline, marking and parameter combinations and compares every attainable count with the complete integer interval.

From the paper directory run pdflatex twice on main.tex. Tables, diagrams and citations are in the source.

## Data and attribution

The source is the [Pompili, Delle Donne et al. dataset, version 1](https://doi.org/10.4121/16912522.v1) and [related article](https://doi.org/10.1038/s41534-022-00631-2). The deposit is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We convert creation and OK boundaries into remaining-work intervals for the two client request files and solve counterfactual probe placement offline. The client timestamps are integer microseconds on the laboratory clock. [Source verification](readout.py) pins the original ZIP bytes.

The [MIT license](LICENSE) covers original software only. Cite the manuscript as Edgar Uribe, *Which Wait Does a Customer See?*, working paper, 2026. This is a retrospective analysis of the 30 September 2021 experiments. It does not establish a commercial performance or security guarantee.
