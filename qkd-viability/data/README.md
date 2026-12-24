# Published numeric rate inputs

`chen-monthly.csv` is a transcription of factual numeric monthly average
key rates, kbps, in Teng-Yun Chen et al., *Implementation of a 46-node
quantum metropolitan area network*, npj Quantum Information 7, 134 (2021),
[DOI](https://doi.org/10.1038/s41534-021-00474-3),
[arXiv:2109.04736](https://arxiv.org/abs/2109.04736), [preprint PDF](https://arxiv.org/pdf/2109.04736).
See Tables VII and VIII on printed pages 13 and 14. These contain 31
months (December 2017–June 2020) of five and six link-rate measurements,
respectively. All 341 numeric values were compared with the two primary
preprint tables on 24 December 2026, matching exactly. The file is retained
from the related fixed-schedule relay study, commit
[42a667f93ef4890651d88b7dedbd4a5c7d353d53](https://github.com/edgaruribe369/ntt-conformance-results/blob/42a667f93ef4890651d88b7dedbd4a5c7d353d53/qkd-next/data/chen-monthly.csv),
with SHA-256 `283e50cc39b39909778b3e11b9ecc574e3d2d133dbc613630df6808d8a54055a`.

Only factual numbers with source attribution are reproduced. No source paper,
copyrighted figures or executable code is redistributed. The imported
numeric table is outside the original-code MIT license.

In this experiment the rate multiplied by ten is an integer normalized
model count, not a physical key count. The modeled route pairings do not
reconstruct the original network. The branching-window experiment assembles
twelve-stage receipt histories by choosing four-month windows in each of
three epochs, with an additional opening slot of zero receipts. It then
varies the initial stock per link relative to assumed opening demand and
computes whether storage alone can rescue each scenario set. The receipt
visibility contracts are hypothetical. No field demand, actual stock,
controller delay, receipt count, physical outage, or production performance
is inferred. Full construction formulas are in paper/main.tex and model.py.
