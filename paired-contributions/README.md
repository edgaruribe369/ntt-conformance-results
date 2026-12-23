# Matching Two Contributions Before a Deadline

Edgar Uribe · Working paper · 23 December 2026

[Paper and full proofs](Paired-Contributions.pdf) · [Self-contained LaTeX and references](paper/main.tex) · [Code](pair.py) · [Test results](results.json)

## How much can two timed streams jointly serve?

The solver assigns distinct units from two supply lists to exact service times. Every assignment must survive independent bounded clock errors. Ordered batches and common age and separation limits allow a linear scan.

The experiment pairs two normalized QKD rate records as hypothetical credits. At a maximum age of 1,800 seconds and per-source error of five seconds, full volume requires separation of at least 150 seconds under earlier-held rates and 230 under later-held rates. The two measured series do not establish independent entropy, a common physical scale or a deployed two-source service.

A separate assignment oracle explores every permissible pair, including skipping requests. It agrees on 18,000 exhaustive and 3,000 seeded cases. Field tests include 72 parameter combinations, six exact thresholds with predecessor checks and controls shifting one supply clock by a second. Multiplicities refer to divisible batch volume.

## Reproduce

Use Python 3.12 and the standard library. The first command needs no data or network. For the full replay put the original data_COW.txt and data_T12.txt in an inputs directory. Preserve the original line endings. The [rate parser](rates.py) verifies SHA-256 digests.

~~~sh
set -eo pipefail
python3 -B pair.py
python3 -B pair.py inputs | cmp - results.json
~~~

Run pdflatex twice on main.tex inside paper/ to build the manuscript.

## Source and reuse

The [railway study](https://doi.org/10.1007/s11128-026-05215-z) reports rates. [Jiří Weiss’s archived measurements](https://doi.org/10.5281/zenodo.15873852) are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The replay integrates irregular samples, attaches modeled service rules and reports derived quantities. Counts use billionths of a normalized rate-second. These are computational units. The records do not identify physical key counts, customer demand or actual outcomes for the modeled service. No secrets or raw traces are bundled. [MIT](LICENSE) applies to the original software. Cite the manuscript separately.
