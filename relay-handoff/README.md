# When Can a Key Relay Change Routes?

**[Second edition PDF](extension/Relay-Handoff-v2.pdf)** · [New proofs, data and tests](extension/) · [Version 2 citation](../papers/cite/Relay-Handoff-v2.bib)

A modeled railway key store supports every three handoffs under a three-hour rest rule yet fails on a fourth. A linear scan finds the required storage across repeated transitions.

## First edition

Edgar Uribe · Working paper · 23 December 2026

[Paper and full proofs](Relay-Handoff.pdf) · [Self-contained LaTeX and references](paper/main.tex) · [Code](handoff.py) · [Test results](results.json)

## When will an overlapping transition fit?

For every possible start of a single transition, the algorithm returns the latest safe end. It also computes the minimum capacity for a required duration. Both tables require linear work per resource. They protect the entire finite history, including requests after the switch.

The field replay treats one measured series at a time as a common store. Modeled ordinary demand is 0.95, doubled during overlap. For at least ten minutes with earlier-held rates, ordinary minimum storage permits 16,378 of 16,549 possible starts on COW and none of 11,046 on T12. This comparison does not assume an observed shared path or actual switchover.

The test compares every switch pair with a direct simulation on 29,524 exhaustive cases and 3,000 seeded networks. Another 904 selected boundary cases are checked directly. Only preauthorized routes qualify. Ordinary shared charges must be identical on either route and extra charges nonnegative.

## Reproduce

Use Python 3.12 and the standard library. The first command needs no data or network. For the full replay put the original data_COW.txt and data_T12.txt in an inputs directory. Preserve the original line endings. The [rate parser](rates.py) verifies SHA-256 digests.

~~~sh
set -eo pipefail
python3 -B handoff.py
python3 -B handoff.py inputs | cmp - results.json
~~~

Run pdflatex twice on main.tex inside paper/ to build the manuscript.

## Source and reuse

The [railway study](https://doi.org/10.1007/s11128-026-05215-z) reports rates. [Jiří Weiss’s archived measurements](https://doi.org/10.5281/zenodo.15873852) are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The replay integrates irregular samples, attaches modeled service rules and reports derived quantities. Counts use billionths of a normalized rate-second. These are computational units. The records do not identify physical key counts, customer demand or actual outcomes for the modeled service. No secrets or raw traces are bundled. [MIT](LICENSE) applies to the original software. Cite the manuscript separately.
