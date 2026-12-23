# Key Expiry Without Guesswork

Edgar Uribe · Working paper · 23 December 2026

[Paper and full proofs](Key-Expiry.pdf) · [Self-contained LaTeX and references](paper/main.tex) · [Code](expiry.py) · [Test results](results.json)

## How much storage and how much freshness?

A service with interchangeable units, oldest-first use, youngest-first retention and a full initial store has two independent minima. One tells you how many units must survive between requests. The other tells you how old the oldest necessary unit must be at service. A linear scan obtains both and identifies a limiting date.

At modeled demand 0.95 the T12 replay requires 207.48 normalized rate-seconds and a 470-second lifetime when the earlier rate is held across each gap. Holding the later rate reduces the capacity to 176.55 while raising the age threshold to 610 seconds. Any conflict with the approved expiry policy calls for a new service plan within that policy.

Across 45,920 exhaustive and 3,000 seeded histories the threshold formula matched explicit state enumeration and batch-queue replay. A second test checks 32 rate, load and opening-age profiles, including the next smaller capacity and lifetime. The model presumes synchronized replacement and direct use of same-time receipts.

## Reproduce

Use Python 3.12 and the standard library. The first command needs no data or network. For the full replay put the original data_COW.txt and data_T12.txt in an inputs directory. Preserve the original line endings. The [rate parser](rates.py) verifies SHA-256 digests.

~~~sh
set -eo pipefail
python3 -B expiry.py
python3 -B expiry.py inputs | cmp - results.json
~~~

Run pdflatex twice on main.tex inside paper/ to build the manuscript.

## Source and reuse

The [railway study](https://doi.org/10.1007/s11128-026-05215-z) reports rates. [Jiří Weiss’s archived measurements](https://doi.org/10.5281/zenodo.15873852) are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The replay integrates irregular samples, attaches modeled service rules and reports derived quantities. Counts use billionths of a normalized rate-second. These are computational units. The records do not identify physical key counts, customer demand or actual outcomes for the modeled service. No secrets or raw traces are bundled. [MIT](LICENSE) applies to the original software. Cite the manuscript separately.
