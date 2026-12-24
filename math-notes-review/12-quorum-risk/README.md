# How Much Failure Telemetry Does a Quorum Need?

**Edgar Uribe · Working paper 12 · 23 December 2026**

[Read the 28-page paper](main.pdf) · [LaTeX source](main.tex) · [Exact arithmetic](risk.py) · [Tests](test_risk.py)

A seven-member majority can fail more often than a three-member majority even with one percent site failure and exact pairwise independence. The paper constructs both signs of the comparison at 24 sites and derives a way to choose low-order range counters before losing the raw observations.

The model averages over uniformly chosen distinct sites or uses a fixed panel with exchangeable failures. For fixed policies, direct probability numerators can be more efficient than a general range summary. The local design minimum applies only to that restricted class. The public data experiment measures region mentions under a hypothetical stress rule. It cannot estimate cloud uptime.

## Placement and recovery approvals

Sections 12 and 13 extend the model to distinct pools. With the three pair histograms and the total histogram already available, **19 additional linear counters** recover the losses of all 67 placements of majorities of three, five and seven across three pools of eight. These are incremental costs under a particular reporting contract. Direct query counters may cost less for a new system.

A six-window example inverts the relative performance of two placements without changing any of those baseline histograms. On a separate replay of 28,800 measured network timings, the first two pool counts alone certify which placement incurs fewer hypothetical network deadline misses at four budgets. This study addresses availability under a fixed approval policy. It makes no claim about cryptographic strength or observed key operation failures.

See [the two-pass revision review](PRIOR-REVISION.md) and [independent numerical checks](observability.py).

## Offline replication

Use Python 3.10 or later in this directory. The calculations require only the standard library. No credentials or network access are needed.

```sh
python3 -B -m unittest -v test_risk
python3 -B study.py --check
python3 -B extension.py --check
python3 -B observability.py --check
```

The 18 tests include exhaustive checks on small fleets, moment inversion, support witnesses, integer histories, optimal partitions, parity, missing observations and a workload of monotone response curves. The second command regenerates six numerical tables and two figures in memory, compares them with the archived files and exits nonzero on a difference. The third checks the population-size extension. The fourth independently checks core numerical claims, the placement rank and both counterexamples, and regenerates the network comparison in memory. Omit `--check` on a data script to rewrite its generated outputs. Tectonic with its required packages cached can compile the PDF using `tectonic --only-cached main.tex`. With a fresh installation, `tectonic main.tex` can fetch its usual TeX resources.

## Why fleet size matters

Under the pair constraints, the worst seven-site loss is 350 per million when only seven sites are modeled and 214.035 per million when the voters come from an exchangeable fleet of 24. Section 3 derives a sharp first-order expansion at fixed panel size. Even with 10,000 sites the code constructs an admissible loss of 2.39 per million, roughly seven times the independent baseline. This last value is a witness, with no claim of exact maximization.

## Reproduce the decision reversal

```python
from fractions import Fraction as Q
from risk import bounds, optimize, payoff

w = tuple(payoff(24, r) for r in (3, 5, 7))
comparison = tuple(y - x for x, y in zip(w[0], w[2]))
layout = ((0, 24, 2),)
moments = ((Q(1), Q(24, 100), Q(276, 10000)),)
(lo, p), (hi, q) = bounds(comparison, layout, moments)
assert (lo, hi) == (-Q(3, 10000), Q(11, 415625))
slope, chosen = optimize(w, 8)
assert slope == Q(13, 5244)
print(chosen, "width in parts per million", float(240000*slope))
```

The comparison uses one law for both policies. The subsequent design assumes a mean of 0.24 and allows the pair moment to vary. The two numerical widths answer different questions.

## Files and conventions

| File | Purpose |
| --- | --- |
| [seattle.csv](seattle.csv) | Counts from 1,200 client-frame observations, four RTT budgets and off-diagonal zero counts |
| [placements.csv](placements.csv) | Eight exact placement comparisons with zero sensitivity and conditional endpoints |
| [independence.csv](independence.csv) | Exact individual bounds, independent baseline and endpoint laws |
| [extension.csv](extension.csv) | [94 exact population maxima and five larger-fleet witnesses](extension.py) |
| [design.csv](design.csv) | Three layout methods at 12, 24 and 36 sites, with rare slopes and unrestricted widths |
| [profiles.csv](profiles.csv) | Upper hull vertices for the seven-member workload component |
| [footprint.csv](footprint.csv) | Released aggregate input, 103 cells representing 491 impact groups |
| [counts.csv](counts.csv) | Yearly stress summaries including stratum placement and blank sensitivity |
| [empirical.csv](empirical.csv) | Retrospective bounds and attaining probability laws, including the signed comparison |
| [erasures.csv](erasures.csv) | Exact widths with a separately preserved mean |
| [costs.tex](costs.tex), [hulls.tex](hulls.tex) | Reproducible vector graphics generated by [study.py](study.py) |

A layout entry `a-b:d` means inclusive count range from a to b with local binomial moments through degree d. Sparse laws use `count:mass` pairs. The separator is a vertical bar. Fractions are exact. A rare slope is multiplied by the fleet mean when the mean is between zero and one. The free method chooses an unrestricted-mean design. The linear method disallows pair counters. No endpoint assumes a fixed integer history length.

## Network data and optional upstream verification

R. Zhu, B. Liu, D. Niu, Z. Li and H. V. Zhao, [Network Latency Estimation for Personal Devices: A Matrix Completion Approach](https://rzhu3.github.io/publications/ton16-rzhu.pdf), IEEE/ACM Transactions on Networking 25, 724–737 (2017). The [Seattle matrices](https://github.com/uofa-rzhu3/NetLatency-Data/tree/a5845579654bf3b7f191d2697c0de24ec485b8e9/Seattle) contain directed round-trip times in seconds for 99 nodes per frame. Each frame covers about 15.7 seconds. See the [source license notice](PRIOR-REVISION.md#source-notice-for-the-seattle-derived-counts).

Use Git revision `a5845579654bf3b7f191d2697c0de24ec485b8e9` and preserve the original text file bytes. Select `SeattleData_t` for t = 22 + 43j, j = 0 through 15. SHA-256 of the sixteen files concatenated in increasing numeric order is `9729e29345289657fe74353f790dfd20ab99d5f9d5d9f3f5cb04956e3eb663f0`.

```sh
python3 -B observability.py --check --upstream /path/to/NetLatency-Data/Seattle
```

In `seattle.csv`, read the last five columns as **three-character strings**. Each digit gives the count in the corresponding eight-destination block from columns 1–8, 9–16 and 17–24. The zero column counts exact zeros. The four deadline columns count values strictly over the stated number of milliseconds. Clients are rows 25–99. Indices start at one. No endpoint belongs to both roles. A frame is an alignment convention, with no assumption that probes were launched simultaneously.

In `placements.csv`, thresholds apply only to the measured network component. `zero_late=1` additionally flags all 140 zero readings as late. A and B select (3,1,1) and (1,3,1) destinations from the pools. The final two columns bound A minus B using only the joint histogram for pools one and two. All fractions use probability units. The file records exact averages over hypothetical placements within client-frames. The labels indicate list order and need not correspond to separate fault domains.

## Cloud data and optional upstream verification

The input is an aggregation of [Cloud Uptime Archive](https://github.com/atlarge-research/cloud-uptime-archive/tree/ba6cfa042e36215b412a092d4f23227de11ce918), maintained by @Large Research. Read the [coverage and grouping notes](https://github.com/atlarge-research/cloud-uptime-archive/blob/ba6cfa042e36215b412a092d4f23227de11ce918/traces/cloud_README.md). The raw table is not bundled. Its SHA-256 digest is `ae9d5512687e86a890ba9156c325e6defecd6ffdb332a3bd660fa87ffc72ef5e`.

To independently reconstruct the released aggregate, obtain the pinned [cloud_impacts.parquet](https://github.com/atlarge-research/cloud-uptime-archive/blob/ba6cfa042e36215b412a092d4f23227de11ce918/traces/cloud_impacts.parquet) and run the following in a Python environment with PyArrow installed.

```sh
python3 -B source.py /path/to/cloud_impacts.parquet
```

[source.py](source.py) checks the digest first. It groups GCP impact rows by incident identifier and the year of the earliest impact start in UTC, keeps 2023 and 2024 across severities, intersects the distinct region strings with the three named eight-site panels and records any missing regional string. Unmatched groups are retained. The observation unit is a group of impact rows. Use the archive's separate incident table to count official events. The names in a group can refer to different products, times or severities. No rankings or service availability conclusions follow from this data.

## Scope and provenance

[Anthropic Note 201](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit/README.md) motivated the question of whether an aggregate bound is attainable. The paper treats finite-fleet reliability. Section 14 covers related work in probability, approximation and histogram construction. Prior art prevents a priority claim for the underlying techniques. ChatGPT assisted with literature review, mathematical development, programming, data aggregation and writing. The paper awaits author and independent review.
