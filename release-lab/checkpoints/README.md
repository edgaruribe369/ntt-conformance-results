# Which paired counts must a release team keep?

Edgar Uribe · 22 December 2026

The question is whether a release displaced an example that previously passed. Separate histograms tell us how many examples pass each method. A short list of additional counts can identify how many switch in each direction at every common threshold.

Given both marginal histograms, this tool finds the **unique least set of exact diagonal counts** sufficient to recover those transitions. The scope is narrow. Each disclosure is one count at one known level. Reconstruction may use feasibility constraints and the disclosed equalities only. The choice of positions cannot itself encode information about hidden values. This does not minimize file size, guarantee privacy, recover example identities, or answer questions involving two different thresholds.

## Reproduce

Use Python 3.10 or later from this folder. The scripts use the standard library and the sibling paired demonstration. The commands use no network.

~~~sh
python3 -B checkpoints.py
python3 -B test_checkpoints.py
~~~

The first command prints the contents of [results.json](results.json). It checks every selected set against a separate shortest-path solver and reconstructs the full diagonal using only marginal counts and checkpoints. Each JSON checkpoint gives an occupied agreement score in ppm followed by the inclusive joint cumulative count. Use separate grids for separate adapters or text lengths.

For custom data, give the two vectors of counts at the same ascending union of occupied scores to the API. The empty prefix has index 0. The last cumulative count equals the sample size. The following example uses three score levels.

~~~python
from checkpoints import Grid
g = Grid([1, 1, 2], [1, 1, 2])
c = [0, 0, 0, 4]
indices = g.anchors(c)
assert indices == [2]
assert g.reconstruct([(j, c[j]) for j in indices]) == c
~~~

Each internal count can vary under the margins alone. Once the second count is known to be zero, the first must also be zero by monotonicity.

## What the 23 comparisons show

| Cohort | Adapter–text occurrences | Internal levels | Ambiguous from margins | Required |
| --- | ---: | ---: | ---: | ---: |
| 18 small-model pairs | 1,728 | 66 | 46 | 44 |
| Five Qwen4 pairs | 260 | 69 | 65 | 57 |
| Combined | 1,988 | 135 | 111 | 101 |

The two endpoints are free. Marginal information alone fixes 24 of the remaining 135 values. The exact schedule omits another 10 of the 111 individually ambiguous values, a 9.0% reduction against that baseline. Storing the selected positions can cost more bytes than a dense vector. The full histogram of paired scores can answer questions beyond this shared-cutoff task.

| Adapter owner | Internal | Ambiguous | Required |
| --- | ---: | ---: | ---: |
| ArmedHipster | 7 | 5 | 4 |
| Hooshaai | 1 | 0 | 0 |
| NeelContractor | 3 | 2 | 2 |
| Santhosh-14146 | 4 | 3 | 3 |
| abdoul-A | 4 | 3 | 3 |
| bimal2004 | 2 | 1 | 1 |
| ebisen1444 | 3 | 2 | 2 |
| kaiser0004 | 3 | 2 | 2 |
| khadija123it | 3 | 3 | 2 |
| makireddyvighnesh | 3 | 2 | 2 |
| mariklolik228 | 6 | 2 | 2 |
| mario-rc | 3 | 3 | 3 |
| mikan-research | 4 | 3 | 3 |
| tenediosI | 3 | 3 | 3 |
| tharunrega | 3 | 3 | 3 |
| usama10 | 5 | 2 | 2 |
| uygarkurt | 4 | 2 | 2 |
| vika11222 | 5 | 5 | 5 |
| AtomicChat | 1 | 1 | 1 |
| harness-hub | 17 | 16 | 14 |
| yanauto | 21 | 20 | 17 |
| habnix | 14 | 13 | 12 |
| dymoo | 16 | 15 | 13 |

## Proof and verification

[Proof](proof.md) gives an explicit integer matching, exact endpoint-based reconstruction, a shortest-path comparison and a linear-time selection rule. The exhaustive test covers all ordered pairs of marginal count vectors with 1–5 records on 1–4 jointly occupied levels. Fixing the left order loses no possibilities because each possible right order is tested. The test examined 2,794 marginal pairs, 49,077 distinct right arrangements across those pairs, 8,338 distinct feasible diagonals within the pairs and 61,135 checkpoint subsets. It verified existence by permutation, checked the matching witness, and tested uniqueness and reconstruction against every subset.

## Data and scope

This is an unsigned post-hoc analysis of [paired/profiles.json](../paired/profiles.json), derived from [Fair Merge](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e/exam) by Edgar Uribe. The analysis converts ordinary and column-wise bf16 disagreement counts to ppm agreement with the shared unrounded reference, then calculates minima for the paired-count disclosure schedule. The original rows align by order, corroborated by one shared, unique statistic within each adapter. Independent example IDs are unavailable. Texts repeat across adapters. These results describe this roster and measure fidelity, without evidence of downstream task quality.

Input SHA-256 is 66dae36e305ece8aa22153263f340cb7bcf226eab2681ad1155496ac6b6c9925. Source measurements and derived tables © 2026 Edgar Uribe are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is [MIT](LICENSE).
