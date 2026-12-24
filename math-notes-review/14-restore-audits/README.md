# What Does a Clean Restore Drill Certify?

**Minimax sampling of clustered backups under a hard budget**

Edgar Uribe · Working paper 14 · 23 December 2026 · Pending author and independent review

[Read the 22-page paper](main.pdf) · [LaTeX source](main.tex) · [Exact solver](drill.py) · [Tests](test_drill.py)

The paper studies a fixed inventory of restore outcomes under a standard authorized recovery procedure. It asks how often a drill can issue a clean report if at least a specified number of objects would fail. All randomness comes from the inspection design. No operational service is accessed. The results say nothing about the strength of encryption, future outages or the probability a particular inventory is good given a clean report.

## Main decision

With ten archives containing eight validation units each, an archive opening costs three tokens, each check costs one, and an archive allows at most five checks. The budget is 65 tokens. For an inventory with at least five failed units the worst chances of issuing a clean report are as follows.

| Preselected procedure | Worst risk |
| --- | ---: |
| Best single depth profile with random labels and units | 5.1247% |
| Optimal randomized depth profile | 4.6972% |
| Simplified 5/8 mixture | 4.7321% |
| Reoptimized if one uniformly random result goes missing | 5.2363% |
| Reoptimized if any one result can be missing | 21.4332% |

The conclusion at a 5% limit changes after just one missing validation. The complete-report mixture is calibrated over its entire randomized protocol. If the team discards unfavorable schedules, changes the inventory or substitutes more convenient objects, it needs a new analysis.

## Offline reproduction

From this directory with Python 3.10 or later, run

```sh
python3 -B -m unittest -v test_drill
python3 -B study.py --check
```

The 17 tests include exhaustive small examples, check-count and budget constraints, finite population probabilities, exact dual certificates, conditional random completions, monotonicity of the lower bounds, and missing results. The second command regenerates seven CSV tables and two vector drawings in memory and checks their contents against the files here. `python3 -B study.py` rewrites these generated files. The calculations use only the Python standard library. The PDF can be rebuilt with `tectonic --only-cached main.tex` if the TeX resources are cached. A fresh Tectonic installation may require `tectonic main.tex` to obtain them.

### Reproduce the decision without a numerical optimizer

```python
from fractions import Fraction as Q
from drill import miss, partitions, profiles
from study import A, B

patterns = tuple(partitions(5, 10, 8))
plans = profiles(10, 8, 3, 5, 65)
assert (len(plans), len(patterns)) == (55, 7)

def risk(p):
    return max(p*miss(8, A, x)+(1-p)*miss(8, B, x) for x in patterns)

v = risk(Q(1458431, 2319508))
assert v == Q(108951, 2319508)
assert risk(Q(5, 8)) == Q(53, 1120)
assert min(max(miss(8,t,x) for x in patterns) for t in plans) == Q(6717,131072)

# A mixture of failure patterns proves that no other policy can beat v.
same, apart = (5,)+(0,)*9, (1,)*5+(0,)*5
for t in plans:
    assert (100645*miss(8,t,same)+479232*miss(8,t,apart))/579877 >= v
```

For a different small instance use `drill.solve(m, n, setup, cap, budget, k, grace=0)`. It returns the exact value, distribution over depth lists, lower-bound distribution over failure patterns, and best single-profile result. The optional `grace` allows up to that many selectively absent failures. `drill.hierarchy` computes a lower bound using a partially specified pattern and an upper bound by evaluating that design against all full patterns. The reference implementation enumerates partitions and is intended for moderate instances.

The function `draw_plan(rng)` is a sampler over synthetic integer indexes for the simple 5/8 policy. Supply a Python random generator such as `random.Random(251)` to replay demonstration draws. The example seed serves only to reproduce the unit test. No item in an operational drill should be handpicked in response to a result.

## Data and provenance

[inputs.csv](inputs.csv) transcribes the numeric inputs from [AWS Backup pricing, Example 3](https://aws.amazon.com/backup/pricing/) as reviewed on 23 December 2026. It is an illustrative monthly US East (N. Virginia) calculation. [scale.csv](scale.csv) reconstructs its two subtotals and the script tests the $52.50 combined amount. The scenario uses ten EBS recovery points and the $1.50 evaluation component as a reference scale. A $0.50 internal validation token, the eight fixtures per point, the depth cap, and the 65-token allowance are modeling assumptions. There are no provider failure observations in the study. Prices can change.

[AWS Backup restore testing documentation](https://docs.aws.amazon.com/aws-backup/latest/devguide/restore-testing.html) distinguishes restore orchestration and optional validation. [NIST SP 800-53 Rev. 5](https://doi.org/10.6028/NIST.SP.800-53r5), CP-9(2), provides related operational context. The numeric targets are illustrative and are not compliance thresholds. [Anthropic Note 204](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy/README.md) motivated the broad question of what spot checks can establish. All methods and outcomes here concern finite-population inspection.

## Two prior-work checks

The first pass considered zero-acceptance sampling and the choice of numbers of clusters and within-cluster samples. [NCSS finite lot calculations](https://www.ncss.com/wp-content/themes/ncss/pdf/Procedures/PASS/Acceptance_Sampling_for_Attributes_with_Zero_Nonconformities.pdf), [Cameron and Baldock (1998)](https://pubmed.ncbi.nlm.nih.gov/9541948/) and [Hund, Bedrick and Pagano (2015)](https://doi.org/10.1371/journal.pone.0129564) establish close precedents for the pooled probability and cost or clustering tradeoffs.

The second pass considered risk calibration against unfavorable configurations, minimax search, and equal inclusion probabilities in designs. [Stark (2008)](https://doi.org/10.1214/08-AOAS161), [Lidbetter (2013)](https://doi.org/10.1137/120893938) and [Block designs, chapter 7](https://sites.pitt.edu/~kaveh/Chap7-MATH1050.pdf) cover adjacent objectives and established techniques. The focus here is the combination of a pathwise budget, an opening cost, a local validation cap, a global failure threshold and exact randomization over depth profiles. The paper develops a sequence of conditional-completion lower bounds and a certified threshold case. The checks are scoped comparisons. No claim of priority or peer review is made.

## Artifact map

| File | Contents |
| --- | --- |
| [profiles.csv](profiles.csv) | All 55 candidate rows, every five-failure column, primal probabilities and dual checks |
| [patterns.csv](patterns.csv) | Exact misses for profiles A and B and the two mixtures |
| [budget.csv](budget.csv) | Reoptimized performance and witnesses by budget and reporting rule |
| [cap.csv](cap.csv) | Capacity sensitivity, including 1,232 rows considered when the cap is eight |
| [sensitivity.csv](sensitivity.csv) | Fixed 5/8 policy against counts from one through ten and each reporting rule |
| [hierarchy.csv](hierarchy.csv) | Lower and feasible upper bounds by number of marked failures |
| [budget.tex](budget.tex), [mixture.tex](mixture.tex) | Reproducible vector plots generated by [study.py](study.py) |

The CSV fractions are exact. Profiles and patterns are descending lists with trailing zeros omitted. Entries separated by a vertical bar encode a finite probability distribution, with each weight following the list. Policy names distinguish complete results, exactly one uniformly lost result, and up to one selectively absent result. All risks are probabilities before rounding to percentages.

ChatGPT assisted with literature review, mathematical development, programming, verification and manuscript preparation.
