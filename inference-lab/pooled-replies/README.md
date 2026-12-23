# Pooling Signed Replies Before TLS Fragmentation

Edgar Uribe · Working paper · 22 December 2026

[PDF](Pooled-Replies.pdf) · [Full manuscript in LaTeX](paper/main.tex) · [BibTeX](../cite/Pooled-Replies.bib) · [Prior work on visible positions](../multigroup-routing/Many-Groups.pdf) · [TLS padding under distribution shift](../tls-padding/TLS-Padding.pdf)

**Can a sender use less padding by waiting for a block of signed replies?** Yes, in a two-size model with hidden reply boundaries. Packing the same bytes into fewer TLS records saves some overhead. A second saving comes from changing how much padding is necessary. The paper separates the two.

For example, suppose three replies each occupy one or two units. Each of two groups has two short observations and one long observation, counting both live replies and independent references. Hiding the private label sequence while showing individual padded sizes requires an average of 4.333… units. Pooling requires 4.222… units. The gain of 1/9 unit is **per block at these totals**. Its frequency depends on the workload.

Build the 15-page paper by running `pdflatex main.tex` twice in the `paper` directory. The repository snapshot includes the full source and mathematical checks.

## Main results

* At each possible short count, the smallest upper-tail probability across assignments determines the optimal pooled law. For four replies and group totals (2, 3, 3), no one assignment minimizes every tail.
* When exactly two groups each have one long observation and all other observations are short, pooling saves exactly `floor((n−1)²/4)/n²` reply-size increments per block before record overhead. The paper gives an explicit coupling for individual padding and an exact comparison under a common record cost.
* A capped binomial rule avoids the allocation search. It is exact if at least *n* groups attain the smallest total. For exponentially many equal-rate groups in the interior regime of Section 10, the first two terms of expected bytes agree with the optimum. Reference collection still scales with the number of groups.

## Reproduce the calculations

Use Python 3.10 or later with NumPy for the second check. Run these commands from this folder.

```sh
python3 -B alloc.py > local-alloc.json
cmp local-alloc.json alloc-results.json
python3 -B ordered.py > local-ordered.json
cmp local-ordered.json ordered-results.json
```

[alloc.py](alloc.py) uses integer counts and checks 117,157 allocations and 664,648 sampling intervals. [ordered.py](ordered.py) solves rational linear programs over visible sets of short positions for two through five replies. [The certificates](ordered-results.json) include 174 optima for positive sorted totals with as many groups as replies. The separate coupling check covers block sizes through 40. See [the allocation results](alloc-results.json) for the tested ranges and counterexamples.

```python
from fractions import Fraction as F
import alloc
import ordered

totals = (2, 3, 3)
assert ordered.aggregate(4, totals) == (F(1, 96), F(11, 96), F(7, 8), 0, 0)
assert ordered.law(4, totals) == (F(1, 96), F(11, 72), F(241, 288), 0, 0)

# Two live short replies among four. Draw from the capped rule's coupling.
k = alloc.sample(4, totals, (2, 1, 1), 2)
assert 0 <= k <= 2
```

The first two calls return distributions on counts 0 through 4. The sampler takes the observed count and assignment as inputs. It implements the feasible approximation, which can use more padding than the exact pooled rule.

## Local TLS experiment

[field.py](field.py) sends public certificate bytes as application data over in-memory TLS 1.3 connections. It requires the sibling folders `record-order` with its [pinned data](../record-order/README.md), `multigroup-routing` and `tls-padding`, plus their Python dependencies. Run `python3 -B field.py > local-field.json` in this folder. [The archived run](field-results.json) records library versions, exact predictions, paired measurements and standard errors.

Both splits use the same 113 certificates sampled with replacement. Each split covers all eight label triples with 1,024 blocks per triple. Positive values below are mean record bytes saved per three-reply block.

| Grouping | Repacking alone | Further saving from pooled padding | Combined | Predicted combined |
| --- | ---: | ---: | ---: | ---: |
| Subject key type | 2.31 | 0.00 | 2.31 | 2.35 |
| Start year of validity, exploratory | 3.86 | 14.30 | 18.16 | 18.62 |

All EC frames fit the smaller slot, so the first split gives no further saving. The calendar split was explored after observing this. Of 1,033 blocks with totals (2,2), 175 qualified for a change and 112 used less padding. The experiment models chosen slot sizes and checks recovery of the signed bytes. It does not measure real client workloads, certificate trust, latency or production bandwidth.

## Scope

The observer sees ordered application-record lengths and block boundaries. Each group contributes *n* independent observations, including its live replies. Reference samples must have the same distribution as that group's live replies and their acquisition must be hidden. The common-law guarantee concerns group sequences under these assumptions. It leaves timing, other traffic and the security of the signatures outside its scope.

Please cite Edgar Uribe and the paper title when referring to these results. The original Python code carries the MIT license. The paper and third-party data have separate terms.
