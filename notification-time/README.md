# How Much Link Time Can an Audit Recover?

Edgar Uribe · Working paper · 23 December 2026 · 15 pages

[Paper](Notification-Time.pdf) · [LaTeX and proofs](paper/main.tex) · [References](paper/references.tex) · [BibTeX](../papers/cite/Notification-Time.bib) · [RIS](../papers/cite/Notification-Time.ris)

**Choose an uncertainty limit before choosing how many timestamps to retrieve.** Suppose an archive has a complete ordered record of 8,999 binary status changes. A reviewer can request exact times by rank in four batches. With 34 queries there is no guaranteed reduction in the range of possible flagged durations. With 35, the best guarantee resolves only 1/900 of the timeline. With 7,200 queries, two batches suffice to leave at most one fifth uncertain. No policy can guarantee that precision with fewer queries, even with more rounds.

These are mathematical bounds for a known initial state, a common clock, freely varying ordered times and equal costs per timestamp. The flag can represent a reported QKD service condition. Notification timing cannot establish physical availability, key supply or successful delivery. The method assumes no missing transitions. Use the full log whenever it is readily available.

## What the measurements support

We used public summaries of two **laboratory entanglement delivery** experiments. In the policy model, query all unknown starts and then the ends of the longest cycles. A cycle runs from one start to the next or to the horizon. If half the ends are omitted, the summaries give these bounds on the remaining uncertainty width.

| Experiment | Requests | Lower bound | Upper bound | Upper share of timeline |
| --- | ---: | ---: | ---: | ---: |
| Fidelity sweep | 10,500 | 108.023520 s | 231.420000 s | 14.64% |
| Full state tomography | 4,500 | 159.265018 s | 318.232004 s | 18.77% |

These intervals bound what the policy would leave unresolved. We did not observe a QKD deployment or rerun the original laboratory experiment. The published active totals would reveal the target directly, so only the evaluator uses them. The modeled reviewer is told the horizon and the first start, without being told that the last observed completion coincided with the horizon.

## Reproduce offline

Run from this directory with Python 3.10 or later, standard library only and assertions enabled. The checks compare deterministic output with the included results.

```sh
python -B cycles.py | cmp results.json -
python -B test_cycles.py | cmp checks.json -
python -B binary_game.py | cmp binary_game.json -
python -B test_adaptive.py | cmp adaptive_checks.json -
python -B test_tables.py | cmp table_checks.json -
python -B blocks.py
```

- [cycles.py](cycles.py) computes the threshold, batched query plan, two-stage request policy and bounds from duration summaries. [results.json](results.json) reports integer microseconds. For each percentage width limit, `worst` counts how many ends can be omitted for every history after reading starts. The `certified` and `possible` counts use the upper and lower envelopes respectively. They apply only to the relaxed class of records consistent with the summaries.
- [binary_game.py](binary_game.py) solves finite games by backward induction. [blocks.py](blocks.py) implements the two-round construction in Section 5 and checks 15,015 schedule and budget pairs plus 17 exact partitions.
- [adaptive.py](adaptive.py) uses exact rational arithmetic for the one-omission theorem with unequal windows and constant stage rates. The continuous proof includes varying rates. [test_tables.py](test_tables.py) separately checks a discrete version with nonlinear score tables.
- Run `pdflatex -halt-on-error main.tex` twice inside [paper](paper/) with TeX Live and Latin Modern to build the manuscript. Build metadata may vary.

### Example

```python
from cycles import threshold, shortest
from blocks import groups, complete

assert threshold(9000, 4) == 35
first = groups(9000, 1799)
assert first == [1800, 3600, 5400, 7200]
second = complete(9000, 1799, 100, dict(zip(first, [12, 40, 65, 90])))
assert len(first) + len(second) == 7200
assert shortest([0, 2, 5, 13], 20, 2) == ([2, 3], 5)
```

The block policy returns one-based transition ranks. The start-based policy returns zero-based request indices whose ends should be read and the remaining width.

## Provenance and terms

[Matteo Pompili, Carlo Delle Donne et al., 4TU.ResearchData, version 1](https://doi.org/10.4121/16912522.v1) · [Journal article](https://doi.org/10.1038/s41534-022-00631-2) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

[moments.json](moments.json) reproduces the counts, horizons, active totals and six threshold summaries from [the pinned earlier analysis](https://github.com/edgaruribe369/ntt-conformance-results/blob/0f486a408c9255b61b093c9e616ba58238c85eed/residual-wait/results.json), omitting the unrelated probe placement results. We checked the projection against that public file. We did not independently re-fetch or hash the original ZIP for this study. To rebuild the earlier summaries from an existing archive, use the [pinned reader and instructions](https://github.com/edgaruribe369/ntt-conformance-results/tree/0f486a408c9255b61b093c9e616ba58238c85eed/residual-wait) in offline mode. The original client creation and OK timestamps are in microseconds.

The [MIT license](LICENSE) applies only to the original Python code in this folder. It does not apply to the paper or third-party data. This is an author-posted preprint.
