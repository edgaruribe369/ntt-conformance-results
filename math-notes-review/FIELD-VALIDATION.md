# What changes an encryption infrastructure decision?

**Replication guide for Papers 25–28 · 23 December 2026 · Working papers**

The most useful next comparison is a layout trial with a held-out group of queries. A storage team can run it on an isolated copy with an established encrypted storage implementation. The checked-in reader exercises a single immutable fixture. It lacks a production key lifecycle, update path and recovery protocol.

## What the local runs establish

| Decision | Baseline | New result | Condition that limits transfer |
|---|---|---|---|
| [25 · Reserve sequence numbers](25-restart-contracts/) | 16,384 positions using a fixed plan | 4,096 with timely labeled receipts, 6,144 with four pending | At least one lane can complete both waves. A historical uptime average cannot establish this premise. |
| [26 · Choose a chunk size](26-range-contracts/) | Equal widths use 21,342,384 encrypted bytes on fit with no reuse | Drift10 uses 11,425,968. Keeping the last chunk favors Cap over Drift10 on fit. | The uncertainty radius describes a mixture of requests. It is not an estimate of production drift. |
| [27 · Set the archive cache budget](27-proof-contracts/) | 64 digests suffice for each separate optimum | 139 cover the six selected promises together. All 441 optima need 145. | The cache is a disjoint complete cover tied to one immutable archive root. |
| [28 · Choose from an aggregate report](28-layout-rank/) | Equal 16-chunk storage reads 20,555,568 bytes on two training groups | Pooled 16 reads 11,516,304. The reduction shrinks to 0.73% on the holdout. | The price model charges a touched chunk once per query. Exact rank assumes arbitrary page sets and unbounded multiplicities. |

## Two storage decisions worth separating

1. **What should be measured?** At 128 pages and maximum width 16, a report of 1,799 linear measurements chooses an optimum at each prescribed count from 10 to 113 under the mathematical contract. The 384 observed SQL queries do not establish this minimum. The extra two scalars support exact price comparison across counts. The report can reveal usage patterns. Keep sensitive logs and summaries within an authorized environment.
2. **What should be deployed?** At 16 chunks pooling fit and shift saved 43.97% on those same groups. Equal 32-chunk storage used 101,904 fewer bytes than pooled 16 on that comparison, with 31 additional authenticated opens. A decision also needs CPU, metadata, freshness, memory, latency and update costs. There is no evidence here for a proportional speedup.

### How to challenge the result

- Freeze a training window and reserve a later time window and a different query class before fitting. Compare equal widths, the current layout, the proposed plan at the same count and at least one alternate count. Keep object bytes and query order fixed. Report each class separately.
- Collect page intervals by complete query, including header reads and repeated accesses. First compare bytes and completed queries, then record opens, cache high-water marks, elapsed time, CPU and storage traffic. This series measures the logical encrypted bytes requested. A filesystem cache can change what reaches a physical device.
- Try no reuse, last chunk only and a complete within-query cache with actual memory limits. On these 384 monotone traces all visits to an individual chunk were consecutive. A single return to a previously evicted chunk invalidates the one-entry equivalence for that query.
- Compare observed answers to a plaintext reference in the isolated test. Treat any unexplained mismatch as an invalid result. Record every incomplete run. Evaluate a separate ceiling for rare, expensive queries before choosing a plan by mean cost.
- Predeclare what justifies the change using local storage and processing costs. If the gain disappears on the held-out set, preserve the baseline while investigating the workload change.

## Reproduction

From a checkout of this directory use Python 3.11 or later with assertions enabled. The first command checks all files against the manifest and runs the four offline suites. The other commands repeat the live local experiments with disposable keys and require the dependencies described in each study. The process exercise starts 820 short-lived workers.

```sh
python3 -B verify-contracts.py
t=$(mktemp -d)
python3 -B 25-restart-contracts/lab.py "$t/workers"
python3 -B 26-range-contracts/trace/lab.py "$t/database"
python3 -B 27-proof-contracts/lab.py "$t/archive"
python3 -B 28-layout-rank/lab.py
```

The pairs 21/25, 23/26/28 and 24/27 share models or fixtures. Their measurements should not be combined into independent estimates of failure rates. The papers include two targeted prior-work reviews each. Internal checks and public reproducibility do not establish priority or replace external peer review.
