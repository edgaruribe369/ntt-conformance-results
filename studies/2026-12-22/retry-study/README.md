# What can the final test results prove?

Edgar Uribe · Controlled experiment · 22 December 2026

Two test jobs can both finish with four passes. One might have needed a retry. A separately planned shard could even be missing if its results were replaced with older ones. This study asks which evidence makes those cases distinguishable without looking at an application's source code.

## Policy

A plan for run demo-1 requires alpha and beta on the left, gamma and delta on the right. Each case must have exactly one initial result. An initial pass is enough. Gamma can explicitly skip. An initial failure requires exactly one passing second attempt on the same run, shard and case. Duplicate, missing and extra attempts block the decision. Rows can arrive in any order. The checker returns CLEAN, RECOVERED or BLOCK. For the binary calculation, the first two allow the release. Teams that reject retries need different labels.

## Reproduce

Use Python 3.10 or later from this folder. No network, external packages or hosted runners are needed.

~~~sh
python3 -B study.py > fresh.csv
cmp results.csv fresh.csv
python3 -B -m unittest -v
python3 -B unittest-demo/run_demo.py
python3 -B unittest-demo/run_demo.py --clean
~~~

The [unittest demo](unittest-demo/README.md) uses original cases and a deliberate input change. Only the attempt stream reveals which run recovered. The [24 separate examples](holdout/README.md) were assembled separately from the evaluator under the same policy. The evaluator was fixed before inspecting their contents. They provide a check on interpretation, with no independent human evaluation. One example reorders a multiset from another example.

## How the grid was made

Each of four slots independently takes one of nine patterns. These are pass, skip, fail, fail then pass, omission, a passing second attempt alone, an earlier run ID, a different shard, and a repeated first pass. The 9^4 Cartesian product contains 6,561 histories, including 24 valid ones. Although useful for exhaustive checks, its prevalence would make rejection of every report look deceptively accurate. A smaller balanced contrast changes just the run identifier of one event in each valid history, pairing each original with a blocked copy. It reuses the positives.

## How to read results.csv

For each corpus, the final view keeps one highest-attempt outcome per case. At equal attempt numbers the demonstration uses the lexicographically largest outcome. Then all 32 subsets of run, shard, case, attempt and outcome are assessed. Each projected history is a sorted multiset of remaining fields, including repeated rows. Even the empty field set preserves the number of events.

Group equal summaries together. A deterministic decision based only on a summary must give its entire group one decision. In a group with A approvals and B blocks, at least min(A, B) decisions must therefore be wrong. Choosing the majority achieves that minimum in this corpus. Add the minima over groups. For three labels, subtract the largest label count from the group size. The bound measures unavoidable conflicts on fixed data. It is neither a trained predictor nor evidence that its performance transfers.

| Corpus | Histories | Ambiguous histories with final outcomes only | Fewest binary errors with final outcomes only | With all five fields |
| --- | ---: | ---: | ---: | ---: |
| Grid | 6,561 | 1,512 | 24 | 0 |
| Paired run labels | 48 | 48 | 24 | 0 |
| Separate examples | 24 | 17 | 6 | 0 |

The complete checker matched the labels in both input orders. Within the 32 tested field subsets, all five fields were necessary for zero binary errors on the grid. This conclusion concerns these raw fields and the policy. Other encodings can preserve the decision with fewer columns. The separately labeled examples alone do not require every field. The full record still cannot prove that a test ran or a producer reported truthfully.

[Bazel](https://github.com/bazelbuild/bazel/blob/master/src/main/java/com/google/devtools/build/lib/buildeventstream/proto/build_event_stream.proto), [Playwright](https://playwright.dev/docs/test-retries) and [Surefire](https://maven.apache.org/surefire/maven-surefire-plugin/examples/rerun-failing-tests.html) already retain different kinds of retry information. The projections here are analytical comparisons, with no attribution to those tools.
