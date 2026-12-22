# Post-quantum engineering and model deployment

**Edgar Uribe** · Research note · 22 December 2026

[Author profile](https://github.com/edgaruribe369) · Preliminary findings from one machine

## Encrypted model releases

**[How Many Bits Preserve the Experts?](private-router/paper/Private-Routers.pdf)** · 11-page working paper · [Run the experiments](private-router/) · [LaTeX](private-router/paper/main.tex)

An exact precision rule preserves a specified set of experts over a declared input region. Five larger synthetic routers loaded from equal-length encrypted packages with both Ed25519 and ML-DSA-65 signatures. Three other cases failed even at reference precision. The paper also derives the expected length required to limit differences across repeated releases.

## Software and experiments

- [PQ migration audit](pq-migration-audit/) · Audit a TLS rollout using request-level CSVs or a local AWS ALB export. Generate JSON and an offline HTML report.
- [ML-DSA verification scheduling](mldsa-verification/) · Measure the cost of importing public keys across batches. The planner reduced imports on two workloads. Timings varied in both directions.

## Research papers and local test suites

| White paper by Edgar Uribe | What changes in practice |
| --- | --- |
| [When the percentage is right and the connection is wrong](studies/2026-12-22/TLS-Connection-Evidence.pdf) · 10 pages | Two workloads showed 99% hybrid connections on each hop. Shared request coverage was 95% in one and 90% in the other. |
| [What four passing tests leave out](studies/2026-12-22/Test-Report-Evidence.pdf) · 4 pages | A final pass can hide a required retry. Test which reporting fields preserve your release decision. |

[Reproduce the findings](studies/2026-12-22/) · [Engineering bulletin](studies/2026-12-22/BULLETIN.md) · [Citations](studies/2026-12-22/research.bib)

These are controlled local studies. The published percentages describe deliberately chosen workloads.

## Original transform study

The last comparison in a test can be fast while the job that feeds it stays slow. In a study of 24 compiled builds, the final basis check took less than 1% of elapsed time in every measured job configuration, by median. The largest repeatable saving came from changing how the test driver moved public inputs and outputs.

## Where the time went

The study checked number-theoretic transforms (NTTs) used in ML-KEM and ML-DSA. Each job evaluated 256 basis inputs and 64 dense inputs in each direction for each build. That makes **15,360 evaluations**. The test harness had to start processes, exchange data, account for different output layouts and compare results.

For the timing comparison, the checker stayed fixed. The original Go driver handled the two transform directions separately. The revised driver buffered rows and combined the two directions in one call. Each row below compares complete jobs within 24 paired blocks.

| Measurement | Round | Median time saved | Blocks in which the revised job finished sooner |
| --- | ---: | ---: | ---: |
| Initial run | 1 | 51.9% | 24 of 24 |
| Initial run | 2 | 55.4% | 24 of 24 |
| Repeat on the same host | 1 | 54.0% | 24 of 24 |
| Repeat on the same host | 2 | 52.2% | 24 of 24 |

Time saved is one minus the median of the paired ratios of revised to original elapsed time. The driver comparison was a follow-up experiment. Buffering and call count changed together. On the repeat, the evidence for combining calls **beyond buffering alone** was inconclusive.

## Why the baseline matters

An arithmetic recurrence checked the answers faster than a simple table-by-table comparison in all 24 configuration and round combinations in each run. Giving the cached comparison the same traversal order changed the result. The recurrence had a lower median in 18 of 24 comparisons initially and 15 of 24 on repeat.

The study also required at least a 10% median reduction and a ratio below one at rank 18 of 24 sorted pairs. Only one comparison qualified in each run, and it was a different one each time.

## What a maintainer can use

Measure collection and checking separately before replacing a verifier. If the check occupies 0.9% of a 200 ms job, even removing it entirely would save just 1.8 ms. Start by measuring buffering with the existing process boundaries, then consider combining calls if the isolation requirements allow it.

These timings describe a test harness on one machine. They give no estimate of production encryption or signature speed. Agreement on this public corpus establishes neither security nor certification.

## Citation

Edgar Uribe. *What Makes a Faster Conformance Test for ML-KEM and ML-DSA Transforms?* Research note, 22 December 2026. This summary reports selected findings from an unpublished study and has not undergone peer review.
