# When Should Encrypted Storage Use Equal Chunks?

**Paper 26 · Edgar Uribe · 23 December 2026 · AI-assisted working paper pending author and independent review**

[Paper, 13 pages](main.pdf) · [LaTeX](main.tex) · [Prior research, two passes](PRIOR-WORK.md) · [Exact planner](planner.py) · [SQLite experiment](trace/) · [Checks](verify.py)

A designer can shorten encrypted chunks around the busiest pages. When is demand so uncertain that equal lengths are optimal for every possible historical workload? This follow-up to [Paper 23](../23-encrypted-ranges/) gives sharp thresholds and runs SQL over an encrypted local fixture.

## Main result

Suppose a fraction of requests follow the recorded distribution and the remaining fraction can concentrate anywhere in the allowed demand family. Each touched chunk is read and authenticated in full. The objective is worst expected **excess bytes** above aligned useful payload. A separate cap can limit excess for every range.

With 16 chunks, 128 pages of 4,096 bytes, a 16-byte tag, maximum width 16 and no separate cap, the least unknown fractions making equal widths optimal for **every** history are as follows.

| History | Unknown demand | Universal threshold |
|---|---|---:|
| Any aligned interval | Any aligned interval | 89.20% |
| Single pages | Any aligned interval | 78.08% |
| Single pages | Single pages | 87.50% |

A larger uncertainty set can favor equal lengths sooner. In this case the penalty for an uneven layout can be incurred at both ends of a future range. At tighter caps the direction can reverse. A particular history can switch to equal lengths earlier. The SQLite fit sample switches at 65.12% for arbitrary future ranges. The model does not infer the amount of drift in production.

## Try the planner

Use Python 3.11 or newer with assertions enabled from this directory.

```sh
python3 -B planner.py example.json --radius 1/10
python3 -B study.py
python3 -B verify.py
```

For [example.json](example.json) at 10% drift the chosen widths are `[2,4,5,5]`, with a peak excess of 32,800 bytes. If the fraction is unknown anywhere between zero and one, the minimum-regret widths are `[3,5,4,4]`. Those are two different objectives.

- Supply positive integer model fields for total pages, chunk count, largest allowed chunk in pages, bytes per page and a fixed byte charge per touched chunk. Requests are zero-based half-open page intervals. Duplicates count. The optional `budget` limits excess for every aligned interval.
- The CLI prices arbitrary unknown intervals. It returns the selected widths, nominal and worst expected excess per request, maximum possible excess, and all transitions as pairs of starting fraction and peak bytes. It also returns maximum regret and one minimizing partition over the full uncertainty interval. Exact rational outputs are strings. An infeasible hard cap exits with status 2.
- The optional `universal` field gives the three thresholds in table order for the input model and cap. It is null outside the theorem's regime of a divisible file, mean width between four and the chunk count, spare capacity for a larger chunk and a page charge greater than all variation in tag count.
- [frontiers.csv](frontiers.csv) records all 119 nondominated cost pairs across the fit, shift and pooled samples. A blank start fraction means the layout never wins on these weighted paths. Such a layout can still minimize regret or respect a binding hard cap.
- [oracle.py](oracle.py) computes the full frontier by a separate prefix calculation. [verify.py](verify.py) also enumerates 17,188 nonuniform layouts for the threshold tests, checks 426 cap settings and compares the two optimizers on 135 small instances. Use a full checkout for archived SQL validation because the verifier checks against the original public tables.

## What changed in SQLite

The read-only experiment used the public results of Papers 20, 22 and 24, three groups of controlled queries, nine layouts and three reuse policies. The [test instructions](trace/README.md) explain how to repeat the live database and encryption work with fresh keys. The offline verifier checks the recorded evidence.

| Decision | Measured result |
|---|---|
| Fit only, no reuse | Saved 52.70% on fit but cost 34.50% more on holdout than 16 equal chunks. |
| Fit with 10% unknown demand, no reuse | Saved 46.46% on fit, 24.54% on shift and 22.41% on holdout at the same chunk count. |
| Keep just the last opened chunk | Matched the full query cache on every tested layout. The preference between the drift and cap layouts reversed on fit. |
| Double the chunk count | Equal 32-chunk storage saved 49.98% on all three uncached samples, beating the 10% design with a different metadata budget. |

These are measured bytes supplied to a local reader. Both later empirical workloads omit pages present in fit and therefore fall outside a literal 10% mixture of the fit distribution. The observed gains there are out-of-family checks. They are neither a performance guarantee on future workloads nor a measurement of physical disk I/O. All 10,368 encrypted statement executions matched the reference. The fixture has no production write path, persistent key management or rollback protection.

To rebuild the paper use `tectonic main.tex` in this directory with [the SQL section](trace/appendix.tex) in place.
