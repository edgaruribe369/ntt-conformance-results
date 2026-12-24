# When Is a Delayed Count Enough?

Edgar Uribe · Working paper 18 · 23 December 2026 · AI-assisted, awaiting author and external review

[18-page paper](main.pdf) · [LaTeX](main.tex) · [Two prior-work searches](PRIOR-WORK.md) · [Research program](../RESEARCH-PROGRAM.md) · [BibTeX](https://github.com/edgaruribe369/ntt-conformance-results/blob/main/papers/cite/Delayed-Counts.bib)

**An exact decision can arrive before a full report.** In the final run, three concurrent workers and a collector handled 240 synthetic recovery cohorts. The updated collector could decide 210 of them. It decided 94 on an earlier packet than the initial combined rule. In the other 30 cohorts the observations admitted both a pass and a failure. The verifier constructs the possibilities from the manifest and the messages so far.

| Method in the final run | By 4 ms | By 8 ms | Eventually | Pending |
|---|---:|---:|---:|---:|
| Wait for every full row | 0 | 46 | 96 | 144 |
| Flow using margins and full rows | 69 | 108 | 156 | 84 |
| Band and aggregate residues | 0 | 65 | 144 | 96 |
| First of flow or aggregate residues | 69 | 153 | 186 | 54 |
| Mixed full rows and codes | 77 | 153 | 210 | 30 |
| Exact use of partial rows | 95 | 183 | 210 | 30 |

[Confirmation trace](confirm/events-31109.csv) · [Development run 1](data/events-23711.csv) · [Development run 2](data/events-98731.csv) · [Figure and paired timing comparison](figure.py)

These timings come from one host under deliberately scheduled delivery. The clock starts before dispatch and each packet is timed after all online rules run. The 4 and 8 ms windows are descriptive. The comparison measures the evidence available by a time on a shared trace. The median paired lead is zero across all 210 resolved cohorts and 1.360 ms among the 94 improved cases.

## Mathematical contributions to review

1. **Theorem 2** prices the uncertainty in an interval containing the total. With one fixed report for every interval of at most $n$ consecutive integers, the optimal unrestricted order is $n$ times the product of the nonpivot slack widths under the stated room condition. At the service policy, moving from three possible totals to four requires an extra wrapping-counter bit even though both arbitrary labels still fit six bits.
2. **Theorems 3 and 4** extend the [earlier binary example](../17-finite-telemetry/live/main.pdf). The exact-total result covers every factorization of $2^k-1$ into two factors of at least three. Without a supplied total we classify all two-class policies with a second quota of two out of four. Limits (12, 4) with quotas (1, 2) and limits (18, 4) with quotas (16, 2) each need 63 unrestricted states, but require 64 and 128 binary states respectively.
3. **Theorem 6** expresses minimum unavoidable shortfall through a class-set cut, with an integral completion attaining it. The bounded flow and deficiency literature provides direct precedents.
4. **Theorem 8** allows substitution of a greatest compatible row for a partially observed worker when its choices are independent of the remaining workers. Correcting the coordinate minima then yields both necessary and possible outcomes. Coupled constraints can invalidate this shortcut.

## Reproduce the paper

Use Python 3.11 or later with assertions enabled. From the parent mathematics directory run `python3 -B verify-delayed.py`. This checks the manifest, mathematical examples, all saved prefixes and the figure with the standard library. Individual checks from this directory follow.

| Command | Evidence |
|---|---|
| `python3 -B binary.py` | Explicit constructions, opposite-decision witnesses and binary group enumeration. |
| `python3 -B band.py` | Three-dimensional integer kernels and direct legal pairs across eight interval sizes. |
| `python3 -B flow.py` | 20,640 interval configurations against direct enumeration. |
| `python3 -B lift.py` | Greatest-row property and complete observations for all 4,608 legal matrices. |
| `python3 -B evidence.py` | 101,331 combinations of local observations and solver branches checked by enumeration. |
| `python3 -B replay.py` | All three runs, all 7,920 report prefixes and all recorded decisions and shortfalls. |
| `python3 -B figure.py` | Reconstruct the figure and paired lead statistics from the confirmation CSV. |

To repeat the running service, use a POSIX host supporting private Unix datagram socket pairs and an installation of PyCA cryptography. Use new output directories. The archived environment was Darwin 24.6.0 arm64, Python 3.12.14, SQLite 3.53.1 and cryptography 50.0.2.

```sh
python3 -B service.py fresh-development
python3 -B service.py fresh-confirmation --confirm
python3 -B replay.py fresh-development fresh-confirmation
```

A repeat generates fresh keys and temporary databases. It reuses the controlled case and delivery design. Actual timings and interleavings will vary. The live harness uses no credentials, production data or public listener. Rebuild the paper with `tectonic main.tex`. The included [binary](binary.tex), [flow](flow.tex) and [figure](times.tex) sources must be present. PDF regeneration may change the checksum.

## Reading the traces

Each row gives seed, cohort, delivery condition, case, repetition, zero-based packet step, worker, report type and the three payload bytes. All time columns use the unit named in the header. The scheduled offset starts after each worker validates its records. The elapsed time starts at the collector before dispatch. Compute time covers the dictionary update and online rule evaluations. The last run also reports the new decoder's own interval.

- **B** is the integer part of half the local success total. **E** is the exact local total.
- **C** contains two separate modular reports, one with moduli (4, 5, 3) and one with (4, 8, 4) for the total and first two counts. **F** is the full three-class row.
- The columns `full`, `flow`, `residue`, `either` and `fused` represent the first five rows of the comparison table. The confirmation field `lift` gives the online exact answer. In replay, `all_info` is the reference answer from enumerating compatible matrices. Its development-run timing is retrospective. The two deficit columns use the evidence available to the corresponding rule.
- For the worked example, filter seed 31109 to cohort 10. At step 7 the code from worker one forces a failure. Mixed needs step 10. The numbering in Section 7.3 begins at packet one.

## Interpretation

All three runs together used 15,120 synthetic encrypted records in temporary SQLite archives. The service checks generation and record identity. Delays and omitted reports are intentional. A silent worker still sends a control marker. No host failure, external network outage or independent multi-host replication is claimed.

For this manifest a band and either code identify each worker's complete row. The compact counter provides no privacy guarantee. Both aggregate encodings fit a byte and all experimental data frames use seven bytes. No claim of network savings follows from the group orders. Read the [comparison with earlier work](PRIOR-WORK.md) before evaluating originality.
