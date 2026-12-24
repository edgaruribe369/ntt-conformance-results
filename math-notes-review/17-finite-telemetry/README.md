# How Many States Does a Recovery Test Need?

Edgar Uribe · Working paper 17 · 23 December 2026 · AI-assisted, awaiting author and external review

[17-page manuscript](main.pdf) · [Source](main.tex) · [Empirical sections](empirical.tex) · [Research program](../RESEARCH-PROGRAM.md) · [Prior comparisons](PRIOR-WORK.md) · [Security validation](CONTRACT.md) · [BibTeX](https://github.com/edgaruribe369/ntt-conformance-results/blob/main/papers/cite/Finite-Telemetry.bib)

A distributed audit must verify a quota in each class. How many states are necessary if partial reports must be added and retracted? Theorem 1 gives the exact optimum. Corollary 3 shows that a passing state identifies every class count. The second half asks how much an existing set of timing summaries already determines.

**[Companion · What Does a Recovery Total Tell Us?](live/main.pdf)** · [Code, raw traces and reproduction](live/) · [Related work](live/PRIOR-WORK.md)

The companion proves when retaining an exact total costs no extra states and gives an infinite family requiring an extra bit with ordinary wrapping counters. Two runs on a local encrypted-record service exercise 24,000 synthetic restores. In the repeat, two cohorts each had 791 timely replies yet gave opposite class decisions.

## Run the tests

From the parent directory run `python3 -B verify-program.py` with Python 3.11 or later and assertions enabled. All saved-data checks use the standard library. From this directory the individual commands are as follows.

| Command | Evidence |
|---|---|
| `python3 -B quota.py` | Construct the optimal group report, test translated witnesses, signed merges and canonical rankings. |
| `python3 -B exhaustive.py` | Enumerate all finite abelian groups and generator assignments through the predicted bound for 106 small specifications. |
| `python3 -B check_transfer.py` | Compare Smith-factor predictions with direct policy computations and bound cell counts from margins. |
| `python3 -B finite.py` | Recompute [84 reporting designs](results.csv), enumerate feasible tables and search for the least number of low bits. |
| `python3 -B verify_fibers.py` | Check the answers by integer elimination, free-coordinate search and an independent proof of the bit bound. |
| `python3 -B extra.py` | Check 7,140 omitted sets, unequal word lengths, nested grids, historical percentiles and storage sizes. |
| `python3 -B contract.py -v` | Run seven offline tests of an invented 100-attempt validation manifest. |

The empirical study uses the [original measurements](../15-joint-telemetry/observations.csv) and five additional synthetic trials [1](run1.csv), [2](run2.csv), [3](run3.csv), [4](run4.csv), [5](run5.csv). Each trial used the [same harness](../15-joint-telemetry/measure.py), object layout, host and visit schedule with newly randomized synthetic objects and keys. The first four recorded passes are excluded. In [results.csv](results.csv), a run of 0 denotes the original trial. Widths are in nanoseconds. A plan entry such as `14/2` means two low bits of the cumulative count through tick 14. The estimates assume the projections have already been retained.

For optional new timings use PyCA cryptography and `python3 -B ../15-joint-telemetry/measure.py fresh.csv` with an unused name. To analyze that sample, run `python3 -B -c "from finite import *; print(test_row('new', read(Path('fresh.csv')), 25000))"`. Enumeration can be expensive on a dense residual table. A timeout establishes no uniqueness. Use `tectonic main.tex` to rebuild the PDF. Regeneration can change hashes.

## Use the decision rule carefully

Only the terminal counts must be in the specified box. The code intentionally accepts signed integer updates outside the box for correction. The caller must validate the cohort and enforce the final bounds before interpreting the state. The packed label is an index, so use the supplied merge operation. A malformed or duplicate report can invalidate the result. Identifiers, continuity checks, physical storage alignment and transport costs are outside the group-order theorem.

The code checks mathematical models and historical synthetic measurements. It does not inspect real backup systems, prove a future service guarantee or authorize retirement of any key.
