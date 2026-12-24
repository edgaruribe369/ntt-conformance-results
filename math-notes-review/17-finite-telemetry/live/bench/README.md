# Replaying reversible quota reports

This offline CPU experiment tests the effect of the representation on the same synthetic correction histories. [Code](compare.py) · [All 210 measured blocks](timing.csv) · [General group implementation](../../quota.py)

## Results

Each replay encodes, parses and combines ten messages, then evaluates the final decision once. Times are median process CPU microseconds per replay. Sizes are actual bytes per message after whole-byte rounding in this implementation. Both examples require every class to pass.

| Representation | 8 classes, quota 95 of 100, bytes | CPU µs | 16 classes, quota 995 of 1,000, bytes | CPU µs |
|---|---:|---:|---:|---:|
| Unsigned 16-bit words | 16 | 13.260 | 32 | 21.854 |
| Packed full counts | 7 | 25.708 | 20 | 46.729 |
| Paper 17 ranked state | 4 | 232.042 | 7 | 410.521 |
| Total with carry and residues | 4 | 29.490 | 7 | 51.854 |
| Residues with a separately trusted total | 3 | 23.260 | 5 | 39.677 |

The carry representation preserved the ranked state's payload size at roughly one eighth of its CPU time. Relative to packed full counts it saved three and thirteen bytes per message but cost 14.7% and 11.0% more CPU time. Plain words were fastest. These comparisons describe the tested Python implementations on one host.

The last row needs an independent, correct final success total per replay. Its fixed binary representation requires another 10 or 14 bits. If byte-aligned and transmitted once, charge two additional bytes per replay in either example. The total's acquisition, validation and transmission are outside this timing. Without such a source the last row is inapplicable.

## How to reproduce

Use Python 3.11 or later with the standard library, assertions enabled, and the sibling Paper 17 source tree intact. Run from this directory.

```sh
python3 -B compare.py
python3 -B compare.py --run new.csv
```

The first command checks the implementations against direct counts, validates the archived timing rows and prints the table statistics. The second runs a fresh measurement and refuses an existing output name. Times will vary. The archived experiment used Darwin 24.6.0 on arm64 and Python 3.14.3.

For each size, seed 2026122301 plus the dimension determines 96 histories. Eight partial reports are followed by the additive inverse of one batch and its corrected replacement. Exactly one class crosses the threshold per history, half in each direction. The verification step checks the initial and corrected decisions independently against the original counts. It also tests 8,241 small legal vectors directly and after signed intermediate updates. Checks are outside the timed region.

Each measured row covers 960 messages and 96 decisions. Three warm-up blocks preceded 21 measured blocks. Within each block the order of the five methods was shuffled with a seeded generator. The timed region includes converting signed vectors to bytes, reading those bytes back, combining states and collecting all 96 final Boolean results. The script records process CPU and elapsed nanoseconds using separate Python clocks. Divide a CPU row by 96,000 to obtain microseconds per replay. Garbage collection is disabled only during the timed region.

## What the representations assume

The first two implementations store component residues modulo 65,536 and the class limit plus one, respectively. They recover exact counts when final inputs obey the box constraints. The ranked implementation uses the published encoder and its general merge operation.

The carry implementation specializes to equal limits $L$ and quotas $r$. Put $s=L-r+1$, $R=dr$ and $M=R+s$. Divide the signed total by $M$ with quotient $q$ and remainder $t$. Send $t$ and the first $d-1$ residues $(x_i-rq)\bmod s$ in mixed radix. When merging two messages, reduce the remainder sum modulo $M$ and subtract $r$ from each residue for a carry. To decide, the code requires $d(s-1)<M$. Then at most one total in the passing interval $[R,dL]$ has remainder $t$. If it exists, its quotient lifts the first $d-1$ residues into $[r,L]$ uniquely. The final coordinate must complete the total inside that interval. This is a test of the whole state. A remainder alone cannot certify the verdict.

The side-information version uses only the first $d-1$ raw residues modulo $s$ and a trusted final total. In both variants the benchmark assumes correct, aligned batches and final inputs in the box. An out-of-range input or an incorrect total can yield an invalid decision.

The timings exclude workload generation, group setup, transport I/O, identity and cohort checks, and the recovery operation. Byte counts exclude framing, metadata, authentication and receiver memory. In particular, packed full counts and the carry implementation use expanded tuples while combining messages. The generic ranked implementation decodes and re-encodes at each merge, an additional cost. This benchmark measures the supplied implementations rather than a lower bound on execution time. No remote service or actual archive was exercised by this benchmark.
