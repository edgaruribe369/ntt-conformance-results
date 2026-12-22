# Retaining counts for a fixed set of release decisions

Edgar Uribe · 22 December 2026

Suppose a team wants to know whether an update makes any previously passing text fail at 99% agreement. Both single-method histograms are available. The team can keep the fewest additional paired counts that force the answer for every requested rule. This module solves that problem for exact counts at specific score levels.

## Replay

Keep this folder beside [checkpoints](../checkpoints/) and [paired](../paired/). From this folder, run the following commands with Python 3.10 or later. Only the standard library and the local files are used.

~~~sh
python3 -B policies.py
python3 -B -m unittest discover -v
~~~

The first command prints [results.json](results.json). An optional positional argument points to another paired-agreement-v1 JSON file. Use one text length per comparison. The supplied report lists each schedule as pairs of inclusive score level in integer ppm and observed joint cumulative count. The program independently decodes answers from those counts and the two margins and checks them against all observed outcomes.

## Results on 23 comparisons

| Rule | Questions | Answered by margins | Within cap | Small anchors | Qwen4 anchors | Total anchors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 99% alone, cap 0 | 23 | 7 | 7 | 13 | 3 | 16 |
| All occupied cutoffs, cap 0 | 158 | 67 | 64 | 38 | 40 | 78 |
| Grid, cap 0 | 1,173 | 795 | 790 | 38 | 35 | 73 |
| Grid, cap 1 | 1,173 | 832 | 873 | 36 | 33 | 69 |
| Grid, cap 2 | 1,173 | 838 | 962 | 33 | 35 | 68 |
| All three grid caps together | 3,519 | 2,465 | 2,625 | 43 | 45 | 88 |
| Full diagonal reconstruction | — | — | — | 44 | 57 | 101 |

A cap limits new failures per adapter. The grid has 51 cutoffs from 95% through 100% in steps of 0.1 percentage point. “All occupied” tests every distinct score observed in either arm of the given adapter. This covers all possible shared cutoffs for cap decisions because they change only when a level is crossed. Above the largest level, both arms fail every record and there are no new failures. Several grid cutoffs can encode identical questions. Question counts include these repeats. Anchor counts include each selected coordinate once per adapter.

The two middle columns count different properties. At 99%, marginal histograms alone show that the habnix update must exceed a zero cap because failures rise from 42 to 44. On abdoul-A, both methods have 13 failures and the margins leave the decision open. The checkpoint at 989,583 ppm records four joint failures and establishes nine new failures.

Preserving all three grid caps requires 88 counts, 13 fewer than full reconstruction. Requesting only the 99% zero cap requires 16. The schedule guarantees the listed answers. Additional policies can remain unresolved.

## Python example

~~~python
from policies import Grid, minimum, answers
g = Grid([1, 1, 2], [1, 1, 2])
c = [0, 0, 0, 4]
questions = [(1, 1), (2, 1)]  # Is the joint count at least 1?
assert answers(g, [], questions) == [None, None]
chosen = minimum(g, c, questions)
assert chosen == [(2, 0)]
assert answers(g, chosen, questions) == [False, False]
~~~

See [the proof](proof.md) for the individual certification intervals and the greedy minimum schedule. The test enumerates all 2,794 marginal pairs on one to four occupied levels with one to five records, giving 49,077 distinct right arrangements across those grids and 8,338 diagonals. It checks 61,135 anchor subsets against explicit pairings and compares the greedy optimum on 59,187 subsets of informative threshold questions. Repeats and margin-determined questions are also tested separately.

## Limits and data

These are unsigned post-hoc comparisons of ordinary and column-wise bf16 merges against a common unrounded reference. The [paired inputs](../paired/profiles.json) assume order-based matching corroborated by a shared statistic. No independent text identifiers are available. The 1,988 adapter–text occurrences include reused texts. The result concerns fidelity on the measured roster. It establishes neither accuracy nor a storage or privacy guarantee. The minimum applies only to exact-coordinate disclosures, excluding hidden messages in the choice of coordinates.

Original code and documentation © 2026 Edgar Uribe, [MIT](LICENSE). [Fair Merge measurements](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e/exam) © 2026 Edgar Uribe, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The JSON derives policy totals and checkpoint schedules from those measurements.
