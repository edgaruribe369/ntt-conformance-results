# How many bytes buy a different decision?

Edgar Uribe

This offline supplement compares the space used by summaries of the same measurements. [Fair Merge](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e/exam) supplies 18 adapters with 96 blocks of length 192 and five adapters with 52 blocks of length 240. Each has ordinary and column-wise bfloat16 measurements. We use the 46 sets of top-token disagreement counts. Paired calculations assume the same text order within each adapter.

## Individual representations

| Representation | Median payload | Median with common overhead | Smaller than pilot |
|---|---:|---:|---:|
| Pilot JSON with classes and bins | 156 B | 4,111 B | — |
| JSON bins and totals | 102 B | 4,057 B | 46/46 |
| Ordered JSON count array | 193 B | 4,148 B | 15/46 |
| Ordered 32-bit counts | 384 B | 4,339 B | 8/46 |
| Ordered 8-bit counts | 96 B | 4,051 B | 45/46 |
| Sparse count and frequency, one byte each | 8 B | 3,963 B | 46/46 |

Each calculation assumes a trusted external roster, including lengths, and a known representation. The pilot retains exact length–count classes and can validate the redundant ppm histogram. The marginal JSON retains trials, disagreements, example count and ppm bins. It supports pooled and per-example cutoff counts but cannot generally recover length–count classes. In this equal-length sample every distinct disagreement count has its own ppm level. Sparse count frequencies therefore retain the same decision information. Ordered counts additionally locate affected examples in the roster. Both block length and number of examples fit one byte here.

## What pairing adds

At 99% the two cohorts respectively had 143 and 17 blocks move from fail to pass, while 41 and 11 moved from pass to fail. Separate marginals give the net reduction of 108. The paired records show the **160 improvements and 52 regressions** in agreement separately. The changes are relative to a reference prediction. They do not identify changes in accuracy.

| Paired representation | Median payload, 18 adapters on smaller models | Median payload, five larger-model adapters | Median across 23 |
|---|---:|---:|---:|
| Two sparse marginal tables | 16 B | 60 B | 16 B |
| Joint triples of ordinary count, column count and frequency | 27 B | 123 B | 30 B |
| Two ordered count arrays | 192 B | 104 B | 192 B |

Each field here uses one byte. The two marginals can be delimited by accumulating frequencies to the known example count. Joint triples allow arbitrary paired cutoff comparisons, while the ordered arrays additionally preserve text identity through the roster. The joint table beats ordered arrays in all 18 smaller cases and just one of five larger cases. The latter often have more distinct count pairs. Canonical JSON triples likewise beat two ordered JSON arrays in 19/23 comparisons.

## What the budget includes

Only the pilot JSON uses the implemented receipt schema. For matched accounting, hold the canonical wrapper constant and replace just the value of its profile field. One scope uses six 64-character placeholder digests, generation 1 and fixed identifiers. The two-method comparison budgets two scopes inside one hypothetical wrapper. Adding the fixed 3,373 signature bytes gives overheads of 3,955 and 4,508 bytes respectively. The paired median totals are 4,524, 4,538 and 4,700 bytes. Binary counts are unframed payload sizes with all format conventions known to both readers. These comparisons neither change the pilot nor issue receipts. There are no runtime measurements.

## Reproduce

From this directory, point `FAIR_SOURCE` to a checkout of the pinned Fair Merge revision above. The standard-library program checks the existing [file hashes](../published-sha256.json). [representation.json](representation.json) contains every per-adapter size, crossover counts and aggregate medians.

~~~sh
export FAIR_SOURCE=/path/to/fair-merge
python3 -B representation.py "$FAIR_SOURCE" > rerun.json
python3 -B -m unittest -v test_representation
~~~

Source measurements © 2026 Edgar Uribe, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include representation sizes and paired cutoff counts. Original code MIT.
