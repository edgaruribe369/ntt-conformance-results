# Three distributions for a common release threshold

Edgar Uribe

Two exports can have the same number of below-target texts while losing and recovering different texts. When both exports use the same threshold, three one-dimensional histograms retain the whole transition table. This supplement tests how much storage that saves in the [published paired profiles](../paired/profiles.json). It makes no changes to the release receipt.

## What is retained

For each aligned text of length $n>0$, let $X=\lfloor10^6(n-m_X)/n\rfloor$ and $Y=\lfloor10^6(n-m_Y)/n\rfloor$ be the ordinary and candidate agreement scores, in parts per million. Each miss is a top-token difference from the common reference. Compute $Z=\min(X,Y)$ **before** aggregating. Retain only the three frequency distributions. For threshold $t$ let $S_V(t)$ count scores $V\ge t$ and let $N$ count texts.

| Ordinary | Candidate passes | Candidate fails |
|---|---:|---:|
| Passes | $S_Z$ | $S_X-S_Z$ |
| Fails | $S_Y-S_Z$ | $N-S_X-S_Y+S_Z$ |

The intersection of the two pass sets is exactly the set where $Z\ge t$. Subtraction gives losses and recoveries. Conversely the table at every common threshold determines all three survival counts and thus all three histograms by first differences. No claim of minimum byte length follows.

The rule is exact for nonuniform text lengths as well. It does not recover length-weighted totals in general. For lengths 1 and 2, swapping which text passes perfectly and which fails completely leaves all three histograms unchanged when both arms agree. Pooled agreement then changes from 1/3 to 2/3.

**Unequal cutoffs need more information.** Consider the two possible lists of ordinary and candidate scores expressed as fractions.

- List A contains $(0,0.5)$ and $(0.5,1)$.
- List B contains $(0,1)$ and $(0.5,0.5)$.

Both have the same $X$, $Y$ and $Z$ histograms. Requiring ordinary agreement of at least 0.5 and candidate agreement of 1 leaves one joint pass in A and none in B. Keep the original paired table if the two rules may differ. Neither summary identifies individual texts.

## Measured payloads

The input contains 23 adapter pairs and 1,988 adapter–text observations. Scores within each adapter come from a known common length of 192 or 240 positions. On these grids there is a one-to-one mapping between miss count and ppm score. At 99%, 52 observations newly failed and 160 recovered. These are agreement outcomes, with no claim about correctness.

| Payload summed across pairs | Full joint | Three distributions | Smaller / tied / larger |
|---|---:|---:|---:|
| Sparse byte fields | 1,032 B | 632 B | 22 / 0 / 1 |
| Bit packed | 540 B | 447 B | 9 / 5 / 9 |
| Bit packed, 18 smaller-model adapters | 289 B | 279 B | 5 / 5 / 8 |
| Bit packed, five larger-model adapters | 251 B | 168 B | 4 / 0 / 1 |

The packed reduction of 93 bytes (17.2%) is concentrated in the five larger-model adapters, which account for 83 bytes. The packed representation was larger on nine individual comparisons. The joint table answers more questions.

**Matched accounting.** Both layouts use the known number of examples and block length. Joint rows are two miss counts and their frequency. The three distributions share an axis with one miss count and three frequencies per occupied level. The minimum agreement maps to the maximum of the two miss counts. All its occupied levels already appear on the shared axis. Sparse byte fields use a one-byte miss count and the smallest whole-byte frequency width that can represent the roster count. Packed fields include two one-byte headers giving the observed maximum bit widths for coordinates and frequencies, separately per table. Rows are in increasing key order with zero padding at the front. Frequency sums delimit the payload on decoding. Every size comes from a round-tripped byte string.

**Sensitivity to repeated rosters.** Multiplying every observed frequency equally preserves support and creates no new evidence. We serialized the expanded frequencies directly, without exploiting a known common multiplier. The packed size advantage reverses as the frequency fields widen.

| Multiplicity | Sparse joint / three | Packed joint / three |
|---:|---:|---:|
| 1 | 1,032 / 632 B | 540 / 447 B |
| 16 | 1,376 / 1,106 B | 708 / 685 B |
| 256 | 1,376 / 1,106 B | 884 / 921 B |
| 65,536 | 1,720 / 1,580 B | 1,228 / 1,395 B |

Sizes exclude scope, roster, identity, signatures and transport framing. These are two explicit representations, with no optimal-compression or runtime claim. The mixed-length tests concern decision semantics. Byte comparisons use only the observed equal-length rosters.

## Reproduce

Run from this folder with Python 3.10+ beside [paired.py](../paired/paired.py). Input rows are validated using the existing paired reader. The calculation checks every interval on which the decisions are constant. Changes can occur only one ppm above an occupied level below 1,000,000. Checking 159 intervals across 23 pairs covers 23,000,023 pair–threshold combinations, including both endpoints. [sizes.json](sizes.json) reports results by zero-based input index.

~~~sh
python3 -B intersection.py > rerun.json
python3 -B -m unittest -v test_intersection
~~~

See [source and alignment limitations](../paired/README.md). The source measurements are © 2026 Edgar Uribe, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), from [Fair Merge](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e/exam). Added common-cutoff comparisons and storage measurements. Original code MIT.
