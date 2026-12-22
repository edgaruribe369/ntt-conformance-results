# How many texts newly fall below a rollout threshold?

Edgar Uribe

On the Qwen3-0.6B credit-fr adapter, each bf16 merge put **13 of 96** texts below 99% agreement with the unrounded reference. Nine formerly passing texts fell below the target and nine recovered. An unchanged total missed both changes.

## Replay the recorded comparison

From this directory, use Python 3.10 or later. The tool uses the standard library and works offline.

```sh
python3 -B paired.py assess
python3 -B paired.py assess profiles.json --minimum-ppm 990000 --max-newly-failing 0
python3 -B -m unittest discover -v
```

The first command prints the [recorded report](summary.json) for all 23 pairs. The second returns **1** with `HOLD` because at least one pair exceeds the cap. The cap applies independently to each base and adapter. Recoveries never offset newly failing texts. Exit **0** means `REPORT` without a cap or `WITHIN_CAP` if all pairs meet it. Invalid input returns **2**. A pair can meet the cap while many texts already fail. Check absolute performance separately.

| Cohort | Pairs | Text blocks | Below, ordinary bf16 | Below, column-wise bf16 | Newly below | Recovered | Possible new from margins alone |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small | 18 | 1,728 | 231 | 129 | 41 | 143 | 3–129 |
| Qwen4 | 5 | 260 | 182 | 176 | 11 | 17 | 2–26 |

At 990,000 ppm, 13 small pairs and three Qwen4 pairs had at least one newly failing text. Eight small and two Qwen4 pairs had **fewer failures overall while introducing new failures**. Each observation is one adapter–text combination. Texts recur across adapters. The cohorts use different corpora and should be interpreted separately.

## Count from a joint histogram

For your own data, align the same scored positions using stable text identifiers, a common reference, tokenizer and evaluation protocol. Before aggregation check for missing, duplicated or misaligned inputs. Each cell in [profiles.json](profiles.json) records **[number of positions, baseline misses, candidate misses, frequency]**, where a miss means disagreement with the reference's top token at that position. Here two texts go from one miss to two across 100 positions and one goes the opposite way.

```json
{"schema":"paired-agreement-v1","pairs":[
  {"cohort":"demo","base":"base","adapter":"one","cells":[[100,1,2,2],[100,2,1,1]]}
]}
```

Use a UTF-8 JSON file up to 16 MiB with the exact fields above. Supply a nonempty list of unique cohort/base/adapter triples. Use trimmed printable labels of 1–256 characters, nonempty cell lists and one frequency per distinct first three values. Lengths, frequencies and per-pair total frequencies must be positive integers up to 2,147,483,647. Each miss count must be an integer from zero through the length.

Let $M=10^6$. With length $n$, baseline misses $x$ and candidate misses $y$, write $a=\lfloor M(n-x)/n\rfloor$ and $b=\lfloor M(n-y)/n\rfloor$. Passing means agreement **at least** the integer threshold $t$ in $[0,M]$. This flooring gives the exact integer-cutoff decision. With frequencies $f$,

$$
R(t)=\sum f\,\mathbf{1}\{b<t\le a\},\qquad
G(t)=\sum f\,\mathbf{1}\{a<t\le b\}.
$$

Here $R$ counts newly failing texts and $G$ counts recoveries. In a fixed adapter and length stratum of size $N$, let $A,B$ count baseline and candidate failures. Then $B-A=R-G$. If we keep only the margins, the sharp range is

$$
\max(0,B-A)\le R\le \min(B,N-A).
$$

The $B$ candidate failures overlap between $\max(0,A+B-N)$ and $\min(A,B)$ baseline failures. Placing them with least or greatest overlap attains the endpoints. Subtract overlap from $B$ and sum bounds over strata. These ranges describe the possible pairings at one cutoff. They are not confidence intervals.

Every downward change crosses exactly $a-b$ integer cutoffs when $a>b$. Thus the two areas, in text × ppm, are

$$
\sum_{t=0}^{M}R(t)=\sum f\max(a-b,0),\qquad
\sum_{t=0}^{M}G(t)=\sum f\max(b-a,0).
$$

Their sum is $\sum f|a-b|$. The report gives both areas regardless of the selected cutoff. A single scan of the occupied cells suffices. The tests enumerate all paired binary outcomes for one through six texts and independently check the area formula across all 1,000,001 cutoffs on a mixed-length example.

## Source and limits

To reproduce the histogram, use a separate [Fair Merge checkout at e53bcd4](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e).

```sh
python3 -B paired.py build /path/to/fair-merge > local-profiles.json
cmp profiles.json local-profiles.json
python3 -B paired.py assess local-profiles.json > local-summary.json
cmp summary.json local-summary.json
```

The [cohort reader](../cohorts.py) checks [24 file hashes](../published-sha256.json). The build verifies the planned roster and uses the fourth statistic in each row. The [small-model loop](https://github.com/edgaruribe369/fair-merge/blob/e53bcd42782d0595d01eac2cd629a3789c4d347e/exam/fair_exam.py#L69-L75) compares `bf16 nearest` with `bf16 loud` on 96 blocks of 192 positions per pair. The [Qwen4 loop](https://github.com/edgaruribe369/fair-merge/blob/e53bcd42782d0595d01eac2cd629a3789c4d347e/exam/qwen4/newer_merge.py#L55-L63) compares `usual` with `loud` on 52 blocks of 240 positions per pair. Both methods share the same evaluation loop within each comparison. Matching uses row order. The second statistic must agree exactly across original, baseline and candidate and be unique within each pair. The recorded rows lack explicit text IDs, so this check supports alignment without proving text identity.

This is a secondary analysis of recorded predictions. Agreement does not establish task correctness, production impact or causation. A histogram cannot identify affected texts, recover the changed token positions, prove a complete roster or authenticate the inputs. Keep a separate ID-indexed record for review. The CLI validates structure and arithmetic only.

Original software and documentation © 2026 Edgar Uribe, [MIT](LICENSE). Fair Merge measurements © 2026 Edgar Uribe, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [source notice](https://github.com/edgaruribe369/fair-merge/blob/e53bcd42782d0595d01eac2cd629a3789c4d347e/NOTICE). The JSON files regroup those measurements into joint counts and threshold summaries.
