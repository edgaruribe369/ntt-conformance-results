# A merge can improve prediction distance and change more next tokens

Edgar Uribe

Secondary analysis of the [Fair Merge snapshot](https://github.com/edgaruribe369/fair-merge/tree/e5c11056bf6d8d142813033a959b435241abc10f) from 22 December 2026. It uses published measurements. No model was downloaded or run.

## What the records show

The column-wise bf16 merge gave smaller prediction KL than ordinary nearest rounding on 12 of 13 model/adapter pairs. It also changed fewer next-token decisions on 12 of 13. **Those two losses occurred on different pairs.**

| Pair | KL ratio to ordinary bf16 | Disagreements with the reference, ordinary → column-wise |
|---|---:|---:|
| [Santhosh-14146](https://github.com/edgaruribe369/fair-merge/blob/e5c11056bf6d8d142813033a959b435241abc10f/exam/results/Santhosh-14146--coalition-market-qwen2.5-grpo.json) | 1.516 | 34 → 31 |
| [makireddyvighnesh](https://github.com/edgaruribe369/fair-merge/blob/e5c11056bf6d8d142813033a959b435241abc10f/exam/results/makireddyvighnesh--Qwen2.5-1.5B-Instruct-telugu-translit-grpo.json) | 0.764 | 34 → 36 |

Each pair has 18,432 scored positions. These counts compare a prediction to the full-precision fine-tune at an existing position. They do not measure task accuracy or free-running sequence quality. Neither small count difference establishes practical significance. A publisher can separately specify thresholds for distributional drift and changed decisions, then sign a release record identifying the exact base, adapter, format, export path and evaluation policy.

## Paired comparisons

Each row reports column-wise bf16 KL divided by comparator KL. Lower is better. The median is over pairs, giving each equal weight.

| Comparator | Wins | Ties | Losses | Median ratio |
|---|---:|---:|---:|---:|
| Ordinary bf16 nearest | 12 | 0 | 1 | 0.198 |
| Random bf16, mean of three seeds | 13 | 0 | 0 | 0.440 |
| Better of the two bf16 methods on that pair, with hindsight | 12 | 0 | 1 | 0.490 |
| First-half choice of bf16 method, scored on second half | 12 | 0 | 1 | 0.433 |
| Ordinary fp16 nearest | 0 | 0 | 13 | 21.621 |

The median reduction against the better simple bf16 baseline was 51.0%. The result depends on the format constraint. Ordinary fp16 used the same nominal number of bits and had lower reported KL on every pair. A common bit width does not guarantee the same dynamic range or runtime compatibility. Very small KL estimates can be sensitive to arithmetic precision. The source highlights the Hooshaai result as near its measurement floor.

## Cohort and method

The [roster](https://github.com/edgaruribe369/fair-merge/blob/e5c11056bf6d8d142813033a959b435241abc10f/exam/adapters.json) contains 18 planned pairs. At the pin, all 12 gentle adapters and only one of six strong adapters had results. The practice adapter used during development is excluded. There are only four base model identifiers and seven pairs share one base. No assumption of independent model samples is warranted. This descriptive comparison gives no forecast for the five missing pairs.

The [original plan](https://github.com/edgaruribe369/fair-merge/blob/e5c11056bf6d8d142813033a959b435241abc10f/exam/MARKS.md) distinguishes the practice model from exam adapters. Development and exam evaluations used the same text collection. The published files contain scores without separate model-training records. The first-half diagnostic selects ordinary nearest or mean-random by lower KL on the first 48 rows for each pair, then compares to the column-wise merge on the other 48. Nearest was chosen eight times. The [collector](https://github.com/edgaruribe369/fair-merge/blob/e5c11056bf6d8d142813033a959b435241abc10f/exam/fair_exam.py) orders passages before conversations. This is a retrospective split across text types. New held-out prompts and fresh base models are still needed.

The current algorithm appears as `bf16 loud` in the records. The similarly named `bf16 fair` denotes an older variant. For each method we sum the third number of each per-text row and divide by the total positions to get KL per position. We sum the fourth number to get top-1 disagreements. For random rounding we average the three recorded seed scores. The best-of-two comparison takes the minimum after this averaging. Scores are retained at published precision. No per-token independence tests were performed.

## Reproduce offline

Use Python 3.10+ and an unmodified checkout or archive of the [pinned snapshot](https://github.com/edgaruribe369/fair-merge/tree/e5c11056bf6d8d142813033a959b435241abc10f). Point the script at the directory containing `exam/`.

```sh
python3 -B analyze.py /path/to/fair-merge > rerun.json
```

The script validates the roster and 14 JSON files against [snapshot-hashes.json](snapshot-hashes.json). It imports only the standard library. [results.json](results.json) includes all per-pair aggregates, missing entries, the gentle subset, metric directions and baseline choices. Byte hashes require original line endings.

Source measurements © 2026 Edgar Uribe, [Fair Merge](https://github.com/edgaruribe369/fair-merge/tree/e5c11056bf6d8d142813033a959b435241abc10f/exam/results), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [source notice](https://github.com/edgaruribe369/fair-merge/blob/e5c11056bf6d8d142813033a959b435241abc10f/NOTICE). Added paired ratios, split diagnostic and disagreement comparison. The standalone analysis code is MIT licensed.
