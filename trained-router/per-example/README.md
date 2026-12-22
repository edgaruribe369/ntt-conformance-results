# Which examples does the average hide?

Edgar Uribe · Product pilot · Python 3.12 · MIT code

All 13 published base and adapter pairs met an illustrative 99% **overall** next-token agreement target under ordinary bf16 rounding. Applying the same threshold separately to each 192-position text block revealed 153 below-target blocks out of 1,248. A column-wise bf16 merge reduced that count to 59. Relative to ordinary bf16 the number declined on nine pairs, tied on two and rose on two. Nearest fp16 performed best here when the runtime and numeric range permit it.

| Method | Pairs meeting overall target | Pairs meeting it in every block | Blocks with any change | Blocks below target | Changed decisions |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary bf16 | 13/13 | 1/13 | 488 | 153 | 724 |
| Column-wise bf16 | 13/13 | 2/13 | 320 | 59 | 392 |
| Ordinary fp16 | 13/13 | 12/13 | 57 | 1 | 58 |

Each method uses 239,616 scored positions across the same 13 pairs. At 99% agreement, a block of 192 positions permits one changed decision and a pooled set of 18,432 permits 184. A strict per-example rule penalizes shorter examples. Use a prespecified length policy. The stronger rule can be too conservative for ordinary language generation.

**Interpretation.** A publisher can compare both summaries before approving a merge. These are retrospective, teacher-forced comparisons on existing data. They measure fidelity to a reference. Changed predictions can be harmless or beneficial. They do not establish outages, security vulnerabilities, task failures or improvements in generated answers. A business case needs domain outcomes and an explicit cost of false holds. The dataset has only four base models, repeated texts and 13 of 18 planned pairs. No population inference is implied.

## Pilot a new export

Use this branch with the sibling [prediction gate](../gate-cli/) present. It defines the three JSONL formats, including an independent roster. Set a consistent example ID for each group of positions. Inputs must be sorted. Run from the trained-router directory.

~~~sh
python3 -B per-example/segments.py --reference reference.jsonl --candidate candidate.jsonl \
  --roster roster.jsonl --expected-rows 18432 --evaluation-id heldout-v1 \
  --tokenizer-id tokens-v3 --policy overall
~~~

The command always reports both decisions and emits no example IDs or prompt contents. The selected policy controls the exit status. Use `--policy overall` in shadow trials. Use `--policy every-example` only if that condition is part of a predeclared contract. Exit 0 meets the selected requirement, 1 falls below it, 2 indicates invalid inputs and 3 indicates insufficient observations. The default minimum of 4,096 applies to the total, with no per-example minimum. A short group can change the result. Trust and log-handling limits match the [local pilot](../gate-cli/).

## Reproduce the retrospective comparison

From the trained-router directory use the same [pinned checkout and attribution](../fair-report/) as the companion paper. The source supplies counts per text. We apply the count rule directly to these records. The CLI alignment tests use synthetic JSONL inputs. No missing token IDs were invented.

~~~sh
python3 -B per-example/adapter_replay.py /path/to/fair-merge > local-summary.json
python3 -B -m unittest discover -s per-example -v
~~~

[Per-pair summary](adapter-summary.json) · [Source snapshot](https://github.com/edgaruribe369/fair-merge/tree/e5c11056bf6d8d142813033a959b435241abc10f)

Source measurements © 2026 Edgar Uribe, [Fair Merge](https://github.com/edgaruribe369/fair-merge/tree/e5c11056bf6d8d142813033a959b435241abc10f/exam/results), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Added pooled and per-block acceptance, block counts and worst-block agreement. See the [original notice](https://github.com/edgaruribe369/fair-merge/blob/e5c11056bf6d8d142813033a959b435241abc10f/NOTICE).
