# Checkpointing Under Deadlines and Write Budgets

Edgar Uribe · 23 December 2026 · Working paper pending review

[21-page PDF](main.pdf) · [LaTeX](main.tex) · [Literature and scope](../PRIOR-WORK-5.md) · [Collection](../README.md)

How should a training or scientific job spend its remaining reservation when every attempted save is charged? We compare a fixed plan with an adaptive plan that can change after any restart. Separate calculations ask for guaranteed completion with a bounded number of interruptions, and the best completion probability compatible with such a guarantee.

The model has synchronous saves, immediate detection, restart from the most recent durable state, and no additional interruptions during recovery. A failure during useful work spends time. A failure during a save also consumes a write admission. Final completion needs no save. The paper treats the independent slot model, an upper bound on every conditional slot hazard, and a worst-case interruption count separately.

## Run the experiments

Python 3.11 or later, standard library only. Run with assertions enabled from this directory.

```sh
python3 -B audit.py -v
python3 -B study.py --check
```

Eleven tests include an independent slot-level dynamic program, enumeration of small schedules and failure sequences, a calculation with random recovery lengths, and finite checks on the reserve coefficients. The second command recomputes all 1,701 numerical rows and both LaTeX vector figures. To regenerate the CSVs and drawings, omit `--check`. Build the article with `tectonic main.tex`.

## Query a plan at restart

The default [model](replay.py) has 90 units of work, two slots per save, three per restoration and hazard 1/96 in each exposed slot. Each slot represents two minutes. The following calculates the optimum for 228 minutes with eight write tokens. At a fresh restart `n` is remaining useful work, `s` is remaining time minus that work, and `b` is remaining tokens. Index order is **b, s, n**.

```python
from fractions import Fraction
from replay import Model, adaptive, trace

m = Model()
v, first = adaptive(m, 24, 8)
probability = Fraction(v[8][24][90], m.Q**114)
print(float(probability))                  # about 0.750693
print(trace(m, first, 90, 24, 8))          # (18, 16, 14, 12, 10, 8, 6, 6)

# Failure in the fourth computation slot, then three recovery slots.
# No checkpoint committed, no write started, 24 - 4 - 3 = 17 slack slots.
print(first[8][17][90])                    # 12
print(trace(m, first, 90, 17, 8))          # (12, 10, 8, 6, 4, 50)
```

The trace is the sequence of useful work lengths if no further interruption occurs. Use the first move and look up the next state after any failure. A move equal to all remaining work finishes directly. At a successful save after k useful slots, subtract k from work, the save time from slack and one from the token count. After a failed attempt subtract elapsed active slots since the last commit plus recovery from slack. Charge a token only if writing started. Negative slack means the deadline is unreachable.

## Numerical exhibits

| File | Rows | Contents |
|---|---:|---|
| [frontier.csv](frontier.csv) | 549 | Fixed, free-retry and adaptive probabilities, chosen schedules and expected attempts |
| [targets.csv](targets.csv) | 54 | First reservation meeting each probability target, blank beyond the grid |
| [reserve.csv](reserve.csv) | 85 | Additional slots needed for a worst-case interruption count |
| [guarded.csv](guarded.csv) | 315 | Probability cost of also requiring guaranteed recovery |
| [shift.csv](shift.csv) | 240 | The frozen controller evaluated at different interruption rates |
| [timing.csv](timing.csv) | 108 | Reoptimized schedules for changed save and restore times |
| [limits.csv](limits.csv) | 100 | Adaptive and fixed leading coefficients with unrestricted writes |
| [search.csv](search.csv) | 9 | Count of work partitions and reduced candidate lists |
| [tail.csv](tail.csv) | 195 | Small instances contrasting terminal and saved segments |
| [restart.csv](restart.csv) | 46 | What the feedback policy does after recovery |

Durations other than fields explicitly in minutes use slots. Entries ending in `_pp` are percentage points. Read `fixed_num`, `adaptive_num`, `guarded_num`, `numerator` and `denominator` as arbitrary-size integers or text. Ratios to the corresponding denominator retain the exact probability. The main recursion scales by the hazard denominator raised to the number of remaining time slots. The decimals facilitate display.

## Interpreting the application

The modeled increase from 61.17% to 75.07% is specific to the stated workload. A six-minute longer recovery lowers the adaptive optimum to 66.44%. The [Llama 3 report](https://arxiv.org/abs/2407.21783), [TrainMover](https://www.usenix.org/conference/osdi26/presentation/lao) and [Google Cloud engineering report](https://cloud.google.com/blog/products/ai-machine-learning/using-multi-tier-checkpointing-for-large-ai-training-jobs) supply scales from different systems. An observed mean interval between failures cannot justify a conditional hazard ceiling. The input values are scenarios and no live cluster experiment is claimed.

ChatGPT assisted with literature, proofs, code and drafting. Independent review and deployment-specific measurements remain necessary.
