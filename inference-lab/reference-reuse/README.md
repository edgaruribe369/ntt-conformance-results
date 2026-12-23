# When Can a Router Reuse Its References?

Edgar Uribe · 22 December 2026 · [Working paper](Reference-Reuse.pdf) · [LaTeX source](paper/main.tex) · [Citation](../cite/Reference-Reuse.bib)

A worker can sometimes finish after one model evaluation. If an observer sees the number of evaluations, the worker may run extra branches to hide which group won. A rule that treats each request separately with a fixed reference table can equalize the single-request statistics while leaving different patterns across two requests.

## Three at a time

The [controller](triple.py) handles three requests together. It sees two groups and two legal amounts of work. For each block, give it three fresh, independent reference bits from each group. Each bit is 1 if a short execution would suffice, 0 if the long execution is required. The decisions are frozen before any padding.

```python
from triple import release

labels = "ABA"
live = [1, 0, 1]
out = release(labels, live, [1, 1, 0], [0, 1, 1])
assert all(y <= x for y, x in zip(out, live))
print(out)
```

A returned 0 directs the trusted worker to finish the long path. The example illustrates one invocation. In the model, every bit is drawn independently at its group's unknown rate. Only the three released bits are visible. The group pair is fixed and the labels within it are private. Reusing a bank on future batches, revealing references, observing time or inspecting branch identities would change these premises.

The baseline reserves one reference from each group for each slot. It retains the short path when the live request and the opposite reference are both short. Sections 7–9 prove the improvement in expectation, with the complete finite table for feasibility. Each policy has access to the same six references. Their memory traffic and controller costs may differ.

## What was measured

All 207,360 resampled decisions matched exhaustive scoring in the trained-router replay. The same 4,500 held-out source requests underlie these draws. The primary comparison saved 171 of 154,845 conditional evaluations (0.11%). An exploratory temperature-four comparison saved 5.05%. Two of the six primary seed and temperature combinations used more work. Temperature changes predictions. Sections 17–19 distinguish these counts from the analytic examples and explain what the measurement leaves out.

## Reproduce

Install the [parent requirements](../requirements.txt). Run [the combined suite](../verify.py) or use the commands below from this folder. These five tests require no external data or trained checkpoints beyond the included aggregate tables. The controller and its exact checker use only the Python standard library.

```sh
python3 -B check.py | cmp - check-results.json
python3 -B batch.py | cmp - batch-results.json
python3 -B finite.py | cmp - finite-results.json
python3 -B noise.py | cmp - noise-results.json
python3 -B router.py | cmp - router-results.json
```

| Program | Test |
| --- | --- |
| [check.py](check.py) | 116 transport plans, all ordered output polynomials, 160 upward-set inequalities and 4,096 sampler checks |
| [batch.py](batch.py) | Nine joint optima at equal short probabilities of 1/2, with exact primal and dual checks |
| [finite.py](finite.py) | 173 certified single-request optimization problems and the rank optimality region |
| [noise.py](noise.py) | 220 exact comparisons of partial-refresh calculations with direct joint probabilities |
| [router.py](router.py) | Numerical calculations over every pair of predicted families using the [earlier count tables](../count-privacy/frequencies.json) |
| [live.py](live.py) | Separate replay on trained routers with shared live inputs and executed extra branches |

To rerun the last experiment, follow the [training instructions](../two-round/README.md) for seeds 17, 41 and 79 in the sibling folder. Then run `python3 -B live.py | cmp - live-results.json` here. Numerics may differ after retraining on a different host. The [replay record](live-results.json) includes the paired simulation standard deviations and results by seed. Run `python3 -B plot.py` to regenerate the analytic figure.

The experiments use the in-scope CLINC150 splits of [Larson et al.](https://aclanthology.org/D19-1131/) under [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). Aggregate rates and resampled evaluation counts are derived from predictions. [MIT](LICENSE) covers original code. Manuscript and figure are separate works.
