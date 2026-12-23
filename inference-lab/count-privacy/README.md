# Private Counts for Early-Exit Routers

Edgar Uribe · 22 December 2026 · [Working paper](Count-Privacy.pdf) · [LaTeX source](paper/main.tex) · [Cite](../cite/Count-Privacy.bib)

A router can choose a tool after evaluating only a few branches. If the observer sees how many branches ran, that count can say something about the winning tool family. A trusted worker can add evaluations after freezing the answer. How little extra work suffices to equalize the count distributions?

## What changes for two requests?

Take two groups with sorted counts (1, 1, 3) and (1, 2, 2). For a single request the rankwise maximum (1, 2, 3) is optimal in the model. For a pair with private group labels, optimizing separately at each count threshold suggests a lower bound of 4 total evaluations on average. No single rule achieves all those threshold optima together. The true minimum is 37/9. Sections 7–10 derive the gap and its worst-case scale.

Run this example from this directory. The function returns one feasible padded pair. The general construction need not attain the two-request optimum.

```python
from padding import shape
print(shape([[1, 1, 3], [1, 2, 2]], [0, 1]))
```

Each group supplies the same number of observations. In each list put that group's live counts first, in arrival order. Supply the remaining fresh references from the same conditional law. Labels are zero-based and in global arrival order. Use the same-group option only when the problem excludes mixed labels in advance. See [padding.py](padding.py) for the interface.

## Reproduce the checks

Install the [parent requirements](../requirements.txt). The following checks need no network, training data or weights. The parent [verification script](../verify.py) also supports floating-point tolerance.

```sh
python3 -B costs.py | cmp - costs-results.json
python3 -B pairs.py | cmp - pairs-results.json
python3 -B transcript.py | cmp - transcript-results.json
```

| Check | What it compares |
| --- | --- |
| [Cost curves](costs.py) | Two evaluations of the binomial formula on the archived [count tables](frequencies.json), plus fixed calibration and blind baselines |
| [Ordered pairs](pairs.py) | Rational optimality certificates for 1,250 configurations and 77 comparisons against a direct transport formulation |
| [Longer batches](transcript.py) | Exhaustive path and label checks in small cases and 720 simulation trials |

Run `python3 -B plot.py` to regenerate the figure.

## Repeat the application

This uses the small attention classifiers in [Two Rounds to Route a Request](../two-round/). The following commands start here. Skip retrieval and training if the data and checkpoints are already present. Only the retrieval step needs a network connection.

```sh
cd ../two-round
python3 -B fetch_data.py
for seed in 17 41 79
do
  python3 -B train.py "$seed"
done
cd ../count-privacy
python3 -B aggregate.py | cmp - frequencies.json
python3 -B replay.py | cmp - replay-results.json
```

The [replay](replay.py) executes the additional branches. All 27,000 decisions matched exhaustive scoring across three seeds and two temperatures on the same 4,500 test inputs. At temperature 1 the balanced blocks used 11,520 of 13,500 seed–request pairs. Matching histograms over ten predicted groups took 12,320 conditional evaluations, up from 11,708. Read [the full results](replay-results.json) for exclusions and the temperature check. Training numerics can vary across hosts.

Privacy here concerns only the released count vector under the sampling and visibility assumptions of Section 2. The balanced replay checks empirical histograms. It does not validate a live service. Reference collection, waiting time, branch identities, timing, other logs and reuse across batches all require separate analysis.

We aggregate results derived from the CLINC150 in-scope splits of [Larson et al.](https://aclanthology.org/D19-1131/), [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). The pinned source and preprocessing are in the [training instructions](../two-round/README.md). [MIT](LICENSE) covers the original code. The manuscript and figure are separate works.
