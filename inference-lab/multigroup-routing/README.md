# Private Early Exits Across Many Groups

[Edgar Uribe](https://github.com/edgaruribe369) · 22 December 2026 · [Working paper](Many-Groups.pdf) · [Source](paper/main.tex) · [BibTeX](../cite/Many-Groups.bib) · [RIS](../cite/Many-Groups.ris)

A worker knows which of several families a request belongs to. A meter records the ordered sequence of short and long jobs. The worker may add work after the answer is fixed. Can the meter readings have the same joint distribution for every possible family sequence?

The theory requires independent observations, fresh references and matching short-path probabilities within each family. Only the binary work levels are covered. Timing, memory access, identities, request contents and returned values are outside the model.

## Main results

- Section 7 finds the optimal limiting number of early exits as the number of groups grows exponentially with the block size in a specified critical window.
- Sections 8–10 solve all balanced two- and three-request blocks. With n positions and G groups, balanced sampling uses n(G−1) fresh reference observations. Each group contributes n observations when live requests are included.
- Sections 11–15 study a full bank of nG references in addition to the live requests. They characterize all feasible symmetric pair targets and give two feasible triple rules. The full triple optimum is open here.
- In the primary ten-family replay, the triple comparison took 112,383 conditional evaluations for separate decisions, 102,465 for balanced decisions and 101,448 for full profile A. The reductions are 8.83% and 9.73%. All 144,000 resampled decisions across settings agreed with exhaustive scoring at the corresponding temperature. The experiment reused 4,500 distinct test examples across three trained small classifiers.
- Section 19 measures CPU control overhead separately on synthetic blocks. Section 20 shows why a reference population with different rates changes the privacy guarantee. The results establish no end-to-end latency or deployed privacy claim.

## Use a controller in a simulation

Run in this directory after installing the [parent dependencies](../requirements.txt). Labels are zero-based. Each reference row corresponds to one group. A one indicates a short execution. The output is a subset of actual short positions.

```python
import balanced

labels = (0, 1, 2)
live = (1, 0, 1)
refs = [[1, 0, 1], [1, 1, 1], [1, 0, 1]]
mask = balanced.release(labels, live, refs)
assert all(y <= x for y, x in zip(mask, live))
```

Supply a rectangular array of independent reference bits. The balanced implementation substitutes the live observation for the corresponding reference in its column. The general thinning implementation takes the first n minus the live count for each group's row. Both need the whole block. The default routines use system randomness. Seeded generators are for testing.

| Module | Purpose |
| --- | --- |
| [thinning.py](thinning.py) | Posterior thinning for arbitrary positive block lengths |
| [balanced.py](balanced.py) | Balanced optimum for two or three positions |
| [pair.py](pair.py) | Full pair rule. Pass `robust=True` for the worst-case retained-short ratio of Section 13. This ratio assumes matched rates. |
| [many.py](many.py) | Full triple rule with `profile='first'` or `profile='second'` for A or B |

## Reproduce the paper

Run `python3 -B verify.py` from [the parent directory](../README.md). Seven programs here check posterior probabilities, the limiting calculation, pair coefficients and optima, balanced laws, the finite triple proof, the full triple implementation and a split-population calculation. The archived JSON files record the outputs. Run `python3 -B plot.py` here to regenerate the two figures from the formulas and saved results.

For the separate model experiment follow the [training instructions](../two-round/README.md) through all three seeds. Run the following from this directory. The native timing run requires g++ on x86-64 Linux and uses a temporary build directory. Timings vary with the host.

```sh
python3 -B live.py > local-live.json
cmp local-live.json live-results.json
python3 -B native.py > local-native.json
```

[CLINC150](https://aclanthology.org/D19-1131/) by Larson et al. is used under [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). We use in-scope examples for training, resampling and aggregate measurements. Individual prompts and model weights are omitted. The [MIT license](LICENSE) covers the original code. The paper, LaTeX source and figures are separate works by Edgar Uribe.
