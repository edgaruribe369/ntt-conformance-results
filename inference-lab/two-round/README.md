# Two Rounds to Route a Request

Edgar Uribe · 22 December 2026 · [Working paper](Two-Rounds.pdf) · [LaTeX source](paper/main.tex)

A small classifier chooses among 150 actions. It first scores 10 families, then 15 actions per family. Where the best family's root probability exceeds the runner-up's by a factor greater than 15, querying only that family suffices. The general mathematical question is how to allocate queries when more than one family is plausible.

| Script | Result |
| --- | --- |
| [four.py](four.py) | Both sides of the four-head game, including every possible first batch |
| [suffix.py](suffix.py) | Exact two-round law and rational sampling. Call `solve(10)` to get the value and the distribution |
| [rounds.py](rounds.py) | Flow LP, dynamic dual check, assignment LP and balanced blocks |
| [transition.py](transition.py) | Sharp change near two ranks per round and 331 finite mixtures |
| [aliases.py](aliases.py) | Exact offline tests for repeated labels and the vertex-cover construction |

These five programs run without the training set via [the parent test command](../README.md). Use the reverse suffix solver for two rounds at large H. The separate LP in `route.py` enumerates subsets for verification at small H.

## Repeat the classifier experiment

Use the parent requirements. Run from this directory. Only `fetch_data.py` accesses the network. It retrieves the unmodified upstream JSON files at [CLINC revision 828f8093](https://github.com/clinc/oos-eval/tree/828f8093932c8fe6ca7936c3d2e52903b1c523de/data) and checks their Git blob identifiers. The same files can be supplied directly in `data/`. Credit [Larson et al., 2019](https://aclanthology.org/D19-1131/), [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). We tokenize and train on the in-scope splits. No raw text is distributed.

```sh
python3 -B fetch_data.py
for seed in 17 41 79
do
  python3 -B train.py "$seed"
done
python3 -B evaluate.py > local-evaluation.json
python3 -B bench.py > local-controller.json
python3 -B kernel.py > local-numpy.json
python3 -B compiled.py > local-native.json
```

Training writes local `run-*.npz` archives. The C++ test compiles the bundled source locally and requires g++ with C++17. Use the archived [evaluation](results.json), [general controller timings](timing.json), [specialized NumPy timings](paired.json) and [C++ timings](native.json) for comparison. To regenerate the paper figure from the archived JSON, run `python3 -B plot.py`. It writes `paper/figure.pdf`.

The checkpoints were selected by validation loss. Seeds reuse the same 4,500 test requests. Model predictions can differ with training numerics. Exact router agreement is checked within each run. Runtime depends on host load and compiler. Tests covered small CPU classifiers, with no generative model, GPU, real-world tool execution or end-to-end service benchmark.

MIT covers [the original code](LICENSE). The paper and its figure are separate works.
