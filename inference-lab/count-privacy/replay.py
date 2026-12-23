# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Replay one bounded count channel using the public Two Rounds classifier.

In the sibling two-round directory run python3 -B fetch_data.py, then
python3 -B train.py SEED for SEED in 17, 41, 79. Return here and run
python3 -B replay.py | cmp - replay-results.json
The --source option selects a different copy of that trusted code and its data.

No live tool or service is invoked. Each example in a complete block is used
once as a focal request. Reusing a block for all focal requests verifies its
marginals. This is not a claim about joint privacy for releases from a block.
"""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.special import softmax

GROUPS, LABELS, BATCH = 10, 15, 64
SHUFFLE = 20261222


def check(ok, label):
    if not ok:
        raise ValueError(label)


def histogram(a):
    check(np.all((1 <= a) & (a <= GROUPS)), "count outside 1..10")
    return np.bincount(a, minlength=GROUPS+1)[1:].tolist()


def serial(model, params, tokens, temperature):
    """Evaluate only the heads requested at each sequential step."""
    n = len(tokens)
    root = model.head(params, tokens, np.zeros(n, dtype=int))[0][:, :GROUPS]
    p = softmax(root / temperature, axis=1)
    order = np.argsort(-p, axis=1, kind="stable")
    value = np.full(n, -np.inf)
    label = np.full(n, -1, dtype=int)
    x = np.zeros(n, dtype=int)
    active = np.arange(n)
    for rank in range(GROUPS):
        g = order[active, rank]
        keep = p[active, g] >= value[active] - 1e-13
        active, g = active[keep], g[keep]
        if not len(active):
            break
        logits = model.head(params, tokens[active], g + 1)[0]
        q = softmax(logits / temperature, axis=1)
        a = q.argmax(1)
        score = p[active, g] * q[np.arange(len(g)), a]
        candidate = LABELS * g + a
        wins = ((score > value[active]) |
                ((score == value[active]) & (candidate < label[active])))
        value[active[wins]] = score[wins]
        label[active[wins]] = candidate[wins]
        x[active] += 1
    check(np.all(label >= 0), "missing prediction")
    return label, x, order, p, value


def couple(groups, x, seed, temperature):
    """Stratify without replacement. An independent shuffle breaks count ties."""
    split, ties = [np.random.default_rng(s) for s in
                   np.random.SeedSequence([SHUFFLE, seed, temperature]).spawn(2)]
    strata = [split.permutation(np.flatnonzero(groups == g)) for g in range(GROUPS)]
    blocks = min(map(len, strata)) // BATCH
    check(blocks > 0, "empty balanced sample")
    used = np.zeros(len(x), dtype=bool)
    y = x.copy()
    records = []
    for b in range(blocks):
        block = np.stack([ids[b*BATCH:(b+1)*BATCH] for ids in strata])
        check(len(np.unique(block)) == block.size and not used[block].any(),
              "rows overlap within or between blocks")
        used[block] = True
        by_rank = []
        for ids in block:
            ids = ties.permutation(ids)
            by_rank.append(ids[np.argsort(x[ids], kind="stable")])
        ranked = np.stack(by_rank)
        target = x[ranked].max(0)
        y[ranked] = target
        check(np.all(y[block] >= x[block]), "downward assignment")
        check(all(histogram(y[ids]) == histogram(target) for ids in block),
              "different released count histograms")
        records.append(dict(x=histogram(x[block].ravel()), y_per_group=histogram(target)))
    for g, ids in enumerate(strata):
        check(np.all(used[ids[:blocks*BATCH]]) and not used[ids[blocks*BATCH:]].any(),
              "wrong holdout")
    return y, used, records


def run(model, params, tokens, seed, temperature):
    label, x, order, p, best = serial(model, params, tokens, temperature)
    g = label // LABELS
    y, used, records = couple(g, x, seed, temperature)
    actual = x.copy()
    frozen = label.copy()
    # Evaluate additional heads for each request up to its assigned count.
    # Their scores are checked but cannot influence the frozen decision.
    for rank in range(GROUPS):
        ids = np.flatnonzero(used & (x <= rank) & (rank < y))
        if not len(ids):
            continue
        check(np.all(actual[ids] == rank), "wrong extra head")
        j = order[ids, rank]
        logits = model.head(params, tokens[ids], j + 1)[0]
        q = softmax(logits / temperature, axis=1)
        check(np.all(p[ids, j] * q.max(1) < best[ids]), "unsound stop")
        actual[ids] += 1
    check(np.array_equal(actual, y), "count mismatch")
    check(np.all(actual[~used] == x[~used]), "padded held-out row")
    # Separate full scoring pass. This audit work is excluded from X and Y.
    roots, leaves = model.inference(params, tokens)
    prob = softmax(roots / temperature, axis=1)
    joint = prob[:, :, None] * softmax(leaves / temperature, axis=2)
    reference = joint.reshape(len(tokens), -1).argmax(1)
    certificate = (prob >= joint.max((1, 2))[:, None] - 1e-13).sum(1)
    check(np.array_equal(frozen, reference) and np.array_equal(label, reference),
          "exhaustive decision mismatch")
    check(np.array_equal(x, certificate), "serial count mismatch")
    by_group = lambda mask: np.bincount(g[mask], minlength=GROUPS).tolist()
    return dict(seed=seed, temperature=temperature, requests=len(x),
                serial_heads_all=int(x.sum()), x_all=histogram(x),
                all_decisions_equal=int((frozen == reference).sum()),
                groups_all=by_group(slice(None)), blocks=len(records),
                padded_sample=int(used.sum()), remainder=int((~used).sum()),
                remainder_by_group=by_group(~used), x_remainder=histogram(x[~used]),
                serial_heads_sample=int(x[used].sum()),
                evaluated_heads_sample=int(actual[used].sum()),
                dummy_heads=int((actual-x).sum()), rows_with_dummies=int((actual>x).sum()),
                x_sample=histogram(x[used]), y_sample=histogram(actual[used]),
                identical_group_histograms=True, disjoint_within_run=True,
                block_histograms=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path,
                        default=Path(__file__).resolve().parent.parent / "two-round")
    directory = parser.parse_args().source.resolve()
    spec = spec_from_file_location("router_train", directory / "train.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    (_, _, (tokens, _)), vocab = module.dataset()
    check(tokens.shape == (4500, 36), "unexpected test set")
    runs = []
    for seed in (17, 41, 79):
        with np.load(directory / f"run-{seed}.npz", allow_pickle=False) as data:
            params = tuple(data[k] for k in ("E", "Q", "W", "B"))
        check(params[0].shape == (vocab, 64), "embedding shape")
        for temperature in (1, 2):
            runs.append(run(module, params, tokens, seed, temperature))
    keys = ("requests", "all_decisions_equal", "serial_heads_all", "blocks",
            "padded_sample", "remainder", "serial_heads_sample",
            "evaluated_heads_sample", "dummy_heads", "rows_with_dummies")
    totals = {str(t): {k: sum(r[k] for r in runs if r["temperature"] == t)
                      for k in keys} for t in (1, 2)}
    return dict(scope="One row per seed, temperature and test request. Same test inputs reused. "
                      "Groups use the predicted winning domain. Histogram bins run from 1 to 10. "
                      "Counts exclude root and separate exhaustive audit. No timing or joint privacy claim.",
                block_per_group=BATCH, shuffle_seed=SHUFFLE,
                group_order=list(module.read("domains.json")), totals=totals, runs=runs)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
