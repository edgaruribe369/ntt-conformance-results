# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Recheck trained exports with an independent integer code search and byte reader.

From the experiment root, run
python3 -B contrast-review/test_export.py MODEL_DIR [--corpus INPUT_TXT]
"""
import argparse
from itertools import combinations, product
import json
from math import isclose
from pathlib import Path
from struct import unpack_from
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if not (ROOT / "contrast.py").is_file():
    ROOT = ROOT / "trained-router"
sys.path.insert(0, str(ROOT))
import contrast


def oracle(col, step, limit):
    """Enumerate every floor/ceiling combination, including non-threshold ones.

    The rounding argument in PROOF.md guarantees that a normalized optimum is
    present. Evaluate pairwise errors in exact common integer units.
    """
    ratios = [float(v).as_integer_ratio() for v in (*col, step)]
    scale = max(d for _, d in ratios)
    *x, s = [v*(scale//d) for v, d in ratios]
    lo = min(x)
    opts = []
    for v in x:
        q, rem = divmod(v-lo, s)
        opts.append((q, q+1) if rem else (q,))
    if max(x)-lo > limit*s:
        raise AssertionError("scale too small")
    def cost(q):
        return sum(((x[i]-x[j])-s*(q[i]-q[j]))**2
                   for i, j in combinations(range(len(x)), 2))
    best = min(product(*opts), key=lambda q: (cost(q), q))
    return best, cost(best)/(len(x)*scale*scale)


def check_export(w, b, report):
    raw = contrast.serialize(w, b, "contrast")
    if len(raw) != 4+6*64*b//8 or len(raw) != report["bytes"]:
        raise AssertionError("incorrect payload size")
    step, = unpack_from("<f", raw)
    limit = 2**b-1
    # Read each unsigned code in row-major order from a big-endian bit stream.
    value = int.from_bytes(raw[4:], "big")
    codes = [(value >> (k*b)) & limit for k in reversed(range(6*64))]
    ideal = 0.
    for j in range(64):
        expected, sse = oracle(w[:, j], step, limit)
        if expected != tuple(codes[j::64]):
            raise AssertionError(("suboptimal or different tied code", j))
        ideal += sse
    loaded = np.array([(v-limit/2)*step for v in codes], dtype="f").reshape(6, 64)
    if not np.array_equal(loaded, contrast.restore(raw, b, "contrast")):
        raise AssertionError("decode mismatch")
    diff = w.astype("d") - loaded.astype("d")
    actual = sum(np.square(diff[i]-diff[j]).sum() for i, j in combinations(range(6), 2))/6
    if not isclose(actual, report["sse"], rel_tol=1e-12):
        raise AssertionError("reported projected error mismatch")
    return loaded, abs(float(actual)/ideal - 1) if ideal else 0.


def predictions(h, experts, w):
    logits = h @ w.T
    ix = np.argsort(-logits, axis=1, kind="stable")[:, :2]
    a = np.arange(len(h))
    i, j = ix.T
    p = (1+np.exp(logits[a, j]-logits[a, i]))**(-1)
    z = (p[:, None]*experts[a, i]+(1-p[:, None])*experts[a, j]).astype("d")
    z -= z.max(axis=1, keepdims=True)
    return np.sort(ix, axis=1), z - np.log(np.exp(z).sum(1, keepdims=True))


def score(model, tokens, loaded, row):
    n, offset = 16384, 1083000
    window = np.lib.stride_tricks.sliding_window_view(tokens[offset:offset+n+16], 17)
    x = model["emb"][window[:, :16]].reshape(n, -1)
    h = np.tanh(x @ model["hidden"] + model["bias"])
    experts = (h @ model["expert"]).reshape(n, 6, 65)
    ref_route, ref_lp = predictions(h, experts, model["router"])
    for label, w in (("row", contrast.restore(contrast.serialize(model["router"], 6, "row"),
                                             6, "row")), ("contrast", loaded)):
        route, lp = predictions(h, experts, w)
        count = int((route != ref_route).any(axis=1).sum())
        kl = float((np.exp(ref_lp)*(ref_lp-lp)).sum()/n)
        expected = row["6"][label]
        if count != expected["changed_route"] or not isclose(kl, expected["kl"],
                                                            rel_tol=2e-5, abs_tol=1e-11):
            raise AssertionError((row["seed"], label, count, kl, expected["changed_route"],
                                  expected["kl"]))


def verify(models, corpus=None):
    rows = json.loads((ROOT/"contrast.json").read_text())["results"]
    if [row["seed"] for row in rows] != list(range(401, 413)):
        raise AssertionError("unexpected training seeds")
    if corpus:
        tokens = np.unique(np.frombuffer(corpus.read_bytes(), "u1"), return_inverse=True)[1]
    worst = 0.
    for row in rows:
        with np.load(models/f"{row['seed']}.npz", allow_pickle=False) as f:
            model = dict(f)
        for b in (4, 6):
            loaded, delta = check_export(model["router"], b, row[str(b)]["contrast"])
            worst = max(worst, delta)
        if corpus:
            score(model, tokens, loaded, row)
    return dict(seeds=len(rows), columns=len(rows)*64*2, exports=2*len(rows),
                max_relative_fp32_sse_difference=worst, six_bit_replays=2*len(rows) if corpus else 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", type=Path)
    parser.add_argument("--corpus", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.models, args.corpus), indent=2))
