# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent forward pass for the frozen top-two router study.

Only the finite-difference check calls the submitted training implementation.
Supply a trusted study source directory containing train.py and results.json.
"""
import argparse
from hashlib import sha256
import importlib.util
from itertools import product
import json
from pathlib import Path

import numpy as np


CORPUS = "86c4e6aa9db7c042ec79f339dcb96d42b0075e16b8fc2e86bf0ca57e2dc565ed"
COUNTS = ("changed_route", "next_disagree", "next_disagree_same_route", "correct",
          "same_route_vote_gt_1pct")
CHOICES = [bits for bits in product((4, 6, 8), repeat=6) if sum(bits) == 36]


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def sample(blob, start, size):
    lookup = {c: j for j, c in enumerate(sorted(set(blob)))}
    chunk = [lookup[c] for c in blob[start:start+size+16]]
    return np.array([chunk[i:i+16] for i in range(size)]), np.array(chunk[16:])


def state(w, x):
    emb = w["emb"][x]
    h = np.tanh(w["bias"] + np.einsum("btf,tfd->bd", emb,
                w["hidden"].reshape(16, 16, 64), optimize=True))
    experts = np.einsum("bd,dec->bec", h, w["expert"].reshape(64, 6, 65), optimize=True)
    return h, experts


def quantize(router, widths):
    # Round and reconstruct directly without using the original wire codec.
    result = router.copy()
    for i, bits in enumerate(widths):
        limit = (1 << (bits-1)) - 1
        peak = float(max(abs(router[i])))
        scale = float(np.float32(peak / limit)) if peak else 1.
        result[i] = [float(np.float32(round(float(v) / scale) * scale)) for v in router[i]]
    return result


def forward(hidden, experts, router):
    score = np.einsum("bd,ed->be", hidden, router)
    ix = np.arange(len(hidden))
    first = score.argmax(1)
    high = score[ix, first].copy()
    score[ix, first] = -np.inf
    second = score.argmax(1)
    relative = np.exp(score[ix, second] - high)
    logits = (experts[ix, first] + relative[:, None] * experts[ix, second]) / (1 + relative[:, None])
    normalizer = np.logaddexp.reduce(logits, axis=1)
    return dict(route=(1 << first) | (1 << second), first=first, top=logits.argmax(1),
                logp=logits-normalizer[:, None], vote=np.where(first < second, 1., relative)/(1+relative))


def metrics(ref, obs, truth):
    same = ref["route"] == obs["route"]
    diff = ref["top"] != obs["top"]
    kl = np.sum(np.exp(ref["logp"]) * (ref["logp"] - obs["logp"]), axis=1)
    return dict(changed_route=int((~same).sum()), next_disagree=int(diff.sum()),
                next_disagree_same_route=int((same & diff).sum()),
                correct=int((truth == obs["top"]).sum()),
                same_route_vote_gt_1pct=int((same & (abs(obs["vote"] - ref["vote"]) > .01)).sum()),
                kl=float(kl.mean()), nll_nats=float(-obs["logp"][np.arange(len(truth)), truth].mean()))


def matched(ref, uniform, route):
    common = (uniform["route"] == ref["route"]) & (route["route"] == ref["route"])
    u = uniform["top"] != ref["top"]
    r = route["top"] != ref["top"]
    out = {"n": int(common.sum())}
    for label, event in (("both_disagree", r & u), ("route_only", r & ~u),
                         ("uniform6_only", u & ~r), ("neither_disagrees", ~r & ~u),
                         ("uniform6_vote_gt_1pct", abs(uniform["vote"]-ref["vote"]) > .01),
                         ("route_vote_gt_1pct", abs(route["vote"]-ref["vote"]) > .01)):
        out[label] = int((common & event).sum())
    return out


def native_votes(w, x, widths):
    # Native-precision diagnostic solely to locate threshold crossings.
    h = np.tanh(w["emb"][x].reshape(len(x), 256) @ w["hidden"] + w["bias"])
    def selected(r):
        scores = h @ r.T
        idx = np.arange(len(x))
        first, second = np.argsort(-scores, axis=1, kind="stable")[:, :2].T
        p = 1 / (1 + np.exp(scores[idx, second] - scores[idx, first]))
        return (1 << first) | (1 << second), np.where(first < second, p, 1-p)
    a, b = selected(w["router"])
    c, d = selected(quantize(w["router"], widths))
    return a == c, abs(b-d)


def replay(source, blob, reported):
    seed = reported["seed"]
    with np.load(source, allow_pickle=False) as loaded:
        native = {k: v for k, v in loaded.items()}
    weights = {k: v.astype(np.float64) for k, v in native.items()}
    router = weights["router"]
    check(sum(p.size for p in weights.values()) == 42832, "parameter count")
    check(len(CHOICES) == reported["candidates"] == 141, "width plan count")
    x, y = sample(blob, 1_000_000, 4096)
    h, z = state(weights, x)
    ref = forward(h, z, router)
    candidates = {}
    for widths in CHOICES:
        candidate = forward(h, z, quantize(router, widths))
        candidates[widths] = metrics(ref, candidate, y)
    winners = {"route": min(CHOICES, key=lambda b: (candidates[b]["changed_route"], b)),
               "kl": min(CHOICES, key=lambda b: (candidates[b]["kl"], b))}
    for name, bits in winners.items():
        check(list(bits) == reported["calibration"][name]["widths"], (seed, name, "selection"))
    plans = {**winners, **{f"uniform{bits}": (bits,) * 6 for bits in (4, 6, 8)}}
    x, y = sample(blob, 1_060_000, 16384)
    h, z = state(weights, x)
    ref = forward(h, z, router)
    predictions = {"reference": ref}
    for name, bits in plans.items():
        predictions[name] = forward(h, z, quantize(router, bits))
    checked, differences = {}, []
    for name, obs in predictions.items():
        trial = reported["test"][name]
        values = metrics(ref, obs, y)
        check(trial["n"] == 16384, "test count")
        if name in plans:
            check(list(plans[name]) == trial["widths"], (seed, name, "test widths"))
            check(trial["bytes"] == 30 + 8 * sum(plans[name]), "byte charge")
            release = reported["releases"][name]
            passes = len(y) - values["next_disagree"]
            status = "loaded" if 100*passes >= 99*len(y) else "withheld"
            check((passes, len(y), status) == (release["passed"], release["trials"], release["status"]),
                  (seed, name, "release score or threshold"))
        for field in COUNTS:
            if values[field] == trial[field]:
                continue
            check(field == "same_route_vote_gt_1pct", (seed, name, field))
            same, delta = native_votes(native, x, plans[name])
            check(int((same & (delta > .01)).sum()) == trial[field], "native vote count")
            diff = abs(ref["vote"]-obs["vote"])
            for i in np.flatnonzero(same & ((delta > .01) != (diff > .01))):
                differences.append(dict(plan=name, target_byte=1060016+int(i),
                                        float32=float(delta[i]), float64=float(diff[i])))
        for field in ("kl", "nll_nats"):
            check(abs(values[field] - trial[field]) < 2e-7, (seed, name, field))
        checked[name] = values
    return (dict(seed=seed, calibration_winners=winners, held_out_float64=checked,
                 vote_threshold_crossings=differences,
                 common_route=matched(ref, predictions["uniform6"], predictions["route"])), weights)


def gradient_check(source, weights, blob):
    """Compare the submitted gradient with central differences of the independent loss."""
    module_spec = importlib.util.spec_from_file_location("submitted_train", source)
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    x, y = sample(blob, 0, 32)  # Training-only contexts
    loss, grads = module.loss_grad(weights, x, y)
    reference = forward(*state(weights, x), weights["router"])

    def nll():
        current = forward(*state(weights, x), weights["router"])
        for key in ("route", "first"):
            check(np.array_equal(reference[key], current[key]), "top-two region changed")
        return -current["logp"][np.arange(len(y)), y].mean()

    check(abs(nll()-loss) < 1e-12, "loss mismatch")
    eps = 1e-5
    rng = np.random.default_rng(614)
    errors = {}
    for key in ("emb", "hidden", "bias", "router", "expert"):
        original, g = weights[key], grads[key]
        max_error = 0.
        for i in range(5):
            if i == 0:
                direction = np.zeros_like(original)
                direction.flat[np.argmax(abs(g))] = 1.
            else:
                direction = rng.standard_normal(original.shape)
                direction /= np.linalg.norm(direction)
            weights[key] = original + eps * direction
            plus = nll()
            weights[key] = original - eps * direction
            minus = nll()
            weights[key] = original
            numerical = (plus - minus) / (2*eps)
            max_error = max(max_error, float(abs(numerical - np.sum(g * direction))))
        check(max_error < 1e-7, (key, "gradient discrepancy", max_error))
        errors[key] = max_error
    return dict(seed=307, contexts=32, directions_per_tensor=5, step=eps,
                max_absolute_error=errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("corpus", "models", "study"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    blob = args.corpus.read_bytes()
    check(sha256(blob).hexdigest() == CORPUS, "incorrect input corpus")
    rows = json.loads((args.study/"results.json").read_text("utf-8"))
    check(sorted(r["seed"] for r in rows) == [101, 211, 307], "expected three seeds")
    checks = []
    for row in rows:
        result, weights = replay(args.models/f"{row['seed']}.npz", blob, row)
        checks.append(result)
        if row["seed"] == 307:
            gradients = gradient_check(args.study/"train.py", weights, blob)
    print(json.dumps(dict(numpy=np.__version__, corpus_sha256=CORPUS,
                          results=checks, gradients=gradients), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
