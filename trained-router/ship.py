# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Repack trained model components, enforce approval, reload and rescore locally."""
import argparse
import json
from pathlib import Path

import numpy as np
from train import corpus, CORPUS
from contrast import serialize, restore
from contrast_train import FRESH
from evaluate import Evaluation
from delivery.delivery import (Policy, Spec, Score, ReleaseError, generate_signers,
                               publish, open_component)

START, COUNT = 1_083_000, 16_384


def check_release(model, data, seed, bits, method):
    ev = Evaluation(model, data, START, COUNT)
    parts = {"router":serialize(model["router"], bits, method)}
    updated = restore(parts["router"], bits, method)
    expected, _, _ = ev.predict(updated)
    metrics = ev.measure(updated)
    specs = {"router":Spec({"algorithm":method, "bits":bits,
                            "revision":"v1", "shape":[6,64]}, len(parts["router"]))}
    for k in ("expert", "hidden", "emb", "bias"):
        parts[k] = model[k].astype("<f4").tobytes()
        specs[k] = Spec({"algorithm":"float32-le", "shape":list(model[k].shape)}, len(parts[k]))
    policy = Policy("lab", "local", f"char-moe-{seed}", 1, specs, "router",
                    "fp32-next-character-agreement", f"{CORPUS}-at-{START}-n-{COUNT}",
                    minimum_ppm=990000, minimum_trials=4096)
    private, trust = generate_signers()
    score = Score(COUNT-metrics["next_disagree"],COUNT)
    result = dict(seed=seed, bits=bits, method=method, disagreements=COUNT-score.passed,
                  router_bytes=len(parts["router"]), raw_bytes=sum(len(x) for x in parts.values()))
    try:
        manifest, sealed, keys = publish(policy, parts, score, private)
    except ReleaseError as exc:
        if score.passed*100 >= 99*COUNT or str(exc)!="Quality threshold unmet":
            raise
        return dict(result, decision="withheld")
    restored = {}
    for name in parts:
        blob = open_component(policy, name, manifest, sealed[name], keys[name], trust,
                              minimum_generation=1)
        if blob != parts[name]:
            raise ArithmeticError("different bytes")
        restored[name] = (restore(blob,bits,method) if name=="router" else
                          np.frombuffer(blob,dtype="<f4").reshape(model[name].shape))
    actual = Evaluation(restored, data, START, COUNT)
    if not np.array_equal(actual.logp, expected):
        raise ArithmeticError("different release predictions")
    if int(np.sum(actual.winner==ev.winner))!=score.passed:
        raise ArithmeticError("incorrect approval count")
    return dict(result, decision="loaded", manifest_bytes=len(manifest),
                sealed_bytes=sum(map(len,sealed.values())),
                total_bytes=len(manifest)+sum(map(len,sealed.values())))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("text", type=Path)
    ap.add_argument("models", type=Path)
    args=ap.parse_args()
    data=corpus(args.text)
    records=[]
    for seed in FRESH:
        with np.load(args.models/f"{seed}.npz", allow_pickle=False) as file:
            model=dict(file)
        for b in (4,6):
            for m in ("row","midpoint","shared","contrast"):
                records.append(check_release(model, data, seed, b, m))
    print(json.dumps(records,indent=2))
