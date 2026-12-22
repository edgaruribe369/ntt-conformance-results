# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Evaluate locked precision plans, then approve or withhold a real local package."""
import argparse
from itertools import product
from pathlib import Path
import json
import numpy as np

from train import DIM, EXP, SEEDS, CTX, corpus, windows, features, gate, combine, CORPUS
from delivery.delivery import (Policy, Spec, Score, generate_signers, publish,
                               open_component, ReleaseError)

LEVELS = (4, 6, 8)
PLANS = [p for p in product(LEVELS, repeat=EXP) if sum(p)==6*EXP]
CAL, TEST = 4096, 16384


def encode(router, widths):
    """One byte per width followed by FP32 scales and densely packed signed rows."""
    if (router.shape != (EXP, DIM) or len(widths)!=EXP
            or any(x not in LEVELS for x in widths) or not np.isfinite(router).all()):
        raise ValueError("invalid router")
    scales = []
    bits = bytearray()
    for row, b in zip(router, widths):
        m = 2**(b-1)-1
        scale = np.float32(np.max(np.abs(row))/m) if row.any() else np.float32(1)
        if not np.isfinite(scale) or scale<=0:
            raise ValueError("invalid scale")
        scales.append(scale)
        q = np.clip(np.rint(row/scale), -m, m).astype(np.int64)
        v = 0
        for k in q:
            v = (v << b) | (int(k) % (1 << b))
        bits.extend(v.to_bytes(DIM*b//8, "big"))
    return bytes(widths) + np.asarray(scales, dtype="<f4").tobytes() + bytes(bits)


def decode(payload, widths):
    if (len(widths)!=EXP or any(x not in LEVELS for x in widths)
            or len(payload)!=EXP*5+DIM*sum(widths)//8 or payload[:EXP]!=bytes(widths)):
        raise ValueError("incorrect payload shape")
    scale = np.frombuffer(payload, dtype="<f4", count=EXP, offset=EXP)
    if not np.isfinite(scale).all() or not (scale>0).all():
        raise ValueError("invalid scale")
    out = np.empty((EXP, DIM), dtype="f")
    pos = EXP*5
    for i, b in enumerate(widths):
        size = DIM*b//8
        packed = int.from_bytes(payload[pos:pos+size], "big")
        pos += size
        for j in reversed(range(DIM)):
            v = packed & ((1 << b)-1)
            packed >>= b
            out[i, j] = (v if v < (1 << (b-1)) else v-(1 << b))*scale[i]
    return out


def logsoftmax(z):
    v = z.astype(np.float64)
    v -= v.max(1, keepdims=True)
    return v - np.log(np.exp(v).sum(1, keepdims=True))


class Evaluation:
    def __init__(self, model, raw, start, n):
        # No context crosses a split. Teacher forcing, no autoregressive feedback.
        x, self.truth = windows(raw[start:start+n+CTX])
        _, self.h, self.z = features(model, x)
        self.ref = model["router"]
        self.logp, self.pairs, self.votes = self.predict(self.ref)
        self.prob = np.exp(self.logp)
        self.winner = self.logp.argmax(1)

    def predict(self, router):
        ix, p = gate(self.h, router)
        lp = logsoftmax(combine(self.z, ix, p))
        pair = np.sort(ix, axis=1)
        vote = np.where(pair[:, 0]==ix[:, 0], p, 1-p)
        return lp, pair, vote

    def measure(self, router):
        lp, pairs, votes = self.predict(router)
        top = lp.argmax(1)
        same = (self.pairs==pairs).all(1)
        match = top==self.winner
        kl = (self.prob*(self.logp-lp)).sum(1)
        delta = np.abs(votes-self.votes)
        return dict(n=len(same), changed_route=int((~same).sum()),
                    same_route_vote_gt_1pct=int((same & (delta>.01)).sum()),
                    next_disagree=int((~match).sum()),
                    next_disagree_same_route=int((~match & same).sum()),
                    correct=int((top==self.truth).sum()),
                    nll_nats=float(-lp[np.arange(len(top)), self.truth].mean()),
                    kl=float(kl.mean()), kl_sum_change=float(kl[~same].sum()),
                    kl_sum_same=float(kl[same].sum()))

    def score(self, widths):
        data = encode(self.ref, widths)
        return dict(widths=list(widths), bytes=len(data),
                    **self.measure(decode(data, widths)))


def release(w, plan, result, seed):
    # The issuer owns all components and the verifier pins the authorized recipe.
    # The public manifest exposes the recipe, lengths and aggregate counts.
    widths = plan["widths"]
    raw = encode(w["router"], widths)
    parts = {"router": raw}
    specs = {"router": Spec({"format":"symmetric-v1", "widths":widths,
                              "scale":"row-fp32-le"}, len(raw))}
    for k in ("expert", "hidden", "emb", "bias"):
        parts[k] = w[k].astype("<f4").tobytes()
        specs[k] = Spec({"format":"fp32-le", "shape":list(w[k].shape)}, len(parts[k]))
    policy = Policy(owner="lab", consumer="local", model=f"tiny-char-moe-{seed}",
                    generation=1, components=specs, gate_component="router",
                    metric="next-char-agreement-with-fp32", evaluation_id=CORPUS+"-1060000-v1",
                    minimum_ppm=990000, minimum_trials=4096)
    private, trust = generate_signers()
    score = Score(plan["n"]-plan["next_disagree"], plan["n"])
    try:
        manifest, records, keys = publish(policy, parts, score, private)
    except ReleaseError as exc:
        if str(exc)!="Quality threshold unmet" or score.passed*100 >= 99*score.trials:
            raise
        return dict(status="withheld", passed=score.passed, trials=score.trials)
    loaded = {}
    for k in parts:
        data = open_component(policy, k, manifest, records[k], keys[k], trust, minimum_generation=1)
        if data != parts[k]:
            raise ArithmeticError("component did not round trip")
        loaded[k] = decode(data, widths) if k=="router" else np.frombuffer(
            data, dtype="<f4").reshape(w[k].shape)
    if not np.array_equal(loaded["router"], decode(raw, widths)):
        raise ArithmeticError("decoded router mismatch")
    audit = Evaluation(loaded, result, 1_060_000, TEST)
    reference = Evaluation(w, result, 1_060_000, TEST)
    if not np.array_equal(audit.logp, reference.predict(loaded["router"])[0]):
        raise ArithmeticError("loaded predictions diverged from planned values")
    return dict(status="loaded", passed=score.passed, trials=score.trials,
                manifest=len(manifest), sealed=sum(map(len, records.values())),
                total=len(manifest)+sum(map(len, records.values())),
                plaintext=sum(map(len, parts.values())), components=len(parts))


def experiment(w, raw, seed):
    cal = Evaluation(w, raw, 1_000_000, CAL)
    candidates = [cal.score(p) for p in PLANS]
    plans = {"uniform4":[4]*6, "uniform6":[6]*6, "uniform8":[8]*6,
             "route":min(candidates, key=lambda x:(x["changed_route"],x["widths"]))["widths"],
             "kl":min(candidates, key=lambda x:(x["kl"],x["widths"]))["widths"]}
    calibration = {k:cal.score(v) for k, v in plans.items()}
    del cal
    test = Evaluation(w, raw, 1_060_000, TEST)
    held = {k:test.score(v) for k, v in plans.items()}
    held["reference"] = dict(bytes=w["router"].nbytes, **test.measure(w["router"]))
    decisions = {}
    for k in ("uniform4", "route", "kl", "uniform6", "uniform8"):
        decisions[k] = release(w, held[k], raw, seed)
    return dict(seed=seed, candidates=len(PLANS), calibration=calibration, test=held,
                releases=decisions)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("corpus", type=Path)
    ap.add_argument("models", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    raw = corpus(args.corpus)
    rows = []
    for seed in SEEDS:
        with np.load(args.models/f"{seed}.npz", allow_pickle=False) as f:
            w = {k:v for k, v in f.items()}
        row = experiment(w, raw, seed)
        row["training"] = json.loads((args.models/f"{seed}.json").read_text())
        rows.append(row)
        for k,t in row["test"].items():
            print(seed, k, t.get("widths"), t["changed_route"], t["next_disagree"],
                  t["correct"], "%.7g"%t["kl"], row["releases"].get(k,{}).get("status"), flush=True)
    with args.output.open("x") as out:
        json.dump(rows, out, indent=2, allow_nan=False)
        out.write("\n")
