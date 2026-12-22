# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Replay a trained model through the JSONL gate and compare margin diagnostics."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from train import corpus, CORPUS
from evaluate import Evaluation, encode, decode
from contrast import serialize, restore

ROOT = Path(__file__).resolve().parent
N = 16_384
VOCAB = "sorted-corpus-bytes-v1"


def write_log(path, name, start, tokens):
    with path.open("w", encoding="utf8") as out:
        for i, token in enumerate(tokens):
            obj = dict(example_id=name, evaluation_id=f"{CORPUS}-{start}", tokenizer_id=VOCAB,
                       position=start+16+i, top1_token_id=int(token))
            out.write(json.dumps(obj, separators=(",", ":")) + "\n")


def write_plan(path, name, start):
    with path.open("w", encoding="utf8") as out:
        for position in range(start+16, start+16+N):
            obj = dict(example_id=name, evaluation_id=f"{CORPUS}-{start}", tokenizer_id=VOCAB,
                       position=position)
            out.write(json.dumps(obj, separators=(",", ":")) + "\n")


def gate(ref_path, cand_path, start, roster):
    proc = subprocess.run([sys.executable, "-B", str(ROOT/"gate-cli"/"gate.py"),
                           "--reference", str(ref_path), "--candidate", str(cand_path),
                           "--evaluation-id", f"{CORPUS}-{start}", "--tokenizer-id", VOCAB,
                           "--expected-rows", str(N), "--roster", str(roster)], capture_output=True, text=True)
    score = json.loads(proc.stdout)
    if not score.get("roster_checked") or (proc.returncode, score["decision"]) not in ((0, "MEETS"), (1, "BELOW")):
        raise RuntimeError("prediction gate failed")
    return score


def diagnostics(ev, lp):
    # Lower bound on forward KL needed to make the runner-up competitive.
    top = np.partition(ev.prob, -2, axis=1)[:, -2:]
    mean = top.mean(1)
    boundary = (top * np.log(top / mean[:, None])).sum(1)
    kl = (ev.prob*(ev.logp-lp)).sum(1)
    flips = lp.argmax(1) != ev.winner
    # An absolute slack of 1e-12 only enlarges the potential-flip set.
    flagged = kl + 1e-12 >= boundary
    if np.any(flips & ~flagged):
        raise ArithmeticError("flip outside threshold")
    cap = int(np.searchsorted(np.cumsum(np.sort(boundary)), kl.sum()+N*1e-12, side="right"))
    return dict(flips=int(flips.sum()), possible_by_token=int(flagged.sum()),
                possible_by_sum=cap, missed=int(np.sum(flips & ~flagged)))


def replay(data, pilot, fresh):
    records = []
    for group, start, directory, seeds in (("pilot", 1_060_000, pilot, (101,211,307)),
                                           ("followup", 1_083_000, fresh, range(401,413))):
        for seed in seeds:
            with np.load(directory/f"{seed}.npz", allow_pickle=False) as f:
                weights = dict(f)
            ev = Evaluation(weights, data, start, N)
            if group == "pilot":
                source = next(r for r in json.loads((ROOT/"results.json").read_text())
                              if r["seed"] == seed)
                cases = {}
                for label, expected in source["releases"].items():
                    widths = source["test"][label]["widths"]
                    cases[label] = (decode(encode(ev.ref, widths), widths),
                                    N-expected["passed"], expected["status"])
            else:
                cases = {}
                for entry in json.loads((ROOT/"shipping.json").read_text()):
                    if entry["seed"] == seed:
                        b, method = entry["bits"], entry["method"]
                        packed = serialize(ev.ref, b, method)
                        cases[f"{b}_{method}"] = (restore(packed, b, method),
                                                  entry["disagreements"], entry["decision"])
            with tempfile.TemporaryDirectory() as work:
                ref, cand = Path(work)/"ref.jsonl", Path(work)/"cand.jsonl"
                plan = Path(work)/"roster.jsonl"
                write_plan(plan, str(seed), start)
                write_log(ref, str(seed), start, ev.winner)
                for label, (decoded, flips, decision) in cases.items():
                    lp = ev.predict(decoded)[0]
                    write_log(cand, str(seed), start, lp.argmax(1))
                    res = gate(ref, cand, start, plan)
                    diag = diagnostics(ev, lp)
                    if (res["passed"] != N-flips or diag["flips"] != flips or
                        (res["decision"] == "MEETS") != (decision == "loaded")):
                        raise ArithmeticError("decision mismatch with archived run")
                    records.append(dict(group=group, seed=seed, method=label, **res, **diag))
    if len(records) != 111:
        raise ValueError("unexpected case count")
    return records


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("corpus", "pilot", "fresh"):
        ap.add_argument(name, type=Path)
    args = ap.parse_args()
    print(json.dumps(replay(corpus(args.corpus), args.pilot, args.fresh), indent=2))
