# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Read pinned public metrics only. No model inference or remote access."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import median

REVISION = "e5c11056bf6d8d142813033a959b435241abc10f"
LOUD, NEAR = "bf16 loud", "bf16 nearest"
RANDOM = ("bf16 random", "bf16 random 2", "bf16 random 3")
FP = "fp16 nearest"
PRACTICE = "ryosuke-kawashima-career/qwen3-0.6b-grpo-gsm8k"


def inputs(root):
    manifest = json.loads(Path(__file__).with_name("snapshot-hashes.json").read_text())
    files = {}
    for path, expected in manifest.items():
        data = (root/path).read_bytes()
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"expected pinned file at {path}")
        files[path] = json.loads(data)
    roster = files.pop("exam/adapters.json")
    keys = {tuple(pair): group for group in ("gentle", "strong") for pair in roster[group]}
    if len(keys) != 18 or len(files) != 14:
        raise ValueError("unexpected snapshot")
    records = {}
    excluded = []
    for path, row in files.items():
        key = row["base"], row["adapter"]
        if row["adapter"] == PRACTICE:
            excluded.append(row["adapter"])
            continue
        if key not in keys or key in records:
            raise ValueError("unexpected or duplicate base/adapter")
        for method in (NEAR, LOUD, *RANDOM, FP):
            values = row["texts"][method]
            if row["positions"] != 192 or len(values) != 96:
                raise ValueError("unexpected number of observations")
            if any(len(v) != 4 or not all(map(isfinite, v))
                   or not 0 <= v[3] <= 192 or int(v[3]) != v[3] for v in values):
                raise ValueError("malformed aggregate row")
        records[key] = row
    if excluded != [PRACTICE] or len(records) != 13:
        raise ValueError("unexpected comparison cohort")
    return keys, records


def metrics(row, start=0, stop=96):
    def kl(label):
        return fsum(v[2] for v in row["texts"][label][start:stop])/((stop-start)*192)
    scores = dict(loud=kl(LOUD), nearest=kl(NEAR), random_mean=fsum(map(kl, RANDOM))/3,
                  fp16_nearest=kl(FP))
    scores["best_bf16"] = min(scores["nearest"], scores["random_mean"])
    if min(scores.values()) <= 0:
        raise ValueError("aggregate too small for a positive comparison ratio")
    return scores


def tally(values):
    return dict(wins=sum(x < 1 for x in values), ties=sum(x == 1 for x in values),
                losses=sum(x > 1 for x in values), median_ratio=median(values),
                median_percent_change=100*(median(values)-1))


def evaluate(row, group):
    scores = metrics(row)
    first, second = metrics(row, 0, 48), metrics(row, 48, 96)
    choice = min(("nearest", "random_mean"), key=lambda name: first[name])
    ratios = {name: scores["loud"]/value for name, value in scores.items() if name != "loud"}
    ratios["split_bf16"] = second["loud"]/second[choice]
    d = {label: int(fsum(v[3] for v in row["texts"][label])) for label in (LOUD, NEAR, FP)}
    return dict(base=row["base"], adapter=row["adapter"], group=group, kl_per_position=scores,
                ratio=ratios, diagnostic_choice=choice,
                second_half_kl_per_position=second, top1_disagreements=d)


def summarize(rows):
    kl = {name: tally([row["ratio"][name] for row in rows]) for name in rows[0]["ratio"]}
    diff = [r["top1_disagreements"][LOUD]-r["top1_disagreements"][NEAR] for r in rows]
    discordant = [row["adapter"] for row, d in zip(rows, diff)
                  if (row["ratio"]["nearest"]-1)*d < 0]
    return dict(pairs=len(rows), kl=kl,
                top1_vs_nearest=dict(wins=sum(x < 0 for x in diff), ties=diff.count(0),
                                     losses=sum(x > 0 for x in diff), median_delta=median(diff),
                                     opposing_directions=discordant),
                first_half_choices=dict(Counter(row["diagnostic_choice"] for row in rows)))


def analyze(root):
    keys, rec = inputs(root)
    rows = [evaluate(rec[k], group) for k, group in keys.items() if k in rec]
    return dict(revision=REVISION, practice_excluded=PRACTICE,
                incomplete=[dict(base=k[0], adapter=k[1], group=g)
                            for k, g in keys.items() if k not in rec],
                base_counts=dict(Counter(row["base"] for row in rows)),
                summary=summarize(rows),
                gentle_only=summarize([r for r in rows if r["group"] == "gentle"]),
                rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path, help="root of the pinned Fair Merge checkout")
    print(json.dumps(analyze(parser.parse_args().snapshot), indent=2, allow_nan=False))
