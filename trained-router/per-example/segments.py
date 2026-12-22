# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare local top-token agreement at two levels, overall and per example."""
from itertools import groupby, zip_longest
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "gate-cli"))
from gate import EXITS, Parser, label, require, rows


def score(counts, n, ppm=990000, minimum=4096):
    """counts supplies (disagreements, positions) once per declared example."""
    require(all(type(x) is int and 0 < x < 2**63 for x in (n, minimum)))
    require(type(ppm) is int and 0 <= ppm <= 1_000_000)
    total = changed = examples = below = any_flip = 0
    worst = 1_000_000
    for flips, size in counts:
        require(type(size) is int and 0 < size <= n and type(flips) is int and 0 <= flips <= size)
        total += size
        require(total <= n)
        examples += 1
        changed += flips
        ratio_floor = ((size-flips)*1_000_000)//size
        worst = min(worst, ratio_floor)
        below += ratio_floor < ppm
        any_flip += flips > 0
    require(total == n)
    overall = ((n-changed)*1_000_000)//n
    return dict(trials=n, disagreements=changed, examples=examples, examples_changed=any_flip,
                floor_ppm=overall, worst_example_floor_ppm=worst,
                examples_below=below, minimum_ppm=ppm, minimum_trials=minimum,
                overall="INSUFFICIENT" if n < minimum else "MEETS" if overall >= ppm else "BELOW",
                every_example="INSUFFICIENT" if n < minimum else "BELOW" if below else "MEETS")


def compare(ref, cand, roster, evaluation, tokenizer, n, ppm=990000, minimum=4096):
    require(label(evaluation) and label(tokenizer))
    def paired():
        for a, b, c in zip_longest(rows(ref, evaluation, tokenizer),
                                   rows(cand, evaluation, tokenizer),
                                   rows(roster, evaluation, tokenizer, roster=True)):
            require(a is not None and b is not None and c is not None and a[0] == b[0] == c[0])
            yield a[0][0], a[1] != b[1]
    def groups():
        for _, group in groupby(paired(), key=lambda x:x[0]):
            changed = size = 0
            for _, flip in group:
                size += 1
                changed += flip
            yield changed, size
    return score(groups(), n, ppm, minimum)


def main():
    p = Parser(description=__doc__, allow_abbrev=False)
    for arg in ("reference", "candidate", "roster", "evaluation-id", "tokenizer-id"):
        p.add_argument("--"+arg, required=True)
    p.add_argument("--expected-rows", required=True, type=int)
    p.add_argument("--minimum-ppm", type=int, default=990000)
    p.add_argument("--minimum-trials", type=int, default=4096)
    p.add_argument("--policy", choices=("overall", "every-example"), required=True)
    try:
        a = p.parse_args()
        with open(a.reference, "rb") as x, open(a.candidate, "rb") as y, open(a.roster, "rb") as z:
            require(not os.path.sameopenfile(x.fileno(), y.fileno()))
            streams = [iter(lambda f=f:f.readline(65537), b"") for f in (x,y,z)]
            result = compare(*streams, a.evaluation_id, a.tokenizer_id, a.expected_rows,
                             a.minimum_ppm, a.minimum_trials)
        result["policy"] = a.policy
        result["decision"] = result[a.policy.replace("-", "_")]
    except (ValueError, OSError, RecursionError):
        result = dict(decision="INVALID")
    print(json.dumps(result, sort_keys=True))
    return EXITS[result["decision"]]


if __name__ == "__main__":
    sys.exit(main())
