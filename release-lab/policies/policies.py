# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Find minimum count disclosures for a declared set of yes/no policies."""
import argparse
import json
import sys
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import accumulate
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "checkpoints"))
try:
    from checkpoints import Grid, SCALE, check, natural
finally:
    sys.path.pop(0)


def interval(g, c, e, j, b):
    """Closed interval of individual certifiers, or None if margins suffice."""
    check(natural(j) and j <= g.m and type(b) is int, "Bad policy")
    if b <= g.lo[j] or b > g.hi[j]:
        return None
    x = bisect_left(c, b)
    y = bisect_right(e, g.d[j]-b)
    if c[j] >= b:
        return x, y-1
    return y, x-1


def minimum(g, c, questions):
    """Return sorted (level index, count) pairs. Each question asks C_j >= b."""
    g.validate(c)
    e = [d-v for d, v in zip(g.d, c)]
    spans = set()
    for j, b in questions:
        cert = interval(g, c, e, j, b)
        if cert is not None:
            spans.add(cert)
    anchors = []
    for left, right in sorted(spans, key=lambda pair: (pair[1], pair[0])):
        if not anchors or anchors[-1][0] < left:
            anchors.append((right, c[right]))
    return anchors


def answers(g, anchors, questions):
    """Return True, False or None (undecided) using only marginal and anchor data."""
    idx, counts = [0], [0]
    for j, v in anchors:
        check(natural(j) and idx[-1] < j < g.m and natural(v), "Bad checkpoint")
        idx.append(j)
        counts.append(v)
    idx.append(g.m)
    counts.append(g.a[-1])
    for k, j in enumerate(idx[1:], start=1):
        check(g.lo[j] <= counts[k] <= g.hi[j] and
              0 <= counts[k]-counts[k-1] <= g.d[j]-g.d[idx[k-1]],
              "Inconsistent checkpoints")
    out = []
    for j, b in questions:
        check(natural(j) and j <= g.m and type(b) is int, "Bad policy")
        k = max(1, bisect_left(idx, j))
        lo, hi = g.bounds(idx[k-1], j, idx[k], counts[k-1], counts[k])
        out.append(True if lo >= b else False if hi < b else None)
    return out


def decode(pair):
    left, right, maximum = Counter(), Counter(), Counter()
    lengths = set()
    for length, old, new, count in pair["cells"]:
        check(all(map(natural, (length, old, new, count))) and
              length > 0 and max(old, new) <= length and count > 0, "Invalid paired row")
        lengths.add(length)
        a, b = [(length-m)*SCALE//length for m in (old, new)]
        left[a] += count
        right[b] += count
        maximum[max(a, b)] += count
    check(len(lengths) == 1, "Use one text length per pair")
    levels = sorted(left.keys() | right.keys())
    g = Grid([left[v] for v in levels], [right[v] for v in levels])
    c = list(accumulate((maximum[v] for v in levels), initial=0))
    return g, c, levels


def analyze(pair):
    g, c, levels = decode(pair)
    grid = range(950000, 1000001, 1000)
    suites = {
        "occupied_cap0": (levels, [0]),
        "99_cap0": ([990000], [0]),
        "grid_cap0": (grid, [0]),
        "grid_cap1": (grid, [1]),
        "grid_cap2": (grid, [2]),
        "grid_caps012": (grid, [0, 1, 2]),
    }
    metrics = {}
    for name, (cutoffs, caps) in suites.items():
        js = [bisect_left(levels, t) for t in cutoffs]
        questions = [(j, g.b[j]-cap) for j in js for cap in caps]
        initial = answers(g, [], questions)
        chosen = minimum(g, c, questions)
        expected = [c[j] >= b for j, b in questions]
        check(answers(g, chosen, questions) == expected, "Incomplete schedule")
        metrics[name] = dict(questions=len(questions), margins_decide=len(questions)-initial.count(None),
                             within_cap=sum(expected), anchors=len(chosen), margins_only=int(not chosen),
                             checkpoints_ppm_count=[[levels[j-1], v] for j, v in chosen])
    return dict(cohort=pair["cohort"], base=pair["base"], adapter=pair["adapter"],
                texts=c[-1], internal=g.m-1, full_anchors=len(g.anchors(c)), suites=metrics)


def report(path):
    doc = json.loads(path.read_text(encoding="utf-8"))
    check(doc["schema"] == "paired-agreement-v1" and doc["pairs"], "Expected paired profiles")
    rows = [analyze(pair) for pair in doc["pairs"]]
    totals = defaultdict(lambda: dict(pairs=0, texts=0, internal=0, full_anchors=0, suites=defaultdict(Counter)))
    for row in rows:
        for cohort in (row["cohort"], "all"):
            summary = totals[cohort]
            summary["pairs"] += 1
            for key in ("texts", "internal", "full_anchors"):
                summary[key] += row[key]
            for name, metrics in row["suites"].items():
                for key, value in metrics.items():
                    if type(value) is int:
                        summary["suites"][name][key] += value
    return dict(schema="policy-checkpoints-v1", totals=totals, pairs=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profiles", type=Path, nargs="?", default=HERE.parent / "paired/profiles.json")
    print(json.dumps(report(parser.parse_args().profiles), indent=2))
