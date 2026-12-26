"""Verify prefix witnesses and close open cases by branching on exception counts.

Run with python close.py PATH_TO_STUDY. Requires brute.py alongside this file.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import Counter, defaultdict, deque
from itertools import product
import json
from pathlib import Path
import sys

from brute import greedy


def prefix_path(core, rows, t):
    """Return path weights at 0..k represented by a list of (base, exception cap)."""
    compressed = set(core)
    filtered = [(row & compressed, q - min(t, len(row - compressed)))
                for row, q in rows.items()]
    chosen = greedy(compressed, filtered)
    if chosen is None:
        assert any(q > len(support) for support, q in filtered)
        return None, None
    prefix = [0]
    for i in core:
        prefix.append(prefix[-1] + int(i in chosen))
    m = len(core)
    edges = [(i, i + 1, 0, 0) for i in range(m)]
    edges.extend((i + 1, i, -1, 0) for i in range(m))
    for row, need in rows.items():
        indices = [j for j, i in enumerate(core) if i in row]
        if indices:
            assert len(indices) == max(indices) - min(indices) + 1
            edges.append((min(indices), max(indices) + 1, need, len(row - compressed)))
    tight = defaultdict(list)
    for a, b, q, h in edges:
        distance = prefix[b] - prefix[a]
        assert distance >= q - min(t, h)
        if distance == q - min(t, h):
            tight[a].append((b, q, h))
    previous = {0: None}
    queue = deque([0])
    while queue:
        a = queue.popleft()
        for b, q, h in tight[a]:
            if b not in previous:
                previous[b] = (a, q, h)
                queue.append(b)
    path = []
    while m:
        m, q, h = previous[m]
        path.append((q, h))
    assert sum(q - min(t, h) for q, h in path) == len(chosen)
    return chosen, path[::-1]


def check_paths(rows, core, extra, record):
    k = len(extra)
    threshold = record["threshold"]
    cap = record["core_cost"]
    core_choice, path = prefix_path(core, rows, k)
    assert len(core_choice) == cap
    assert sum(q - min(k, h) for q, h in path) == cap
    assert len(prefix_path(core, rows, threshold)[0]) == cap
    if threshold == 0:
        return "one_path"
    _, second = prefix_path(core, rows, threshold - 1)
    if second is None:
        return "path_and_overload"
    assert any(h >= threshold for q, h in second)
    for t in range(threshold):
        assert t + sum(q - min(t, h) for q, h in second) >= cap + threshold
    return "two_paths"


def close(rows, core, extra, upper, stats):
    """Test cheaper exception count vectors only. Core is in original index order."""
    ordinary = set(core)
    signatures = defaultdict(list)
    for i in extra:
        signatures[tuple(j for j, row in enumerate(rows) if i in row)].append(i)
    classes = list(signatures.values())
    estimates = {}
    best = upper
    for counts in product(*(range(len(group) + 1) for group in classes)):
        stats["vectors"] += 1
        t = sum(counts)
        if t not in estimates:
            residual = [(row & ordinary, q - min(t, len(row - ordinary)))
                        for row, q in rows.items()]
            selection = greedy(ordinary, residual)
            estimates[t] = upper if selection is None else t + len(selection)
        if estimates[t] >= best:
            continue
        stats["tested_vectors"] += 1
        selected = {i for group, count in zip(classes, counts) for i in group[:count]}
        residual = [(row & ordinary, q - len(row & selected)) for row, q in rows.items()]
        choice = greedy(ordinary, residual)
        if choice is not None:
            assert all(len((choice | selected) & row) >= q for row, q in rows.items())
            best = min(best, len(choice | selected))
    return best


def main(folder):
    sys.path.insert(0, str(folder.resolve()))
    import reserve
    import study
    expiry = [b for a, b in study.dates() if study.ORIGIN <= b < study.ORIGIN + study.DAY]
    stats = Counter()
    for rec in json.loads((folder / "results.json").read_text()):
        if "overload" in rec:
            continue
        r, d, cases = study.calendar(expiry, rec["seed"], rec["delay"], rec["period"], rec["width"])
        rows = reserve.project(r, d, cases)
        mandatory, remaining = reserve.simplify(rows)
        core, extra = reserve.split(remaining, range(len(r)))
        stats[check_paths(remaining, core, extra, rec)] += 1
        assert rec["lower"] == len(mandatory) + rec["core_cost"] + rec["threshold"]
        if rec["lower"] == rec["upper"]:
            continue
        stats["open"] += 1
        best = len(mandatory) + close(remaining, core, extra, rec["upper"] - len(mandatory), stats)
        assert rec["lower"] <= best <= rec["upper"] and rec["optimum"] == best
        stats["lower_tight"] += best == rec["lower"]
        stats["upper_tight"] += best == rec["upper"]
        stats["interior"] += rec["lower"] < best < rec["upper"]
    print(dict(sorted(stats.items())))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
