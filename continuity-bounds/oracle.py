# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Finite enumeration of adjacent-table-compatible rosters. No optimization solver."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from math import comb


TWO = ("2211", "1122", "0220")
THREE = ("331111", "113311", "112233", "033000", "000330")


def summarize(vectors):
    lo, hi = (tuple(fn(values) for values in zip(*vectors)) for fn in (min, max))
    best = max(map(sum, vectors))
    return dict(low=lo, high=hi, common_low=lo in vectors, common_high=hi in vectors,
                best_sum=best, ratio=str(Fraction(best, sum(hi))) if sum(hi) else None)


def _arrangements(labels, targets):
    """Enumerate distinct multisets of (new score, prefix minimum) at one node."""
    used = set()
    left = Counter(targets)
    buf = []

    def visit(i):
        if i == len(labels):
            value = tuple(sorted((x, min(x, y)) for x, y in zip(buf, labels)))
            if value not in used:
                used.add(value)
                yield value
            return
        for x in left:
            if not left[x] or i and labels[i] == labels[i-1] and x < buf[-1]:
                continue
            left[x] -= 1
            buf.append(x)
            yield from visit(i + 1)
            buf.pop()
            left[x] += 1

    yield from visit(0)


def vectors(rows, m):
    """All attainable survivor vectors at thresholds 1..m for given adjacent tables.

    Only the final score and the running minimum are needed for a prefix's future.
    Rows may be tuples of integers or strings of single digits.
    """
    rows = [tuple(map(int, row)) for row in rows]
    if (not rows or not rows[0] or m < 1 or len({len(row) for row in rows}) != 1
            or any(x < 0 for row in rows for x in row)):
        raise ValueError("Expected nonempty equal-length rows of nonnegative scores")
    states = {tuple(sorted((r[0], r[0]) for r in rows))}
    for j in range(len(rows[0]) - 1):
        targets = defaultdict(list)
        for r in rows:
            targets[r[j]].append(r[j+1])
        following = set()
        cache = {}
        for state in states:
            groups = defaultdict(list)
            for current, least in state:
                groups[current].append(least)
            choices = []
            for x, labels in groups.items():
                key = x, tuple(labels)
                if key not in cache:
                    cache[key] = tuple(_arrangements(labels, targets[x]))
                choices.append(cache[key])
            for block in product(*choices):
                following.add(tuple(sorted(pair for group in block for pair in group)))
        states = following
    return {tuple(sum(y >= t for x, y in s) for t in range(1, m+1)) for s in states}


def census(n, k, m):
    """Independent enumeration by whole rosters, grouped by exact pair counts."""
    if min(n, m) < 1 or k < 2:
        raise ValueError("Expected n,m positive and k at least two")
    base = m+1
    width = n.bit_length()
    paths = []
    for row in product(range(base), repeat=k):
        # One count per (layer, left score, right score). No carries at N rows.
        code = sum(1 << (width * ((j*base+x)*base+y))
                   for j, (x, y) in enumerate(zip(row, row[1:])))
        paths.append((code, min(row)))
    tables = defaultdict(set)
    rosters = 0
    for selection in combinations_with_replacement(paths, n):
        code = sum(x for x, y in selection)
        tables[code].add(tuple(sum(y >= t for x, y in selection) for t in range(1, m+1)))
        rosters += 1
    if rosters != comb(base**k+n-1, n):
        raise AssertionError("Incomplete roster enumeration")
    missing_low = missing_high = 0
    worst = Fraction(1)
    for outcomes in tables.values():
        s = summarize(outcomes)
        missing_low += int(not s["common_low"])
        missing_high += int(not s["common_high"])
        if s["ratio"] is not None:
            worst = min(worst, Fraction(s["ratio"]))
    return dict(n=n, k=k, m=m, rosters=rosters, tables=len(tables),
                missing_low=missing_low, missing_high=missing_high, worst_ratio=str(worst))


def run():
    examples = []
    for m, rows in [(2, TWO), (3, THREE)]:
        outcomes = vectors(rows, m)
        examples.append(dict(rows=rows, vectors=sorted(outcomes), **summarize(outcomes)))
    grid = [(4, 3, 2), (3, 3, 3), (2, 4, 2), (3, 4, 2), (2, 4, 3), (2, 5, 2)]
    return dict(examples=examples, census=[census(*args) for args in grid])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
