# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Minimal sets of exact, same-level paired counts. Standard library only."""
import argparse
import json
from collections import Counter, defaultdict
from itertools import accumulate
from pathlib import Path

SCALE = 1_000_000


def check(condition, message):
    if not condition:
        raise ValueError(message)


def natural(x):
    return type(x) is int and x >= 0


class Grid:
    """Marginal masses in ascending order on the union of occupied levels."""

    def __init__(self, left, right):
        check(len(left) == len(right) > 0, "Expected equally long, nonempty marginals")
        check(all(natural(x) and natural(y) and x+y > 0 for x, y in zip(left, right)),
              "Expected integer masses with no jointly empty levels")
        self.a = list(accumulate(left, initial=0))
        self.b = list(accumulate(right, initial=0))
        self.m = len(left)
        n = self.a[-1]
        check(n == self.b[-1], "Unequal marginal totals")
        self.d = [x + y for x, y in zip(self.a, self.b)]
        self.lo = [max(0, z - n) for z in self.d]
        self.hi = list(map(min, self.a, self.b))

    def validate(self, c):
        check(len(c) == self.m + 1, "Wrong diagonal length")
        for i, v in enumerate(c):
            check(natural(v) and self.lo[i] <= v <= self.hi[i], "Marginal violation")
            if i:
                check(0 <= v-c[i-1] <= self.d[i]-self.d[i-1], "Increment violation")

    def bounds(self, i, j, k, x, y):
        """Range at j, conditional on C_i=x and C_k=y for feasible endpoints."""
        return (max(self.lo[j], x, y-self.d[k]+self.d[j]),
                min(self.hi[j], y, x+self.d[j]-self.d[i]))

    def anchors(self, c):
        """Unique least set of internal indices. Index 0 is the empty prefix."""
        self.validate(c)
        fixed = []
        for j in range(1, self.m):
            low, high = self.bounds(j-1, j, j+1, c[j-1], c[j+1])
            if low != high:
                fixed.append(j)
        return fixed

    def shortest_path(self, c):
        """Cubic reference algorithm for small grids."""
        self.validate(c)
        cost, parent = [0], [None]
        for k in range(1, self.m+1):
            def exact(i):
                for j in range(i+1, k):
                    low, high = self.bounds(i, j, k, c[i], c[k])
                    if low != high:
                        return False
                return True
            price, pred = min((cost[i]+1, i) for i in range(k) if exact(i))
            cost.append(price)
            parent.append(pred)
        answer = []
        i = parent[-1]
        while i:
            answer.append(i)
            i = parent[i]
        return answer[::-1]

    def reconstruct(self, anchors):
        """Rebuild from strictly increasing internal (index, count) pairs only."""
        out = [0]
        i = 0
        for k, y in [*anchors, (self.m, self.a[-1])]:
            check(natural(k) and i < k <= self.m and natural(y), "Invalid checkpoint")
            x = out[-1]
            for j in range(i+1, k):
                low, high = self.bounds(i, j, k, x, y)
                check(low == high, "Ambiguous or inconsistent interval")
                out.append(low)
            out.append(y)
            i = k
        self.validate(out)
        return out

    def construction(self, c):
        """Yield a feasible pairing in compressed (row, column, mass) form."""
        self.validate(c)
        left, right = [], []
        for j in range(1, self.m+1):
            x, y = self.a[j]-self.a[j-1], self.b[j]-self.b[j-1]
            need = c[j]-c[j-1]
            while left and need and y:
                pos, mass = left.pop()
                used = min(mass, need, y)
                yield pos, j, used
                need -= used
                y -= used
                if mass > used:
                    left.append((pos, mass-used))
            while right and need and x:
                pos, mass = right.pop()
                used = min(mass, need, x)
                yield j, pos, used
                need -= used
                x -= used
                if mass > used:
                    right.append((pos, mass-used))
            check(need <= min(x, y), "Unrealizable")
            if need:
                yield j, j, need
            if x > need:
                left.append((j, x-need))
            if y > need:
                right.append((j, y-need))
        check(not left and not right, "Unmatched margins")


def analyze(pair):
    left, right, maximum = Counter(), Counter(), Counter()
    lengths = set()
    for length, old, new, count in pair["cells"]:
        check(all(map(natural, (length, old, new, count))) and
              length > 0 and max(old, new) <= length and count > 0, "Invalid row")
        lengths.add(length)
        x, y = ((length-k)*SCALE//length for k in (old, new))
        left[x] += count
        right[y] += count
        maximum[max(x, y)] += count
    check(len(lengths) == 1, "Use a separate grid per text length")
    levels = sorted(left.keys() | right.keys())
    grid = Grid([left[v] for v in levels], [right[v] for v in levels])
    c = list(accumulate((maximum[v] for v in levels), initial=0))
    chosen = grid.anchors(c)
    check(chosen == grid.shortest_path(c), "Shortest path differs")
    anchors = [(j, c[j]) for j in chosen]
    check(grid.reconstruct(anchors) == c, "Reconstruction differs")
    return dict(cohort=pair["cohort"], base=pair["base"], adapter=pair["adapter"],
                texts=c[-1], internal=grid.m-1,
                ambiguous=sum(l < h for l, h in zip(grid.lo, grid.hi)),
                needed=len(chosen), checkpoints_ppm_count=[[levels[j-1], n] for j, n in anchors])


def report(path):
    obj = json.loads(path.read_text(encoding="utf-8"))
    check(obj["schema"] == "paired-agreement-v1" and obj["pairs"], "Expected paired input")
    results = [analyze(row) for row in obj["pairs"]]
    totals = defaultdict(Counter)
    for row in results:
        for group in (row["cohort"], "all"):
            totals[group]["pairs"] += 1
            for field in ("texts", "internal", "ambiguous", "needed"):
                totals[group][field] += row[field]
    return dict(schema="diagonal-checkpoints-v1", totals=totals, pairs=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profiles", type=Path, nargs="?",
                        default=Path(__file__).resolve().parent.parent / "paired/profiles.json")
    print(json.dumps(report(parser.parse_args().profiles), indent=2))
