# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact finite certificate timing model. Python 3.10+. No network calls."""
from fractions import Fraction as F
from math import ceil, comb
from itertools import combinations, product
import json

def split(windows):
    """Split ordered expected starts into unit-mass strata."""
    n = len(windows)
    cells = [[{} for _ in range(n)] for _ in range(n)]
    j, remaining = 0, F(1)
    for t in range(max(e for _, e in windows)):
        for i, (s, e) in enumerate(windows):
            assert 0 <= s < e
            if not s <= t < e:
                continue
            left = F(1, e-s)
            while left:
                v = min(left, remaining)
                cells[i][j][t] = v
                left -= v
                remaining -= v
                if remaining == 0:
                    j += 1
                    remaining = F(1)
    assert j == n and remaining == 1
    return cells

def decompose(cells):
    """Yield mixture mass and owner of each stratum by support matchings."""
    n = len(cells)
    weights = [[sum(c.values(), F(0)) for c in row] for row in cells]
    while any(weights[0]):
        owners = [None] * n
        def assign(i, seen):
            for j, p in enumerate(weights[i]):
                if p and j not in seen:
                    seen.add(j)
                    if owners[j] is None or assign(owners[j], seen):
                        owners[j] = i
                        return True
            return False
        for i in range(n):
            if not assign(i, set()):
                raise ValueError("no support matching")
        v = min(weights[i][j] for j, i in enumerate(owners))
        for j, i in enumerate(owners):
            weights[i][j] -= v
        yield v, tuple(owners)
    assert not any(map(any, weights))

def verify(windows):
    n = len(windows)
    horizon = max(e for _, e in windows)
    cells = split(windows)
    mixture = list(decompose(cells))
    assert sum(v for v, _ in mixture) == 1
    rebuilt = [[F(0) for _ in range(horizon)] for _ in windows]
    for v, owners in mixture:
        assert sorted(owners) == list(range(n)) and v > 0
        for j, i in enumerate(owners):
            cond = cells[i][j]
            for t, mass in cond.items():
                rebuilt[i][t] += v * mass / sum(cond.values())
    for row, (s, e) in zip(rebuilt, windows):
        assert row == [F(int(s <= t < e), e-s) for t in range(horizon)]
    checks = 0
    for a, b in combinations(range(horizon+1), 2):
        mean = sum(sum(row[a:b]) for row in rebuilt)
        # Worst support count across all choices in each matching.
        for _, owners in mixture:
            peak = sum(any(a <= t < b for t in cells[i][j])
                       for j, i in enumerate(owners))
            assert peak <= ceil(mean) + 1
            checks += 1
    return checks

def sharpness():
    # For B=j+u, A=(permutation[j]+u)/2, u uniform on [0,1).
    permutation = (5,4,0,1,2,3)
    assert sorted(permutation) == list(range(6))
    for j, k in enumerate(permutation):
        lo, hi = j-F(k,2), j-F(k,2)+F(1,2)  # range of B-A
        if j == 1:
            assert -2 < lo <= hi < 2
        else:
            assert lo >= 2 or hi <= -2
    # Independent continuous case, numerator is area of the collision region.
    area = (F(2)+4)*2/2 + 4
    return {"independent": str(area/18), "best_coupled": str(F(1,6))}

def main():
    options = list(combinations(range(5), 2))
    counts = [verify(w) for n in range(1,5) for w in product(options, repeat=n)]
    tail = sum(comb(60, i)*F(1,6)**i*F(5,6)**(60-i) for i in range(12,61))
    print(json.dumps({
        "status": "modeled, no operational traffic",
        "ordered_fleets_on_four_slots": len(counts),
        "matching_interval_checks": sum(counts),
        "two_window_probability_any_rolling_overload": sharpness(),
        "60_identical_windows_independent_one_fixed_interval_prob_above_11": float(tail)
    }, indent=2))

if __name__ == "__main__":
    main()
