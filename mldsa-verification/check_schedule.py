# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact finite checks for reordering one visit per object in each window.

Only integer labels occur here. Count the first access of a visit. The cache is
empty initially and uses strict least-recently-used replacement. Run directly
with Python 3.10+ for deterministic, offline checks.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
import json


@lru_cache(maxsize=4096)
def _orders(capacity, initial, window):
    """Simulate every order, retaining the best score for each final state."""
    endings = {}
    for order in permutations(window):
        cache = list(initial)  # oldest first
        hits = 0
        for obj in order:
            if obj in cache:
                hits += 1
                cache.remove(obj)
            elif len(cache) == capacity:
                cache.pop(0)
            cache.append(obj)
        state = tuple(cache)
        endings[state] = max(hits, endings.get(state, 0))
    return tuple(endings.items())


def literal(capacity, windows):
    """Exact search over permutations, independent of the boundary formula.

    Two prefixes ending with the same ordered cache have identical choices of
    suffix and suffix rewards. Discarding the worse prefix is lossless.
    """
    scores = {(): 0}
    for window in windows:
        after = {}
        for start, score in scores.items():
            for end, hits in _orders(capacity, start, window):
                after[end] = max(after.get(end, 0), score + hits)
        scores = after
    return max(scores.values())


def boundary(capacity, windows, greedy=False):
    """Enumerate all adjacent-disjoint choices, or take the first full choice."""
    scores = {frozenset(): 0}
    for left, right in zip(windows, windows[1:]):
        after = {}
        for previous, score in scores.items():
            available = sorted((left & right) - previous)
            limit = min(capacity, len(available))
            if greedy:
                selected = frozenset(available[:limit])
                after[selected] = score + len(selected)
                continue
            for size in range(limit + 1):
                for ids in combinations(available, size):
                    selected = frozenset(ids)
                    after[selected] = max(after.get(selected, 0), score + size)
        scores = after
    return max(scores.values())


def fixed(capacity, d, m):
    """Constant *set* of d common IDs across m boundaries, all windows >= 2C."""
    return ((m + 1) // 2 * min(d, capacity)
            + m // 2 * min(capacity, max(d - capacity, 0)))


def check(actual, expected, case):
    if actual != expected:
        raise AssertionError((case, actual, expected))


def verify():
    report = {}
    for c in (1, 2):
        universe = range(2 * c + 1)
        options = [frozenset(s) for n in (2 * c, 2 * c + 1)
                   for s in combinations(universe, n)]
        varying = constant = 0
        # Every ordered sequence of four eligible windows on this universe.
        for windows in product(options, repeat=4):
            check(literal(c, windows), boundary(c, windows), (c, windows))
            varying += 1

        # All filler IDs are new, making each boundary intersection identical.
        for d in range(2 * c + 2):
            shared = frozenset(range(d))
            width = max(0, 2 * c - d)
            for m in range(1, 7):
                windows = tuple(shared.union(range(d + j*width, d + (j+1)*width))
                                for j in range(m + 1))
                expected = fixed(c, d, m)
                check(boundary(c, windows), expected, (c, d, m))
                check(literal(c, windows), expected, (c, d, m))
                constant += 1
        report[f"capacity_{c}"] = dict(four_window_cases=varying,
                                      fixed_intersection_cases=constant)

    # A lexicographic first choice consumes the sole ID needed at boundary 2.
    windows = tuple(map(frozenset, [(0, 1), (0, 1), (0, 2)]))
    check((boundary(1, windows, True), boundary(1, windows), literal(1, windows)),
          (1, 2, 2), "greedy")
    report["greedy_example"] = dict(greedy=1, optimal=2)

    # Equal intersection sizes alone do not justify the fixed-set expression.
    windows = tuple(map(frozenset, [(0, 1), (1, 2), (2, 3)]))
    check((fixed(1, 1, 2), boundary(1, windows), literal(1, windows)),
          (1, 2, 2), "changing identities")
    report["equal_size_different_ids"] = dict(fixed_formula=1, optimal=2)

    # Short middle window. Orders 2301, 012, 1203 retain 01 and then 12.
    windows = tuple(map(frozenset, [(0, 1, 2, 3), (0, 1, 2), (0, 1, 2, 3)]))
    check((boundary(2, windows), literal(2, windows)), (3, 4), "short window")
    report["short_middle_window"] = dict(disjoint_formula=3, optimal=4)
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
