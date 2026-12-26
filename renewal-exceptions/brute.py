"""Independent exhaustive review of shared backup preparation with crossed deadlines.

Only integer calendars are used. Run with Python 3.10+ and assertions enabled.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
from math import inf
from random import Random


@dataclass(frozen=True)
class Outage:
    first: int
    stop: int
    delay: int
    capacity: tuple


def subsets(items):
    for size in range(len(items) + 1):
        for selected in combinations(sorted(items), size):
            yield frozenset(selected)


def assignment(r, d, outage, selected):
    """Try actual slots in index order, with no interval inequalities or EDF."""

    @lru_cache(None)
    def place(i, slots):
        if i == outage.stop:
            return True
        first = r[i] if i in selected else r[i] + outage.delay
        for t in range(first, d[i]):
            if slots[t] > 0:
                new = slots[:t] + (slots[t] - 1,) + slots[t + 1:]
                if place(i + 1, new):
                    return True
        return False

    return place(outage.first, outage.capacity)


def rows_for(r, d, outages):
    """Enumerate all calendar intervals, including starts absent from job releases."""
    result = defaultdict(int)
    for case in outages:
        jobs = range(case.first, case.stop)
        for i in jobs:
            if r[i] + case.delay >= d[i]:
                result[frozenset([i])] = 1
        for b in range(1, len(case.capacity) + 1):
            for a in range(b):
                forced = sum(r[i] >= a and d[i] <= b for i in jobs)
                cap = sum(case.capacity[a:b])
                if forced > cap:
                    return None
                soft = frozenset(i for i in jobs
                                 if d[i] <= b and r[i] < a <= r[i] + case.delay)
                requirement = forced + len(soft) - cap
                if requirement > result.get(soft, 0):
                    result[soft] = requirement
    return dict(result)


def exceptions_by_lnds(d):
    """Tiny reference by enumerating subsequences."""
    jobs = frozenset(range(len(d)))
    kept = max((s for s in subsets(jobs)
                if sorted(d[i] for i in s) == [d[i] for i in sorted(s)]), key=len)
    return jobs - kept


def exceptions_by_holes(rows):
    return frozenset(i for row in rows for i in range(min(row), max(row))
                     if i not in row)


def greedy(ordinary, quotas):
    selected = set()
    for row, demand in sorted(quotas, key=lambda pair: max(pair[0], default=-1)):
        if demand > len(row):
            return None
        if row:
            assert row == {i for i in ordinary if min(row) <= i <= max(row)}
        deficit = max(0, demand - len(row & selected))
        selected.update(sorted(row - selected, reverse=True)[:deficit])
    return selected


def compressed_search(rows, jobs, exceptions, exact, totals):
    """Validate optimistic count credits, grouping, pruning, and convexity."""
    ordinary = jobs - exceptions
    k = len(exceptions)
    grouped = defaultdict(list)
    for i in exceptions:
        signature = frozenset(j for j, row in enumerate(rows) if i in row)
        grouped[signature].append(i)
    signatures = sorted(grouped, key=len, reverse=True)
    nested = all(a >= b for a, b in zip(signatures, signatures[1:]))
    prefix = [i for col in signatures for i in grouped[col]]
    personal = [inf] * (k + 1)
    for selected in exact:
        t = len(selected & exceptions)
        personal[t] = min(personal[t], len(selected))
    lower = []
    for t in range(k + 1):
        optimistic = [(row & ordinary, q - min(t, len(row & exceptions)))
                      for row, q in rows.items()]
        choice = greedy(ordinary, optimistic)
        bound = inf if choice is None else t + len(choice)
        assert bound <= personal[t]
        if nested:
            assert bound == personal[t]
            if choice is not None:
                assert frozenset(choice.union(prefix[:t])) in exact
        lower.append(bound)
        totals["per_count_checked"] += 1

    first = next(i for i, value in enumerate(lower) if value < inf)
    assert all(value < inf for value in lower[first:])
    assert all(lower[t] * 2 <= lower[t-1] + lower[t+1]
               for t in range(first + 1, k))
    assert all(lower[t+1] <= lower[t] + 1 for t in range(first, k))
    lo, hi = 0, k
    while lo < hi:
        mid = (lo + hi) // 2
        if lower[mid] - mid == lower[k] - k:
            hi = mid
        else:
            lo = mid + 1
    assert lo == max(i for i, value in enumerate(lower) if value == min(lower))
    best = lower[k]
    for counts in product(*(range(len(grouped[col]) + 1) for col in signatures)):
        t = sum(counts)
        if lower[t] >= best:
            totals["groups_pruned"] += 1
            continue
        picked = {i for col, count in zip(signatures, counts) for i in grouped[col][:count]}
        residual = [(row & ordinary, q - len(row & picked)) for row, q in rows.items()]
        choice = greedy(ordinary, residual)
        if choice is not None:
            assert frozenset(choice | picked) in exact
            best = min(best, t + len(choice))
        totals["groups_checked"] += 1
    optimum = min(map(len, exact))
    assert best == optimum
    assert optimum - min(lower) <= max(0, k - 1)
    totals["compressions"] += 1
    totals["nonempty_deletions"] += int(k > 0)
    totals["nested_nonempty"] += int(k > 0 and nested)
    totals["equal_columns"] += int(k > len(grouped))
    totals["strict_gap"] += int(optimum > min(lower))
    return lower


def check_instance(r, d, outages, totals):
    jobs = frozenset(range(len(d)))
    rows = rows_for(r, d, outages)
    exact = set()
    for selected in subsets(jobs):
        feasible = all(assignment(r, d, case, selected) for case in outages)
        supported = rows is not None and all(len(row & selected) >= q for row, q in rows.items())
        assert feasible == supported, (r, d, outages, selected)
        if feasible:
            exact.add(selected)
        totals["subsets"] += 1
    totals["instances"] += 1
    if rows is None:
        assert not exact
        totals["overloads"] += 1
        return None
    assert exact
    if list(d) != sorted(d):
        totals["feasible_crossed"] += 1
    holes = exceptions_by_holes(rows)
    lower = compressed_search(rows, jobs, holes, exact, totals)
    compressed_search(rows, jobs, exceptions_by_lnds(d), exact, totals)
    # Exercise a redundant deletion even when the ordinary rows are intervals.
    compressed_search(rows, jobs, jobs, exact, totals)
    return lower, min(map(len, exact))


def triangles(k):
    cases = []
    for i in range(0, 3*k, 3):
        cases.extend([Outage(i, i+2, 1, (1, 1, 0)),
                      Outage(i+1, i+3, 1, (1, 1, 0)),
                      Outage(i, i+3, 1, (1, 1, 1))])
    return (0,) * (3*k), (2, 3, 2) * k, cases


def connected_triangles(k):
    """Tight additive gap even on a connected instance with distinct releases."""
    n = 3 * k
    capacities = [0] * (2 * n + 1)
    capacities[n - 1] = capacities[2 * n - 1] = 1
    pairs = [Outage(i, i + 2, n, tuple(capacities)) for i in range(n - 1)]
    capacities[2 * n] = 1
    triples = [Outage(i, i + 3, n, tuple(capacities)) for i in range(0, n, 3)]
    return tuple(range(n)), (2 * n, 2 * n + 1, 2 * n) * k, pairs + triples


def main():
    assert __debug__
    rng = Random(130945)
    stats = Counter()
    for _ in range(1500):
        horizon = rng.randrange(2, 8)
        n = rng.randrange(1, 8)
        r = sorted(rng.choices(range(horizon), k=n))
        d = [rng.randrange(a+1, horizon+1) for a in r]
        cases = []
        for _ in range(rng.randrange(1, 5)):
            first, stop = sorted(rng.sample(range(n+1), 2))
            cases.append(Outage(first, stop, rng.randrange(horizon+2),
                                tuple(rng.randrange(3) for _ in range(horizon))))
        check_instance(r, d, cases, stats)
    print("Random cases", dict(sorted(stats.items())))
    for examples in (triangles, connected_triangles):
        for k in (1, 2, 3):
            instance = examples(k)
            rows = rows_for(*instance)
            assert exceptions_by_holes(rows) == frozenset(range(1, 3 * k, 3))
            lower, optimum = check_instance(*instance, Counter())
            assert lower == [2*k] + [k+t for t in range(1, k+1)]
            assert optimum == 2*k
            print(examples.__name__, k, "count bounds", lower, "optimum", optimum)


if __name__ == "__main__":
    main()
