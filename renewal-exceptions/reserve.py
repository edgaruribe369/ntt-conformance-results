"""Offline minimum advance preparation for alternative fallback calendars."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from dataclasses import dataclass
from itertools import accumulate


@dataclass(frozen=True)
class Incident:
    jobs: tuple[int, ...]
    delay: int
    capacity: tuple[int, ...]


class Overload(ValueError):
    """The tuple (scenario, start, end, forced, available) witnesses failure."""


def project(r, d, cases):
    """Return positive covering quotas, retaining the actual deadline order."""
    if len(r) != len(d) or any(type(x) is not int for x in (*r, *d)):
        raise ValueError("integer dates required")
    if any(start < 0 or start >= end for start, end in zip(r, d)):
        raise ValueError("empty or negative window")
    rows = {}
    for s, case in enumerate(cases):
        jobs = case.jobs
        if len(set(jobs)) != len(jobs) or any(type(i) is not int or not 0 <= i < len(r) for i in jobs):
            raise ValueError("invalid job set")
        if any(type(c) is not int or c < 0 for c in (*case.capacity, case.delay)):
            raise ValueError("invalid capacity or delay")
        if any(d[i] > len(case.capacity) for i in jobs):
            raise ValueError("missing capacity")
        starts = set()
        for i in jobs:
            starts.add(r[i])
            if r[i] + case.delay >= d[i]:
                rows[frozenset([i])] = 1
            else:
                starts.add(r[i] + case.delay)
        supply = list(accumulate(case.capacity, initial=0))
        for b in sorted({d[i] for i in jobs}):
            due = [i for i in jobs if d[i] <= b]
            for a in sorted(starts):
                if a >= b:
                    break
                hard = sum(r[i] >= a for i in due)
                room = supply[b] - supply[a]
                if hard > room:
                    raise Overload(s, a, b, hard, room)
                soft = frozenset(i for i in due if a - case.delay <= r[i] < a)
                q = hard + len(soft) - room
                if q > 0:
                    rows[soft] = max(rows.get(soft, 0), q)
    return rows


def simplify(rows):
    """Propagate mandatory columns, then remove implied rows."""
    forced = set()
    while True:
        old = len(forced)
        for support, q in rows.items():
            if q == len(support):
                forced.update(support)
        if len(forced) == old:
            break
        remaining = {}
        for support, q in rows.items():
            need = q - len(support & forced)
            if need > 0:
                key = support - forced
                remaining[key] = max(need, remaining.get(key, 0))
        rows = remaining
    keep = {}
    for support, q in sorted(rows.items(), key=lambda row: (len(row[0]), -row[1], sorted(row[0]))):
        if not any(k >= q and other <= support for other, k in keep.items()):
            keep[support] = q
    return forced, keep


def split(rows, order):
    """Delete every interior zero in an active row. Omit inactive columns."""
    active = set().union(*rows)
    order = [i for i in order if i in active]
    if len(order) != len(active) or set(order) != active:
        raise ValueError("need each active job exactly once")
    rank = {i: j for j, i in enumerate(order)}
    holes = set()
    for support in rows:
        cols = [rank[i] for i in support]
        holes.update(set(order[min(cols):max(cols) + 1]) - support)
    return [i for i in order if i not in holes], sorted(holes)


def certificate(rows, order):
    """Produce a lower bound, a feasible plan, and diagnostics for a unit-cost cover."""
    fixed, reduced = simplify(rows)
    core, extra = split(reduced, order)
    k = len(extra)
    positions = {i: j for j, i in enumerate(core)}
    extras = set(extra)
    demands = []
    for support, need in reduced.items():
        kept = sorted(positions[i] for i in support if i in positions)
        lo, end = (kept[0], kept[-1] + 1) if kept else (0, 0)
        if len(kept) != end - lo:
            raise AssertionError("noninterval core")
        demands.append((end, lo, need, len(support & extras)))
    demands.sort()
    cache = {}

    def solve(t):
        if t not in cache:
            chosen = set()
            for end, lo, need, count in demands:
                quota = need - min(count, t)
                if quota > end - lo:
                    cache[t] = None
                    return None
                left = quota - sum(j in chosen for j in range(lo, end))
                for j in range(end - 1, lo - 1, -1):
                    if left <= 0:
                        break
                    if j not in chosen:
                        chosen.add(j)
                        left -= 1
            cache[t] = {core[j] for j in chosen}
        return cache[t]

    cap = len(solve(k))
    low, high = 0, k
    while low < high:
        t = (low + high) // 2
        selected = solve(t)
        if selected is None or len(selected) > cap:
            low = t + 1
        else:
            high = t
    threshold = low
    selected = solve(threshold)
    plan = fixed | selected
    lower = len(plan) + threshold

    # A descending frequency order is a dominance order when the columns are nested.
    membership = {i: {j for j, row in enumerate(reduced) if i in row} for i in extra}
    ranked = sorted(extra, key=lambda i: (-len(membership[i]), i))
    nested = all(membership[i] >= membership[j] for i, j in zip(ranked, ranked[1:]))
    for i in ranked:
        if any(i in row and len(plan & row) < need for row, need in reduced.items()):
            plan.add(i)
    # Remove redundant exception choices, without changing the core.
    for i in reversed(ranked):
        if i in plan and all(len((plan - {i}) & row) >= q for row, q in reduced.items()):
            plan.remove(i)
    assert all(len(plan & row) >= q for row, q in rows.items())
    assert lower <= len(plan) <= lower + k - threshold
    assert not nested or len(plan) == lower
    return dict(fixed=len(fixed), active=len(reduced), exceptions=k, nested=nested,
                threshold=threshold, core_cost=cap, lower=lower, upper=len(plan),
                solves=len(cache), plan=sorted(plan))
