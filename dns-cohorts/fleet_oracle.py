"""Independent exact periodic replay of staggered, continuously queried caches.

Run from the command line with no arguments for small checks. No I/O to DNS.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fractions import Fraction
from itertools import product
from math import gcd


def replay(period, ttl, schedule, seeds=None):
    """Return fleet-mean interval and asymptotic peak via full countdown cycles.

    schedule lists (publication, absolute expiry) in one period.
    The latest published item is served, even across a backward expiry step.
    Each cache instance starts at its seed and refreshes exactly at expiry.
    """
    assert period >= 1 and ttl >= 1
    assert schedule and schedule[0][0] == 0
    bounds = [p for p, _ in schedule] + [period]
    assert all(a < b for a, b in zip(bounds, bounds[1:]))
    tick = []
    for (_, e), a, b in zip(schedule, bounds, bounds[1:]):
        assert e >= b
        tick.extend(min(ttl, e - t) for t in range(a, b))
    due = list(range(ttl) if seeds is None else seeds)
    assert due and min(due) >= 0
    history = {}
    batch = []
    while tuple(due) not in history:
        history[tuple(due)] = len(batch)
        events = [0] * period
        for i, d in enumerate(due):
            while d < period:
                events[d] += 1
                d += tick[d]
            due[i] = d - period
        batch.append((sum(events), max(events)))
    cycle = batch[history[tuple(due)]:]
    return (Fraction(len(due) * period * len(cycle), sum(n for n, _ in cycle)),
            max(p for _, p in cycle))


def uniform(R, T, V):
    return replay(R, T, [(0, V)])


def sweep(test, limit=20):
    """test(R,T,V) must return an exact pair (mean, peak)."""
    count = 0
    for R, T in product(range(1, limit+1), repeat=2):
        for V in range(R, R + T + 2):
            expected = uniform(R, T, V)
            observed = test(R, T, V)
            assert expected == observed, (R, T, V, expected, observed)
            count += 1
    return count


def checks():
    for T in range(2, 65):
        assert uniform(T-1, T, 2*T-3) == (T-1, T)
        assert uniform(T+1, T, 2*T-1) == (Fraction(T*T-1,T), 2)
    for R in range(1, 15):
        for T in range(1, 15):
            for D in range(-1, min(T, gcd(R,T))+1):
                assert uniform(R,T,R+T-D) == (T,max(1,D))
    # A later publication can expire earlier. Two valid start phases diverge.
    schedule = [(0, 8), (3, 5)]
    assert replay(4, 6, schedule, [0])[0] == 6
    assert replay(4, 6, schedule, [1])[0] == 4
    # Jittered signing with nondecreasing expiries over the period seam.
    cases = 0
    for P in range(2, 9):
        for b in range(1,P):
            for e in range(b,b+P):
                for f in range(max(e,P),e+P+1):
                    for T in range(1, 9):
                        s = [(0,e),(b,f)]
                        m = replay(P,T,s,[0])[0]
                        assert 2*m >= 1 + min(T,e,f-b)
                        assert all(replay(P,T,s,[u])[0] == m for u in range(1,P))
                        cases += 1
    print(cases, "two-publication calendars passed independent replay")


if __name__ == "__main__":
    checks()
