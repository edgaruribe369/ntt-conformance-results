# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""The minimum number of preselected interior ranks ruling out a count.

Increasing integer timestamps are the eligible event times. All ranks are
one-based. Both endpoints are shared at no cost. Tracks must respect their
own (quota, width) limits for every half-open interval, and agree at the
inspected ranks. The default model has two discrete tracks and a real clock.
No third-party packages, I/O or network calls.
"""
from bisect import bisect_left
from dataclasses import dataclass


def _int(x, lower):
    if type(x) is not int or x < lower:
        raise ValueError("expected an integer >= %d" % lower)
    return x


@dataclass(frozen=True)
class Track:
    """rules=( (quota,width), ... ). A real clock requires a positive gap."""
    discrete: bool
    rules: tuple


def model(g, k, w, base=0):
    """Spacing g, quota k per width w, physical gap base <= g."""
    _int(g, 1)
    _int(k, 1)
    _int(w, 0)
    if _int(base, 0) > g:
        raise ValueError("base exceeds spacing")
    return (Track(True, ((1, g),)),
            Track(True, ((1, base), (k, w))),
            Track(False, ((1, g), (k, w))))


def _prepare(t, r, tracks):
    _int(r, 1)
    t = tuple(t)
    if not t or any(type(x) is not int for x in t) or any(
            x >= y for x, y in zip(t, t[1:])):
        raise ValueError("expected a nonempty strictly increasing integer calendar")
    rules, discrete = [], []
    for track in tracks:
        if type(track.discrete) is not bool:
            raise ValueError("track kind")
        # Discrete integer labels are distinct, even with no explicit rule.
        best = {1: int(track.discrete)}
        for lag, width in track.rules:
            _int(lag, 1)
            _int(width, 0)
            if lag < r or lag == 1:
                best[lag] = max(best.get(lag, 0), width)
        if best[1] == 0:
            raise ValueError("a continuous track needs a positive minimum gap")
        rules.append(tuple(sorted(best.items())))
        discrete.append(track.discrete)
    if not any(discrete):
        raise ValueError("there must be at least one discrete track")
    return t, tuple(rules), tuple(discrete)


def histories(t, r, tracks, marks=()):
    """Earliest admissible simultaneous histories, or None if infeasible."""
    t, rules, discrete = _prepare(t, r, tracks)
    marks = set(marks)
    if any(type(j) is not int or not 1 < j < r for j in marks):
        raise ValueError("a mark must be an interior rank")
    marks.add(r)
    rows = [[t[0]] for _ in rules]
    for j in range(2, r + 1):
        raw = [max(row[-k]+w for k, w in rule if k < j)
               for row, rule in zip(rows, rules)]
        if j in marks:
            raw = [max(raw)]*len(rows)
        for row, x, finite in zip(rows, raw, discrete):
            if finite or j in marks:
                i = bisect_left(t, x)
                if i == len(t):
                    return None
                x = t[i]
            elif x > t[-1]:
                return None
            row.append(x)
    return tuple(map(tuple, rows))


def witness(t, r, g, k, w, marks=(), base=0):
    return histories(t, r, model(g, k, w, base), marks)


def _scan(spec, r, budget, recover):
    """Maximize one earliest coordinate at a time over all anchor sets."""
    t, rules, discrete = spec
    last = t[-1]
    # All times after the final candidate represent failure.
    extended = t+(last+1,)

    def snap(x):
        return extended[bisect_left(t, x)]

    memory = max(k for rule in rules for k, _ in rule)
    count = len(rules)
    # In path mode each entry is (time, linked list of marks).
    seed = (t[0], ())
    history = [None]*memory
    history[1 % memory] = [[seed]*(budget+1) for _ in rules]
    result = [None]
    for j in range(2, r+1):
        row = [[] for _ in rules]
        # Budgets already known to reject a prefix reject every extension.
        fail = result[-1]
        for b in range(budget+1):
            raw = []
            for p, rule in enumerate(rules):
                high, origin = t[0], ()
                for lag, width in rule:
                    if lag >= j:
                        break
                    x, path = history[(j-lag) % memory][p][b]
                    if x+width > high:
                        high, origin = x+width, path
                value = snap(high) if discrete[p] else min(high, last+1)
                raw.append((value, origin))
            # The terminal rank is always common. The first failing budget
            # rejects every longer length. A compatible prefix could
            # otherwise be made to end at the last candidate, for free.
            end, path = max(raw, key=lambda item: item[0])
            if end > last:
                if recover:
                    marks = []
                    while path:
                        mark, path = path
                        marks.append(mark)
                    return tuple(reversed(marks))
                fail = b
                break
            for p in range(count):
                if b and common[0] > raw[p][0]:
                    row[p].append(common)
                else:
                    row[p].append(raw[p])
            common = (snap(end), (j, path) if recover else ())
        if fail is not None:
            budget = fail-1
        result.append(fail)
        if budget < 0:
            return tuple(result+[0]*(r-j)) if not recover else ()
        history[j % memory] = row
    return None if recover else tuple(result)


def profile(t, r, tracks, limit=None):
    """For each count 1..r give the least exclusion budget or None.

    A finite limit truncates search. In that mode None means no obstruction
    within the supplied budget, which need not imply joint feasibility.
    """
    spec = _prepare(t, r, tracks)
    upper = max(0, r-2)
    if limit is not None:
        upper = min(upper, _int(limit, 0))
    return _scan(spec, r, upper, False)


def spectrum(t, r, g, k, w, base=0, limit=None):
    return profile(t, r, model(g, k, w, base), limit)


def obstruction(t, r, tracks):
    """Minimum-size rejecting mark set, or None if jointly feasible."""
    t, tracks = tuple(t), tuple(tracks)
    spec = _prepare(t, r, tracks)
    if histories(t, r, tracks, range(2, r)) is not None:
        return None
    # Exponential search keeps work near the first budget that rejects r.
    bound = 0
    while True:
        z = _scan(spec, r, bound, False)[-1]
        if z is not None:
            return _scan(spec, r, z, True)
        if bound >= r-2:
            raise ArithmeticError("failed to recover all-mark rejection")
        bound = min(r-2, 1+2*bound)


def minimum(t, r, g, k, w, base=0):
    return obstruction(t, r, model(g, k, w, base))


def ceiling(r, k):
    """Sharp universal upper bound on marks for an impossible count r>=2."""
    _int(r, 2)
    _int(k, 2)
    groups, tail = divmod(r-1, k+1)
    return 2*groups-int(tail == 0)


def switches(t, r, g, k, w, base=0):
    """One rejecting set from the joint greedy path. It need not be minimal.

    Returns None if the count is jointly feasible. Takes O(n + r log n)
    time for n eligible points. The stated ceiling is for k >= 2.
    """
    t, _, _ = _prepare(t, r, model(g, k, w, base))
    end = [t[0]]
    lag = [None]
    for i in range(1, r):
        need, step = end[-1]+g, 1
        if i >= k and end[-k]+w > need:
            need, step = end[-k]+w, k
        lag.append(step)
        j = bisect_left(t, need)
        if j == len(t):
            # A rejection for a shorter prefix is also one for r.
            marks = []
            while i:
                step = lag[i]
                i -= step
                if i and step != lag[i]:
                    marks.append(i+1)
            return tuple(reversed(marks))
        end.append(t[j])
    return None
