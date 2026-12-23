# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Balanced scalar tables with a sharp gap between pointwise and common optima."""
from fractions import Fraction
from math import lcm
import json


def _schedule(n, parallel):
    if parallel:
        for total in range(3, 2*n):
            yield [(total-j, j) for j in range(total//2+1, min(n, total-1)+1)]
    else:
        for j in range(2, n+1):
            for i in range(1, j):
                yield [(i, j)]


def _check(values, floor, parallel):
    if (not values or type(parallel) is not bool
            or any(type(x) not in (int, Fraction) for x in (*values, floor))
            or floor < 0 or values[-1] <= floor
            or any(a <= b for a, b in zip(values, values[1:]))):
        raise ValueError("Expected strictly decreasing exact scores above a nonnegative floor")


def roster(values, k=1, *, parallel=False, floor=0):
    """Construct one full linkage with k rows attaining at least values[k-1].

    Every choice of k in 1..n produces identical adjacent tables. Only the
    complete rows differ. Values are absolute integer or Fraction scores.
    """
    v = tuple(values)
    n = len(v)
    _check(v, floor, parallel)
    if type(k) is not int or not 1 <= k <= n:
        raise ValueError("Invalid witness size")
    spare = max(1, n//2) if parallel else 1
    rows = [[score] for score in (*v, *([floor]*spare))]
    if n == 1:
        return [row*2 for row in rows]  # Two identical columns in the one-level case.
    # Each lane holds one row at stage boundaries. The lane IDs are discarded.
    lanes = [None] + rows
    for pairs in _schedule(n, parallel):
        for row in rows:
            row.extend([row[-1]]*3)
        for z, (i, j) in enumerate(pairs, n+1):
            a, b = v[i-1], v[j-1]
            high, low, extra = lanes[i], lanes[j], lanes[z]
            if j <= k:  # Both selected. Exchange their boundary lanes.
                high[-3:] = a, b, b
                low[-3:] = b, a, a
                extra[-3:] = a, a, floor
                lanes[i], lanes[j] = low, high
            else:       # Preserve i. Send j to the floor.
                high[-3:] = a, a, a
                low[-3:] = b, a, floor
                extra[-3:] = a, b, b
                lanes[j], lanes[z] = extra, low
    return rows


def measure(values, *, parallel=False, floor=0):
    """Check all explicit witnesses and report the analytic common optimum."""
    from energy import transitions
    from flow import bounds

    v = tuple(values)
    _check(v, floor, parallel)
    scale = lcm(*(x.denominator for x in (*v, floor)))
    w = [int(x*scale) for x in v]
    f = int(floor*scale)
    rows = roster(w, parallel=parallel, floor=f)
    n = len(rows)
    tables = transitions(rows)
    best = 0
    for k, value in enumerate(w, 1):
        paths = roster(w, k, parallel=parallel, floor=f)
        if transitions(paths) != tables or bounds(tables, value)[1] != k:
            raise AssertionError("Witness margins or pointwise maximum")
        total = sum(map(min, paths))
        if total != n*f + k*(value-f):
            raise AssertionError("Unexpected common sum")
        best = max(best, total)
    envelope = n*f + sum(x-f for x in w)
    return dict(mode="parallel" if parallel else "serial", items=n,
                layers=len(rows[0]), levels=len(w)+1,
                pointwise=str(Fraction(envelope, scale)),
                common=str(Fraction(best, scale)), inflation=str(Fraction(envelope, best)))


if __name__ == "__main__":
    print(json.dumps([measure([Fraction(1, i) for i in range(1, n+1)], parallel=p)
                      for n in (2, 4, 8, 12) for p in (False, True)], indent=2))
