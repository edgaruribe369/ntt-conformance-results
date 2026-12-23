# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Balanced adjacent tables with incompatible maxima across ordinal thresholds."""
from collections import Counter
from fractions import Fraction
import json

from flow import bounds


def roster(d):
    """A complete roster of 2M-1 rows at 2M+2 layers, where M=2**d."""
    if type(d) is not int or d < 0:
        raise ValueError("Expected a nonnegative integer depth")
    m = 1 << d
    rows = []
    for i in range(1, m+1):
        first = (i-1) & -(i-1) if i > 1 else m
        last = i & -i
        row = [first] + [m+i] * (2*m) + [last]
        row[2*i-1] = row[2*i] = m
        rows.append(tuple(row))
    for i in range(1, m):
        bridge = [0] * (2*m+2)
        bridge[2*i] = bridge[2*i+1] = m
        rows.append(tuple(bridge))
    return rows


def tables(rows):
    layers = list(zip(*rows))
    return [[(x, y, n) for (x, y), n in sorted(Counter(zip(a, b)).items())]
            for a, b in zip(layers, layers[1:])]


def verify_depth(d):
    rows = roster(d)
    m = 1 << d
    pairs = tables(rows)
    ceilings = []
    for t in range(1, m+1):
        width = 1 << (t-1).bit_length()
        _, hi = bounds(pairs, t)
        if hi != m // width:
            raise AssertionError((d, t, hi))
        ceilings.append(hi)
    # A positive path owns at least its minimum score in distinct unit gates.
    # The input roster realizes M, certifying equality with that analytic bound.
    realized = sum(min(row) for row in rows)
    if realized != m or 2 * sum(ceilings) != m * (2+d):
        raise AssertionError("Unexpected survivor sum")
    dyadic_sum = sum(ceilings[(1 << j)-1] for j in range(d+1))
    return dict(d=d, m=m, items=len(rows), layers=len(rows[0]),
                independent_maxima=ceilings, sum_independent=sum(ceilings),
                best_simultaneous_sum=realized,
                ratio=str(Fraction(realized, sum(ceilings))),
                dyadic_cutoffs_only_ratio=str(Fraction(realized, dyadic_sum)))


if __name__ == "__main__":
    print(json.dumps([verify_depth(d) for d in range(6)], indent=2))
