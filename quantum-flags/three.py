"""Exact finite-count checks, Python 3.9+ standard library only.

Enumerate sign words, likelihood breakpoints and all two-atom vertices.
Compare whole piecewise-linear curves, not a grid of budgets.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from itertools import product
from math import prod, gcd


def likelihoods(m, r):
    return [prod(1 + r*s for s in word) for word in product((-1, 1), repeat=m)]


def cost(row, t):
    return sum(max(L-t, F(0)) for L in row) / len(row)


def moves(m, r):
    row = likelihoods(m, r)
    base = cost(row, F(1))
    # The zero move is included separately in every polygon.
    return [(t-1, base-cost(row, t)) for t in sorted(set(row) | {F(0)}) if t != 1]


def polygon(rows):
    # Extreme points with mean move zero have at most two atoms.
    # The mass constraint on positive moves becomes the horizontal coordinate.
    pts = {F(0): F(0)}
    atoms = [a for row in rows for a in row]
    for d, g in atoms:
        for f, h in atoms:
            if d < 0 < f:
                e = -d*f/(f-d)
                gain = (f*g-d*h)/(f-d)
                pts[e] = max(pts.get(e, F(0)), gain)
    hull = []
    for e, gain in sorted(pts.items()):
        if hull and gain <= hull[-1][1]:
            continue
        while len(hull) > 1:
            (a, b), (c, d) = hull[-2:]
            if (d-b)*(e-c) > (gain-d)*(c-a):
                break
            hull.pop()
        hull.append((e, gain))
    return hull + [(F(1), hull[-1][1])]


def value(curve, e):
    for (a, b), (c, d) in zip(curve, curve[1:]):
        if a <= e <= c:
            return b + (e-a)*(d-b)/(c-a)
    raise ValueError(e)


def check(r):
    rows = [moves(m, r) for m in (1, 2, 3)]
    all_counts = polygon(rows)
    pairs = [polygon([rows[i], rows[j]]) for i, j in [(0, 1), (0, 2), (1, 2)]]
    x, y = max(F(0), r*(r*r+r-1)), r*r
    a, b = r*x/(r+x), r*y/(r+y)
    strict = 0 < 3*a < 2*b
    assert strict == (r*r+r > 1 and r*r+3*r < 3)
    # Expected breakpoints and the sole possible positive-budget crossing
    # of the two terms in the claimed two-length envelope.
    zero = (F(0), F(0))
    left, right = (a, 3*a/8), (b, b/4)
    if not x:
        expected = [zero, right]
    elif strict:
        expected = [zero, left, right]
    else:
        expected = [zero, left]
    expected.append((F(1), expected[-1][1]))
    assert all_counts == expected, (r, all_counts, expected)
    knots = {F(0), a, b, 3*a/2, F(1)}
    for curve in pairs:
        knots.update(e for e, _ in curve)
    for e in knots:
        got = [value(curve, e) for curve in pairs]
        assert got[0] == min(e, b)/4 and got[1] == 3*min(e, a)/8
        assert got[2] <= max(got[:2])
    return strict


def example():
    r, eps = F(2, 3), F(1, 10)
    p = [F(3, 20), F(1, 10), F(3, 4)]
    q = [F(1, 4), F(1, 18), F(25, 36)]
    assert sum(p) == sum(q) == 1 and sum(abs(u-v) for u, v in zip(p, q))/2 == eps
    rows = [likelihoods(m, r) for m in (1, 2, 3)]
    matched = sum(u*cost(row, F(1)) for u, row in zip(p, rows))
    moved = sum(u*cost(row, v/u) for u, v, row in zip(p, q, rows))
    assert matched == F(313, 720) and moved == F(29, 72)
    atoms = [moves(m, r) for m in (1, 2, 3)]
    gain = value(polygon(atoms), eps)
    two = max(value(polygon(atoms[:i]+atoms[i+1:]), eps) for i in range(3))
    assert gain == matched-moved == F(23, 720) and two == F(1, 40)
    print(f"r={r}, budget={eps}, matched={matched}, moved={moved}")
    print(f"three={gain}, two={two}, gap={gain-two}, relative={gain/two-1}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable the assertions")
    example()
    results = [check(F(i, k)) for k in range(1, 49) for i in range(1, k+1)
               if gcd(i, k) == 1]
    print(f"{len(results)} rational biases, full budget curves checked")
    print(f"{sum(results)} biases have a strict three-length interval")
