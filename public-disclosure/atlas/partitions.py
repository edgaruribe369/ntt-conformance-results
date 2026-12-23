# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact overlap and prefix compatibility for iid uniform subset queries.

The simulator generates the full labeled transcript. It can reweight label
histories. Only the genuine distribution makes fresh uniform subset draws.
All computations use integers and fractions. No external inputs or services.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import json
from math import comb


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


@lru_cache(None)
def children(q, k, h):
    """Number of each positive child size across all next queries and tags."""
    result = Counter()
    for j in range(max(0, h + k - q), min(h, k) + 1):
        multiplicity = comb(h, j) * comb(q-h, k-j)
        for size in (j, h-j):
            if size:
                result[size] += multiplicity
    check(sum(i*c for i, c in result.items()) == h * comb(q, k), "partition")
    return result


@lru_cache(None)
def counts(q, k, t, start=None):
    """Unnormalized counts of nonempty tagged atoms starting in a given cell."""
    state = Counter({q if start is None else start: 1})
    for _ in range(t):
        out = Counter()
        for h, n in state.items():
            for j, c in children(q, k, h).items():
                out[j] += n*c
        state = out
    return state


def radius(q, k, t):
    """Fixed-horizon optimum by taking the largest m**t classes."""
    m = comb(q, k)
    left, score = m**t, 0
    for h, n in sorted(counts(q, k, t).items(), reverse=True):
        take = min(n, left)
        score += h * take
        left -= take
        if not left:
            return 1 - F(score, q*m**t), h
    raise ArithmeticError("not enough capacity")


def compatible(q, k, times):
    """Backward feasibility in units of a raw label history's probability."""
    m = comb(q, k)
    times = set(times)
    future = None
    for t in range(max(times), -1, -1):
        cutoff = radius(q, k, t)[1] if t in times else None
        intervals = {}
        for h in counts(q, k, t):
            if future is None:
                lo, hi = F(0), F(1)
            else:
                lo, hi = (sum(n * future[j][i] for j, n in children(q, k, h).items()) / m
                          for i in range(2))
            if cutoff is not None:
                lo = max(lo, F(h > cutoff))
                hi = min(hi, F(h >= cutoff))
            if lo > hi:
                return False
            intervals[h] = (lo, hi)
        future = intervals
    low, high = future[q]
    return low <= 1 <= high


def tail_start(q, k):
    """A sufficient time for singleton marginal value, via expected pair count."""
    same = 1 - F(2*k*(q-k), q*(q-1))
    t, bound = 0, F(comb(q, 2))
    while bound >= 1:
        t, bound = t+1, bound*same
    return t


def all_times(q, k):
    """Exact finite decision for 1<=k<q. Test early times and repeated cells."""
    if not 1 <= k < q:
        raise ValueError("require 1 <= k < q")
    t = tail_start(q, k)
    m = comb(q, k)
    early = compatible(q, k, range(1, t+1))
    late = all(sum(n for j, n in children(q, k, h).items() if j > 1) <= m
               for h in counts(q, k, t) if h > 1)
    # For subset queries, every reachable cell is a subset of a first cell.
    # Checking the two first cells suffices since child counts are monotone.
    check(late == all(sum(n for j, n in children(q, k, h).items() if j > 1) <= m
                      for h in (k, q-k)), "monotone tail test")
    return early and late


def pieces(q, k, s, t):
    """Pair of marginal overlap payoffs per descendant capacity unit."""
    if not 1 <= s < t:
        raise ValueError("require ordered positive horizons")
    m = comb(q, k)
    result = Counter()
    for h, parents in counts(q, k, s).items():
        left = m**(t-s)
        for j, n in sorted(counts(q, k, t-s, h).items(), reverse=True):
            take = min(n, left)
            if take:
                result[h, j] += parents * take
            if n > take:
                result[0, j] += parents * (n-take)
            left -= take
        check(not left, "parent capacity")
    return result


def frontier(q, k, s, t):
    """All efficient vertices as pairs of excess TV, in increasing early cost."""
    seg = pieces(q, k, s, t)
    # Ratios of early weight to late weight where marginal values can cross.
    slopes = {F(0)}
    for (a, b), (c, d) in combinations(seg, 2):
        if a != c and (d-b)*(a-c) > 0:
            slopes.add(F(d-b, a-c))
    need = comb(q, k)**t
    base = [radius(q, k, u)[0] for u in (s, t)]
    vertices = set()
    # At a tie take the largest early value. This selects the vertex just
    # after the breakpoint as the weight on the earlier horizon increases.
    for w in slopes:
        left, x, y = need, 0, 0
        for a, b in sorted(seg, key=lambda p: (p[0]*w+p[1], p[0]), reverse=True):
            n = min(left, seg[a, b])
            left, x, y = left-n, x+n*a, y+n*b
            if left == 0:
                break
        vertices.add((1-F(x, q*need)-base[0], 1-F(y, q*need)-base[1]))
    curve = sorted(vertices)
    check(curve[0][0] == curve[-1][1] == 0, "individual optima")
    check(all(a < c and b > d for (a,b), (c,d) in zip(curve, curve[1:])),
          "strict monotonicity")
    return curve


def report(q, k, s, t):
    curve = frontier(q, k, s, t)
    check(compatible(q, k, [s, t]) == (len(curve) == 1), "two algorithms")
    return dict(q=q, k=k, times=[s, t], radii=[str(radius(q, k, u)[0]) for u in (s, t)],
                excess_vertices=[[str(x), str(y)] for x, y in curve])


def run():
    cases = [(5,2,1,2), (5,2,2,3), (5,2,1,3), (7,3,1,2),
             (6,3,1,3), (7,3,1,3), (8,4,3,4), (9,3,6,7), (12,4,2,4)]
    results = [report(*args) for args in cases]
    table = {}
    for q in range(2, 17):
        table[str(q)] = [k for k in range(1, q) if all_times(q, k)]
    return dict(model="Uniform iid k-subsets, binary tag, arbitrary simulated label law",
                units="TV distances as rational numbers",
                all_horizons_feasible_k_by_q=table, examples=results)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
