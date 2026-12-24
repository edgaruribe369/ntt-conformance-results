# SPDX-License-Identifier: MIT
"""Exact pre-signed response partitioning with piecewise-affine size tables.

Weights are nonnegative integer delivery counts. The B entries of sizes give
object bytes for cardinalities 1..B. Output group sizes apply after sorting
records by descending count. No cryptographic operations or network required.
"""
from itertools import accumulate


def _argmins(rows, cols, score):
    """SMAWK for leftmost row minima of a full Monge matrix."""
    if not rows:
        return {}
    live = []
    for c in cols:
        while live:
            r = rows[len(live) - 1]
            if score(r, c) >= score(r, live[-1]):
                break
            live.pop()
        if len(live) < len(rows):
            live.append(c)
    ans = _argmins(rows[1::2], live, score)
    pos = 0
    for t in range(0, len(rows), 2):
        r = rows[t]
        right = ans[rows[t+1]] if t+1 < len(rows) else live[-1]
        best = live[pos]
        while live[pos] != right:
            pos += 1
            if score(r, live[pos]) < score(r, best):
                best = live[pos]
        ans[r] = best
    return ans


def pieces(sizes):
    """Disjoint affine pieces (first, last, slope, intercept)."""
    a = 1
    while a <= len(sizes):
        d = sizes[a]-sizes[a-1] if a < len(sizes) else 0
        h = sizes[a-1]-d*a
        b = a
        while b < len(sizes) and sizes[b] == d*(b+1)+h:
            b += 1
        yield a,b,d,h
        a = b+1


def solve(weights, budget, sizes):
    """Return exact (delivery bytes, block lengths) without floating point."""
    n,B = len(weights),len(sizes)
    if not n or not B or type(budget) is not int or budget < 1 or n > budget*B:
        raise ValueError("infeasible batch dimensions")
    for seq in (weights,sizes):
        if any(type(u) is not int or u < 0 for u in seq):
            raise ValueError("nonnegative integers required")
    if any(a>b for a,b in zip(sizes,sizes[1:])):
        raise ValueError("size must be nondecreasing")
    L = min(budget,n)
    P = list(accumulate(sorted(weights,reverse=True),initial=0))
    segments = list(pieces(sizes))
    back = []
    prev = {0:0}
    for t in range(1,L+1):
        lo,hi = max(t,n-(L-t)*B),min(t*B,n-(L-t))
        oldlo,oldhi = min(prev),max(prev)
        now = {}
        cut = {}
        for a,b,d,h in segments:
            rows = range(max(lo,oldlo+a),min(hi,oldhi+b)+1)
            if not rows:
                continue
            cols = range(max(oldlo,rows[0]-b),min(oldhi,rows[-1]-a)+1)
            M = 2*(sizes[-1]+abs(h)+n*d)*P[-1]+1

            def score(j,i):
                k = j-i
                return prev[i]+(h+d*k)*(P[j]-P[i])+M*max(0,a-k,k-b)

            for j,i in _argmins(rows,cols,score).items():
                assert a <= j-i <= b
                cost = score(j,i)
                if j not in now or (cost,i) < (now[j],cut[j]):
                    now[j],cut[j] = cost,i
        assert len(now) == hi-lo+1
        back.append(cut)
        prev = now
    lengths = []
    j = n
    for cut in reversed(back):
        i = cut[j]
        lengths.append(j-i)
        j = i
    assert j == 0
    return prev[n],list(reversed(lengths))
