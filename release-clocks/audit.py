# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact cumulative disagreement and worst residual widths after one timestamp check.

Each side is (initial_inventory, [(lo, hi, next_inventory), ...]) in fixed
publication or adoption order. Use integer ticks within [start, end]. Closed
windows permit equality. All updates at a single tick apply in input order.
The default cost counts different identities for sets or unsigned bit masks.
A supplied metric must be a pure function of the two inventories with integer
or rational output, and can be asymmetric. No network or file access.
"""
from bisect import bisect_left, bisect_right
from fractions import Fraction


def _prepare(history, start, end):
    first, events = history
    states = [first]
    earliest, latest, given = [], [], set()
    last = start
    for lo, hi, inv in events:
        if type(lo) is not int or type(hi) is not int or not start <= lo <= hi <= end:
            raise ValueError("window must use integer ticks inside the horizon")
        given.update((lo,hi))
        last = max(lo, last)
        if hi < last:
            raise ValueError("incompatible event order")
        earliest.append(last)
        latest.append(hi)
        states.append(inv)
    for i in range(len(latest)-2, -1, -1):
        latest[i] = min(latest[i], latest[i+1])
    return states, earliest, latest, given


def _active(side, t):
    return range(bisect_left(side[2], t), bisect_right(side[1], t)+1)


def _diff(a, b):
    if type(a) is int and type(b) is int:
        if min(a,b) < 0:
            raise ValueError("expected unsigned bit masks")
        return (a ^ b).bit_count()
    return len(a ^ b)


def _merge(x, y):
    if x is None:
        return y
    if y is None:
        return x
    return min(x[0], y[0]), max(x[1], y[1])


def _join(x, y):
    return x[0]+y[0], x[1]+y[1]


def audit(left, right, start, end, metric=None):
    """Return min and max areas, witnessing timestamps and single-check profiles.

    'left' and 'right' each list one profile per event. Rows [t, min, max]
    condition on the event occurring at a feasible endpoint t. 'residual'
    lists worst conditional widths for each event on the left and right.
    Timestamps not at retained endpoints cannot make that worst width larger.
    """
    if type(start) is not int or type(end) is not int or start >= end:
        raise ValueError("expected increasing integer horizon endpoints")
    A = _prepare(left,start,end)
    B = _prepare(right,start,end)
    n,m = len(A[1]),len(B[1])
    metric = _diff if metric is None else metric
    knots = sorted({start,end,*A[3],*B[3]})
    layers = [(t,_active(A,t),_active(B,t)) for t in knots]
    rates = {}

    def delay(bands, i, j, length):
        if (i,j) not in bands:
            return None
        if (i,j) not in rates:
            c = metric(A[0][i],B[0][j])
            if type(c) is not int and not isinstance(c,Fraction):
                raise TypeError("metric must return int or Fraction")
            rates[i,j] = c
        a,b = bands[i,j]
        cost = rates[i,j]*length
        return a+cost,b+cost

    before = []
    past, last = {(0,0):(0,0)},start
    for t,rows,cols in layers:
        now = {}
        for i in rows:
            for j in cols:
                bounds = _merge(now.get((i-1,j)), now.get((i,j-1)))
                now[i,j] = _merge(bounds, delay(past,i,j,t-last))
        before.append(now)
        past,last = now,t
    full = past[n,m]

    def recover(k):
        a,b = [],[]
        i,j = n,m
        for r in range(len(layers)-1,-1,-1):
            vals = before[r]
            target = vals[i,j][k]
            t = knots[r]
            while True:
                if (i-1,j) in vals and vals[i-1,j][k]==target:
                    a.append(t)
                    i -= 1
                elif (i,j-1) in vals and vals[i,j-1][k]==target:
                    b.append(t)
                    j -= 1
                else:
                    break
        if i or j:
            raise RuntimeError("incomplete recovery")
        return [a[::-1], b[::-1]]

    lo_times, hi_times = recover(0), recover(1)
    profiles = [[[] for _ in range(n)], [[] for _ in range(m)]]
    future,last = {(n,m):(0,0)},end
    for t,rows,cols in reversed(layers):
        prefix = before.pop()
        now = {}
        left_band, right_band = {},{}
        for i in reversed(rows):
            for j in reversed(cols):
                bounds = _merge(now.get((i+1,j)), now.get((i,j+1)))
                now[i,j] = _merge(bounds, delay(future,i,j,last-t))
                if i > rows.start:
                    x = _join(prefix[i-1,j],now[i,j])
                    left_band[i-1] = _merge(left_band.get(i-1), x)
                if j > cols.start:
                    y = _join(prefix[i,j-1],now[i,j])
                    right_band[j-1] = _merge(right_band.get(j-1), y)
        for side, layer in zip(profiles,(left_band,right_band)):
            for e,band in layer.items():
                side[e].append([t,*band])
        future,last = now,t
    if future[0,0] != full:
        raise RuntimeError("forward and reverse passes disagree")
    residual = [[],[]]
    for side, widths in zip(profiles,residual):
        for profile in side:
            profile.reverse()
            widths.append(max(mx-mn for _,mn,mx in profile))
    return dict(min=full[0],max=full[1],min_times=lo_times,max_times=hi_times,
                left=profiles[0],right=profiles[1],residual=residual)
