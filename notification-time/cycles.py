# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Adaptive time queries and bounds from public duration summaries."""
from itertools import accumulate
from pathlib import Path
import json


def capacity(q, rounds):
    if rounds < 1 or q < 0:
        raise ValueError('invalid budget')
    d, r = divmod(q, rounds)
    return (1+d)**(rounds-r)*(2+d)**r


def threshold(n, rounds):
    lo, hi = -1, n-1
    while hi-lo > 1:
        m = (hi+lo)//2
        if capacity(m, rounds) >= n:
            hi = m
        else:
            lo = m
    return hi


def search(n, q, rounds, horizon, query):
    """Recover a heavy group by querying ranks 1..n-1. Returns batches and width.

    query takes a batch of ranks and returns their dates in order.
    Requires capacity >= n. Horizon starts at zero.
    """
    if n < 2 or horizon <= 0 or capacity(q, rounds) < n:
        raise ValueError('need a positive horizon and adequate budget')
    d, r = divmod(q, rounds)
    sizes = [1+d]*(rounds-r)+[2+d]*r
    left, right, a, b = 0, n, 0, horizon
    batches = []
    known = {0: 0, n: horizon}
    for s in sizes:
        if s == 1 or right-left == 1:
            continue
        parts = min(s, right-left)
        cuts = [left+(right-left)*i//parts for i in range(parts+1)]
        ranks = cuts[1:-1]
        times = [a, *query(ranks), b]
        if len(times) != len(cuts) or times != sorted(times):
            raise ValueError('inconsistent timestamps')
        batches.append(ranks)
        known.update(zip(cuts, times))
        j = max(range(parts), key=lambda k: times[k+1]-times[k])
        left, right, a, b = cuts[j], cuts[j+1], times[j], times[j+1]
    assert right-left == 1
    seq = sorted(known)
    width = sum(known[j]-known[i] for i, j in zip(seq, seq[1:]) if j-i > 1)
    return batches, width


def shortest(starts, horizon, k):
    """After the first batch, return indices of ends to read and residual width."""
    n = len(starts)
    if not n or not 0 <= k <= n or starts[0] != 0:
        raise ValueError('expected starts relative to a known origin')
    spans = [b-a for a, b in zip(starts, [*starts[1:], horizon])]
    if min(spans) < 0:
        raise ValueError('inconsistent starts')
    order = sorted(range(n), key=spans.__getitem__)
    return sorted(order[k:]), sum(spans[i] for i in order[:k])


def summary(durations, span, cutoffs):
    return dict(n=len(durations), span_us=span, active_us=sum(durations),
                cases=[dict(deadline_us=t, slow_requests=sum(v > t for v in durations),
                            bad_us=sum(max(0, v-t) for v in durations)) for t in cutoffs])


def balance(n, total):
    a, r = divmod(total, n)
    return [a]*(n-r)+[a+1]*r


def fill(values, extra):
    """Distribute integer slack across the shortest entries first."""
    v = sorted(values)
    for i in range(1, len(v)):
        cost = i*(v[i]-v[i-1])
        if extra < cost:
            return balance(i, i*v[i-1]+extra)+v[i:]
        extra -= cost
    return balance(len(v), len(v)*v[-1]+extra)


def envelope(report):
    n, active, span = report['n'], report['active_us'], report['span_us']
    if n < 1 or active > span:
        raise ValueError('invalid report')
    tails = [(0, n, active)]
    for row in report['cases']:
        t, count = row['deadline_us'], row['slow_requests']
        if not tails[-1][0] < t <= span:
            raise ValueError('invalid cutoff')
        tails.append((t, count, row['bad_us']+t*count))
    tails.append((span, 0, 0))
    concentrated, equal = [], []
    for (t, c, s), (u, d, a) in zip(tails, tails[1:]):
        h, total, lo = c-d, s-a, t+1
        if h < 0 or not lo*h <= total <= u*h:
            raise ValueError('inconsistent bucket')
        if h:
            equal.extend(balance(h, total))
            spare = total-lo*h
            for _ in range(h):
                step = min(spare, u-lo)
                concentrated.append(lo+step)
                spare -= step
    slack = span-active
    concentrated.sort()
    concentrated[-1] += slack
    high = fill(equal, slack)
    return [list(accumulate(v, initial=0)) for v in (concentrated, high)]


def analysis(report):
    n, T = report['n'], report['span_us']
    low, high = envelope(report)
    return dict(thresholds={str(r): threshold(2*n, r) for r in (1, 2, 3, 4, 8, 16)},
                allowances={str(p): dict(
                    worst=n*p//100,
                    certified=max(k for k, v in enumerate(high) if 100*v <= T*p),
                    possible=max(k for k, v in enumerate(low) if 100*v <= T*p))
                    for p in (1, 5, 10, 20, 25, 50)},
                widths={str(k): [low[k], high[k]] for k in
                        sorted({n//4, n//2-1, n//2, n-n//4, n-report['cases'][0]['slow_requests']})})


def reports():
    return json.loads(Path(__file__).with_name('moments.json').read_text())


if __name__ == '__main__':
    print(json.dumps({key: analysis(r) for key, r in reports().items()}, indent=2))
