# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Minimal menu of guarded service opportunities for one hypothetical job."""
from collections import Counter, defaultdict
from heapq import heappush, heappop
import argparse
import json
from readout import archive, spans


def intervals(req,p,j,d):
    """Release tick sets for a fixed early marker in each eligible gap."""
    if p<1 or j<0 or d<0 or any(type(x)!=int for x in (p,j,d)):
        raise ValueError('job length, start jitter and deadline must be integer tick counts')
    t = req[0][0]
    windows = []
    if d < 2*j:
        return windows
    for (_,x),(y,_) in zip(req,req[1:]):
        if y-x>=p+2*j:
            windows.append((max(0,x-t+2*j-d),x-t+1))
    return windows


def menu(horizon, ranges, redundancy):
    """Minimum cardinality subset preserving all truncated overlap counts."""
    if redundancy<1 or horizon<1 or type(horizon)!=int or type(redundancy)!=int:
        raise ValueError('positive integer horizon and redundancy required')
    starts = defaultdict(list)
    ends = Counter()
    for i,(a,b) in enumerate(ranges):
        if not 0<=a<b<=horizon:
            raise ValueError('half-open range outside horizon')
        starts[a].append((-b,i))
        ends[b]+=1
    active = []
    candidates = []
    selected = []
    profile = Counter()
    count = 0
    marks = sorted(set(starts)|set(ends)|{0,horizon})
    for t,u in zip(marks,marks[1:]):
        count -= ends[t]
        while active and active[0]<=t:
            heappop(active)
        for pair in starts[t]:
            heappush(candidates,pair)
            count += 1
        need = min(count,redundancy)
        profile[need] += u-t
        while len(active)<need:
            neg,i = heappop(candidates)
            if -neg<=t:
                raise ArithmeticError('missing active interval')
            heappush(active,-neg)
            selected.append(i)
    return sorted(selected),[profile[k] for k in range(redundancy+1)]


def critical(req,p,d,red,numerator=1,denominator=2):
    """Largest nonnegative integer jitter meeting a specified coverage level."""
    if not 0<numerator<=denominator or denominator<1:
        raise ValueError("invalid fraction")
    horizon = req[-1][1]-req[0][0]
    lo,hi = -1,d//2+1
    while hi-lo>1:
        j = (lo+hi)//2
        _,counts = menu(horizon,intervals(req,p,j,d),red)
        if counts[-1]*denominator>=horizon*numerator:
            lo = j
        else:
            hi = j
    return lo


def experiment(requests):
    horizon = requests[-1][1]-requests[0][0]
    rows = []
    for p,j in [(100,50),(1000,50)]+[(500,j) for j in (0,40,50,60,70,71,80,90,100,120,200)]:
        for d in (1_000_000,10_000_000,60_000_000):
            windows = intervals(requests,p,j,d)
            single,x = menu(horizon, windows, 1)
            double,y = menu(horizon, windows, 2)
            if x[0]!=y[0] or sum(y)!=horizon:
                raise ArithmeticError('measure mismatch')
            rows.append(dict(task=p, jitter=j, deadline=d, markers=len(windows),
                             one=len(single),two=len(double),zero_one_multiple=y))
    gaps = Counter(y-x for (_,x),(y,_) in zip(requests,requests[1:]))
    limits = [dict(deadline=d,at_least_half=[critical(requests,500,d,r) for r in (1,2)])
              for d in (1_000_000,10_000_000)]
    return dict(total_ticks=horizon, requests=len(requests), frequent_gaps=gaps.most_common(10),
                half_coverage_jitter=limits, cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    with archive(args.path,args.download) as z:
        print(json.dumps({k:experiment(spans(z,k)) for k in
                          ['fidelity_vs_rate','full_state_tomography']},indent=2))
