# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent Cambridge witnesses and a deliberately wide computational control."""
from pathlib import Path
import argparse
import json
from statistics import median
from field import inputs,timed
from benchmark import measure,validate
from reserve import summary,coarse,merge,reserve
from adaptive import choose_adaptive,_plan,WIDTH_LIMIT
from fast_cost import choose_fast


def certificate(data):
    _, y = timed(data['3b_1.txt'],True)
    dx = [a-b for a,b in zip(y,y[1:])]
    trough = peak = 0
    for v in y:
        peak = max(v,peak)
        trough = max(trough,peak-v)
    rows=[]
    for w in [8,64,256]:
        pieces=[dx[i:i+w] for i in range(0,len(dx),w)]
        # Releasing all but one block provides a lower bound independent of the planner.
        after=[(0,0,0,0)]
        for block in reversed(pieces):
            after.append(merge(summary(block),after[-1]))
        before=(0,0,0,0)
        forced=[]
        for j,block in enumerate(pieces):
            if merge(merge(before,coarse(block)),after[-j-2])[3]>trough:
                forced.append(j+1)
            before=merge(before,summary(block))
        increases=[j+1 for j,block in enumerate(pieces) if min(block)<0]
        if (forced!=increases[1:] or reserve(pieces,forced)!=trough
                or choose_adaptive(pieces,trough)!=(len(forced),forced)):
            raise ValueError('Cambridge certificate disagreement')
        rows.append(dict(width=w,blocks=len(pieces),ordered=trough,coarse=reserve(pieces),
                         forced_count=len(forced),forced_blocks=forced))
    return rows


def stress():
    rows=[]
    for k in (32,128,1024):
        blocks = [(i,-i) for i in range(1,k+1)]
        for family,limit,prices in [('original',3*k//2,[(3*i+1)%7 for i in range(k)]),
                                    ('wide',2*k,None)]:
            job = (blocks,limit,prices)
            trace = []
            _plan(*job, WIDTH_LIMIT, trace)
            pair = [choose_fast,choose_adaptive]
            if validate(pair[0],[job]) != validate(pair[1],[job]):
                raise ValueError('cost disagreement')
            trials = {f.__name__:[] for f in pair}
            loops = max(2,2048//k)
            for _ in range(12):
                for f in pair:
                    trials[f.__name__].append(round(measure(f,[job],loops),6))
                pair.reverse()
            rows.append(dict(k=k,family=family,loops=loops,
                             fallback_at=len(trace) if max(trace)>WIDTH_LIMIT else None,
                             median_ms={n:median(t) for n,t in trials.items()},raw_ms=trials))
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--stress',action='store_true')
    a=p.parse_args()
    print(json.dumps(stress() if a.stress else certificate(inputs(a.folder)),indent=1))
