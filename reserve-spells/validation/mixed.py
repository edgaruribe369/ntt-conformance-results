# SPDX-License-Identifier: MIT
"""Independent mixed-erasure audit of eligible report indices.
Use 0-based indices in the ordered list of reports at or above the threshold.
All time outputs are in units of 1/950 second.
"""
from itertools import groupby
from pathlib import Path
import json
import random
import sys
from check_spans import supports,read_trace,FILES


def worst(end, eligible, selected):
    """Delete a whole batch and up to one additional report. Empty allowed."""
    indices = list(selected)
    if not all(type(i) is int and 0<=i<len(eligible) for i in indices):
        raise ValueError("invalid eligible index")
    if any(i>=j for i,j in zip(indices,indices[1:])):
        raise ValueError("please supply strictly increasing indices")
    n = len(indices)
    if not n:
        return end,None,None
    best = 0,None,None
    start = 0
    for group, items in groupby(indices,lambda i:eligible[i][2]):
        stop = start+sum(1 for _ in items)
        # A longest uncovered component is bounded by survivors (or horizon
        # edges). Inside the omitted consecutive run at most one index can
        # be outside the erased batch. Expand deletion to a full batch plus
        # the immediately preceding or following report, clipping at edges.
        for a,b in [(max(0,start-1),stop),(start,min(n,stop+1))]:
            left = eligible[indices[a-1]][1] if a else 0
            right = eligible[indices[b]][0] if b<n else end
            if right-left>best[0]:
                extra = indices[a] if a<start else indices[stop] if b>stop else None
                best = (right-left,group,extra)
        start=stop
    return best


def brute(end, eligible, selected):
    best = 0
    for group in {None}|{eligible[i][2] for i in selected}:
        for extra in [None]+list(selected):
            start = 0
            for i in selected:
                a,b,g=eligible[i]
                if g!=group and i!=extra:
                    best=max(best,a-start)
                    start=max(start,b)
            best=max(best,end-start)
    return best


def test_small():
    rng = random.Random(852097)
    for _ in range(5000):
        intervals=[]
        a,b,g=0,0,0
        for _ in range(rng.randint(0,20)):
            a+=rng.randrange(5)
            b=max(a,b+rng.randrange(5))
            g+=rng.randrange(2)
            intervals.append((a,b,g))
        end=b+rng.randrange(5)
        indices=[i for i in range(len(intervals)) if rng.randrange(4)]
        got,group,extra=worst(end,intervals,indices)
        assert got==brute(end,intervals,indices)
        left=0
        witness=0
        for i in indices:
            x,y,k=intervals[i]
            if i!=extra and k!=group:
                witness=max(witness,x-left)
                left=y
        assert max(witness,end-left)==got


def study(directory):
    results=[]
    for route in FILES:
        ts,xs=read_trace(directory,route)
        for level in (120000,600000,960000):
            end,intervals=supports(ts,xs,level,True)
            length,group,extra=worst(end,intervals,range(len(intervals)))
            results.append(dict(route=route,level=level,supports=len(intervals),
                                longest=length,batch=group,extra=extra))
    return results


if __name__=="__main__":
    if not __debug__: raise SystemExit("enable assertions")
    test_small()
    print(json.dumps(study(Path(sys.argv[1])),indent=2))
