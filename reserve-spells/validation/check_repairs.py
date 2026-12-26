# SPDX-License-Identifier: MIT
"""Certify additions by packing pairwise disjoint necessary intervals."""
from bisect import bisect_left,bisect_right
from itertools import accumulate
import json
import sys

from certificates import longest
from check_spans import read_trace,supports


def packing(end,v,t,d,prior):
    retained=set(prior)
    prefix=list(accumulate((int(i in retained) for i in range(len(t))),initial=0))
    last=[bisect_left(t,stamp+300) for stamp in t]
    max_count=max(h-k for k,h in enumerate(last))
    left=[a for a,b,g in v]
    right=[b for a,b,g in v]
    by_end=[[] for _ in range(len(t)+1)]
    for x in [0]+right:
        if x>=end-d: break
        i,j=bisect_right(right,x),bisect_right(left,x+d)
        # Even a maximal blackout cannot leave fewer than two prior
        # supporters when the initial count exceeds max_count+1.
        if prefix[j]-prefix[i] > max_count+1:
            continue
        for k in range(i,j):
            h=min(last[k],j)
            residual=prefix[k]-prefix[i]+prefix[j]-prefix[h]
            if residual>=2: continue
            # After this blackout, two supporters are necessary because
            # one additional report can disappear. Every addition that
            # helps is inside the hull of the available indices.
            optional=[z for z in range(i,j) if not k<=z<h and z not in retained]
            assert len(optional)>=2-residual
            a,b=optional[0],optional[-1]+1
            by_end[b].append((a,2-residual))
    # A disjoint family permits summing the quotas without double counts.
    score=[0]
    for b in range(1,len(by_end)):
        score.append(max([score[-1]]+[score[a]+w for a,w in by_end[b]]))
    return score[-1]


def check(directory,plans,repairs):
    assert len(plans)==len(repairs)==6
    for row,delta in zip(plans,repairs,strict=True):
        route,level=row["route"],row["level"]
        ticks,xs=read_trace(directory,route)
        end,v=supports(ticks,xs,level,True)
        t=[k for k,x in zip(ticks,xs) if x>=level]
        prior=row["utc_at_common"]
        common=row["any_phase"]
        chosen=sorted(prior+delta)
        assert longest(end,v,t,chosen,"unknown")==common
        bound=packing(end,v,t,common,prior)
        assert bound==len(delta)
        print(route,level,"addition count and disjoint packing bound",bound)


if __name__=="__main__":
    if not __debug__: raise SystemExit("enable assertions")
    with open(sys.argv[2],encoding="utf-8") as source,open(sys.argv[3],encoding="utf-8") as extra:
        check(sys.argv[1],json.load(source),json.load(extra))
