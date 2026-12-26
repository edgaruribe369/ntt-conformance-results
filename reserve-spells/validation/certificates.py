# SPDX-License-Identifier: MIT
"""Check published archive choices by independent gap scans and necessary quotas."""
from bisect import bisect_left,bisect_right
from collections import deque
from itertools import product
import json
import sys

from check_spans import FILES,read_trace,supports


def bounds(times,mode):
    # Maximal span of the first erasure given the left or right touched
    # report. Each returned pair uses half-open indices.
    if mode=="isolated":
        return [(i,i+1) for i in range(len(times))]
    if mode=="utc":
        labels=[t//300 for t in times]
        return [(bisect_left(labels,t),bisect_right(labels,t)) for t in labels]
    assert mode=="unknown"
    return [(bisect_right(times,t-300),bisect_left(times,t+300)) for t in times]


def longest(end,eligible,times,ids,mode):
    assert all(type(i) is int and 0<=i<len(times) for i in ids)
    assert all(i<j for i,j in zip(ids,ids[1:]))
    # A maximal run of missing safe reports can be enlarged to the main
    # erased block and one adjacent report. The extra report can occur
    # just before or just after the block. In the movable case anchor the
    # blackout to the first affected time, extending to the right.
    n=len(ids)
    if not n: return end
    gap=0
    for i,(left,right) in enumerate(bounds([times[h] for h in ids],mode)):
        a=left if mode=="utc" else i
        for start,stop in [(max(0,a-1),right),(a,min(n,right+1))]:
            l=eligible[ids[start-1]][1] if start else 0
            r=eligible[ids[stop]][0] if stop<n else end
            gap=max(gap,r-l)
    return gap


def lower(end,intervals,times,d,mode,exception=False):
    """Quota relaxation, tightness to be checked on each individual input."""
    if d>=end: return 0
    n=len(intervals)
    edges=[[(i+1,0)] for i in range(n)]+[[]]
    for i in range(1,n+1): edges[i].append((i-1,-1))
    trim=bounds(times,mode)
    l=[a for a,b,g in intervals]
    r=[b for a,b,g in intervals]
    # With x < end-d, no survivor with R>x and L<=x+d would force
    # a gap strictly larger than d. For our two-loss scenarios at least
    # three supporters must be selected, and two must remain after
    # deleting the left or right edge block alone.
    for x in [0]+r:
        if x>=end-d: break
        i=bisect_right(r,x)
        j=bisect_right(l,x+d)
        assert 0<=i<j<=n
        edges[i].append((j,3))
        if mode!="isolated":
            assert trim[i][1]<j and trim[j-1][0]>i
            edges[trim[i][1]].append((j,2))
            edges[i].append((trim[j-1][0],2))
    # Each path's weight lower-bounds the difference in selected prefix
    # counts. Returning n+1 also certifies a branch infeasible by a
    # prefix exceeding its length. All labels are integer and bounded.
    def propagate():
        v=[-1]*len(edges)
        v[0]=0
        q=deque([0])
        while q:
            u=q.popleft()
            for w,c in edges[u]:
                if v[w]<v[u]+c:
                    v[w]=v[u]+c
                    if v[w]>w:
                        return n+1
                    q.append(w)
        return v[-1]

    base=propagate()
    if not exception:
        return base
    # Two archived split witnesses. For each, a legal blackout deletes
    # a middle block [k,h) of [i,j). Thus a viable subset must retain
    # at least two on the two wings together. For any integer q=1,2,
    # it has >=q on the left or >=3-q on the right.
    assert mode=="unknown"
    splits=[]
    for x,k,q in [(1593397040,15297,1),(1592805570,15294,2)]:
        assert 0<=x<end-d
        i=bisect_right(r,x)
        j=bisect_right(l,x+d)
        h=bisect_left(times,times[k]+300)
        assert i<k<h<j
        splits.append(((i,k,q),(h,j,3-q)))
    values=[]
    for branch in product(*splits):
        for u,v,c in branch:
            edges[u].append((v,c))
        values.append(propagate())
        for u,v,c in reversed(branch):
            edges[u].pop()
    print("COW 120000 base bound",base,"four branch bounds",values)
    return max(base,min(values))


def verify(directory,rows):
    assert len(rows)==6
    pending={(route,level) for route in FILES for level in (120000,600000,960000)}
    for row in rows:
        route,level=row["route"],row["level"]
        pending.remove((route,level))
        ticks,xs=read_trace(directory,route)
        end,iv=supports(ticks,xs,level,True)
        t=[k for k,x in zip(ticks,xs) if x>=level]
        n=len(t)
        assert n==row["eligible"]==len(iv)
        D0=longest(end,iv,t,range(n),"utc")
        D=longest(end,iv,t,range(n),"unknown")
        stops=[0]+[v[1] for v in iv]
        starts=[v[0] for v in iv]+[end]
        assert row["no_loss"]==max(0,max(a-b for a,b in zip(starts,stops)))
        assert D0==row["utc"] and D==row["any_phase"]
        assert longest(end,iv,t,range(n),"isolated")==row["two_loss"]
        for key,d,mode in (("indices",D0,"utc"),("utc_at_common",D,"utc"),
                           ("unknown",D,"unknown"),("isolated",D,"isolated")):
            ids=row[key]
            assert longest(end,iv,t,ids,mode)<=d
            score=lower(end,iv,t,d,mode,(route,level,key)==("COW",120000,"unknown"))
            assert score==len(ids)
            print(route,level,key,"lower",score,"actual",len(ids),"gap",len(ids)-score)
        for key,name in (("utc_at_common","utc_plan_worst"),("isolated","isolated_plan_worst")):
            assert longest(end,iv,t,row[key],"unknown")==row[name]


if __name__=="__main__":
    if not __debug__: raise SystemExit("enable assertions")
    with open(sys.argv[2],encoding="utf-8") as f:
        verify(sys.argv[1],json.load(f))
