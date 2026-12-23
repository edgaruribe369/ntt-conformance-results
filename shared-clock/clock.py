# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp count bounds for drift-limited clock corrections on an integer grid."""
from collections import deque


def scores(events,radius,high):
    diff=[0]*(2*radius+2)
    for x,w,j,u in events:
        if any(type(a)!=int for a in (x,w,j,u)) or min(w,j,u)<0:
            raise ValueError('nonnegative integral widths, errors and weights, integral residual')
        z=w+j if high else w-j
        lo=max(x-z,-radius)
        hi=min(x+z,radius)
        if lo<=hi:
            diff[lo+radius]+=u
            diff[hi+radius+1]-=u
    for k in range(1,len(diff)):
        diff[k]+=diff[k-1]
    return diff[:-1]


def neighbor(a,d,high):
    q=deque()
    j=0
    out=[]
    for i in range(len(a)):
        while j<=min(i+d,len(a)-1):
            while q and (a[q[-1]]<=a[j] if high else a[q[-1]]>=a[j]):
                q.pop()
            q.append(j)
            j+=1
        while q[0]<i-d:
            q.popleft()
        out.append(q[0])
    return out


def extremes(groups,radius,step):
    if type(radius)!=int or type(step)!=int or min(radius,step)<0:
        raise ValueError('nonnegative integer radius and step required')
    if not groups:
        return (0,[]),(0,[])
    def solve(high):
        last=scores(groups[0],radius,high)
        parents=[]
        for g in groups[1:]:
            pred=neighbor(last,step,high)
            parents.append(pred)
            last=[last[q]+s for q,s in zip(pred,scores(g,radius,high))]
        best=(max if high else min)(last)
        path=[last.index(best)]
        for p in reversed(parents):
            path.append(p[path[-1]])
        return best,[x-radius for x in reversed(path)]
    return solve(False),solve(True)


def realize(groups,path,high):
    total=0
    for events,c in zip(groups,path,strict=True):
        for x,w,j,u in events:
            v=x-c
            err=max(-j,min(j,-v)) if high else (j if v>=0 else -j)
            total+=u*(abs(v+err)<=w)
    return total
