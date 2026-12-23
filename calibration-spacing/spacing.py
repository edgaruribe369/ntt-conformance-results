# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Lipschitz drift between noisy observations. Gap limits in twice the input units."""


def bridges(times,values,err,v):
    if (len(times)!=len(values) or not times or
        any(type(x)!=int for x in (*times,*values,err,v)) or min(err,v)<0
        or any(s>=t for s,t in zip(times,times[1:]))):
        raise ValueError("ordered integer samples with nonnegative error and speed required")
    lo=[x-err for x in values]
    hi=[x+err for x in values]
    budget=[v*(y-x) for x,y in zip(times,times[1:])]
    for i,q in enumerate(budget):
        lo[i+1]=max(lo[i+1],lo[i]-q)
        hi[i+1]=min(hi[i+1],hi[i]+q)
    for i in reversed(range(len(budget))):
        lo[i]=max(lo[i],lo[i+1]-budget[i])
        hi[i]=min(hi[i],hi[i+1]+budget[i])
    if any(l>u for l,u in zip(lo,hi)):
        raise ValueError('inconsistent observations')
    return [(lo[i]+lo[i+1]-q,hi[i]+hi[i+1]+q) for i,q in enumerate(budget)]


def schedule(pairs,tolerance):
    """Return (start boundary, exclusive end, center), or None for infeasible."""
    if type(tolerance)!=int or tolerance<0:
        raise ValueError('nonnegative integer tolerance')
    result=[]
    for i,(low,high) in enumerate(pairs):
        if low>high:
            raise ValueError('reversed range')
        left,right=high-tolerance,low+tolerance
        if left>right:
            return None
        if i==0:
            origin,l,r=i,left,right
        elif left>r or right<l:
            result.append((origin,i,l))
            origin,l,r=i,left,right
        else:
            l,r=max(l,left),min(r,right)
    if pairs:
        result.append((origin,len(pairs),l))
    return result


def tolerance_for(pairs,budget):
    if type(budget)!=int or budget<1:
        raise ValueError('positive segment budget')
    if not pairs:
        return 0
    low=-1
    high=max(u for l,u in pairs)-min(l for l,u in pairs)
    while high-low>1:
        m=(high+low)//2
        plan=schedule(pairs,m)
        if plan is None or len(plan)>budget:
            low=m
        else:
            high=m
    return high
