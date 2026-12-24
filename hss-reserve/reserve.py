# SPDX-License-Identifier: MIT
"""Offline sizing only for fresh distributed HSS subtrees; no private keys."""
from itertools import combinations
from math import ceil

def water(x,total):
    """Least-majorized integer allocation above coordinate lower bounds x."""
    assert total>=sum(x)
    lo,hi=0,total+1
    while hi-lo>1:
        m=(lo+hi)//2
        if sum(max(i,m) for i in x)<=total: lo=m
        else: hi=m
    y=[max(i,lo) for i in x]
    rem=total-sum(y)
    for i,v in enumerate(y):
        if rem and v==lo: y[i]+=1; rem-=1
    assert rem==0
    return y

def tail(x,f):
    return sum(sorted(x)[:max(0,len(x)-f)])

def extend(x,r,f):
    if tail(x,f)>=r: return x[:]
    if len(x)<=f: raise ValueError("scope cannot survive declared outage")
    lo=sum(x)
    hi=sum(max(i,(r+len(x)-f-1)//(len(x)-f)) for i in x)
    assert tail(water(x,hi),f)>=r
    while hi-lo>1:
        m=(hi+lo)//2
        if tail(water(x,m),f)>=r: hi=m
        else: lo=m
    return water(x,hi)

def solve(scope,h,f):
    """Scope = (local demand, list of children); leaf represents one module."""
    d,children=scope
    assert d>=0 and h>0 and f>=0
    x=[]; count=d
    for c in children:
        v,dc=solve(c,h,f)
        x.extend(v);count+=dc
    if not children: x=[0]
    return extend(x,(count+h-1)//h,f),count

def dedicated(scope,h,f):
    """Disjoint tree allocations for local jobs at each scope."""
    d,children=scope
    x=[v for c in children for v in dedicated(c,h,f)] if children else [0]
    y=extend([0]*len(x),(d+h-1)//h,f)
    return [a+b for a,b in zip(x,y)]

def constraints(scope,h,start=0):
    d,children=scope
    n=0; cs=[];count=d
    for c in children:
        v,m,dc=constraints(c,h,start+n);cs+=v;n+=m;count+=dc
    n=max(n,1)
    cs.append((list(range(start,start+n)),(count+h-1)//h))
    return cs,n,count

def check(scope,x,h,f):
    cs,n,_=constraints(scope,h)
    return len(x)==n and all(tail([x[i] for i in inds],f)>=r for inds,r in cs)

def prefixes(x):
    y=[0]
    for v in sorted(x,reverse=True): y.append(y[-1]+v)
    return y
