# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Checks for a menu of size K+1. Uses public index geometry only, no cryptographic operations."""
from math import comb, log2
from itertools import combinations
from collections import Counter
import json


def require(v):
    if not v:
        raise ValueError("count or entropy disagreement")


def ball(x,b):
    return {x}|{x^(1<<i) for i in range(b)}


def sy(x,b):
    s=0
    for i in range(b):
        if (x>>i)&1:
            s^=i+1
    return s


def select(labels,b):
    counts=Counter(x.bit_count()%2 for x in labels)
    side=min(counts,key=counts.get)
    sparse={x for x in labels if x.bit_count()%2==side}
    other={x for x in range(1<<b) if x.bit_count()%2!=side}
    for x in sparse:
        other-=ball(x,b)
    code=other|sparse
    require(code<=set(labels) and len(code)*(b+1)==1<<b)
    require(len(set().union(*(ball(x,b) for x in code)))==1<<b)
    return code


def h(p):
    return -sum(x*log2(x) for x in p if x)


def verify(b):
    N,s=1<<b,b+1
    C={x for x in range(N) if not sy(x,b)}
    y=1
    select(C|{y},b)
    cells={x:ball(x,b)&ball(y,b) for x in C}
    active=[c for c in cells if cells[c]]
    require(len(active)==s//2 and all(len(cells[c])==2 for c in active))
    assignments={x:(x if not sy(x,b) else x^(1<<(sy(x,b)-1))) for x in range(N)}
    rows=[]
    for u,v,t in [(0.75,0.25,0.5),(1.,0.,0.125),(0.375,0.25,0.25)]:
        marg=Counter()
        cond=dist=0
        for x in range(N):
            c=assignments[x]
            p=0 if x not in ball(y,b) else u if x==y else v if x==0 else t
            marg[y]+=p/N
            marg[c]+=(1-p)/N
            cond+=h([p,1-p])/N
            dist+=(p*(x^y).bit_count()+(1-p)*(x^c).bit_count())/N
        m=[s/N]*(N//s-s//2)+[(s-u-v)/N]+[(s-2*t)/N]*(s//2-1)+[(u+v+(s-2)*t)/N]
        value=h(m)-(h([u,1-u])+h([v,1-v])+(s-2)*h([t,1-t]))/N
        require(sorted(marg.values())==sorted(m))
        require(abs(dist-(1-1/s-(u-v)/N))<1e-11 and abs(h(marg.values())-cond-value)<1e-10)
        rows.append(dict(mean=dist,information=round(value,9)))
    return dict(b=b,K=len(C),active=len(active),laws=rows)


def small():
    count=0
    for m in combinations(range(8),3):
        if len(set().union(*(ball(x,3) for x in m)))==8:
            select(m,3)
            count+=1
    return {"tested":comb(8,3),"coverings":count}


if __name__=="__main__":
    print(json.dumps(dict(three_bit_census=small(),canonical=[verify(b) for b in (3,7,15)]),indent=2))
