# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Optimal two- and three-slot rules under balanced sampling.
Supply n binary reference draws per group. We use only the entries for
slots occupied by other groups, hence n-1 reference bits per group on
average when n equals the number of groups, and n(G-1) bits in total.
"""
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from math import comb, prod, lcm
from random import SystemRandom
from many import transport,hyper
from reduced import law

@lru_cache(maxsize=2048)
def plan(sizes, totals, minima):
    n=sum(sizes)
    q=law(n,minima)
    grid=list(product(*(range(a+1) for a in sizes)))
    src={r:prod(hyper(n,i,a,v) for i,a,v in zip(totals,sizes,r)) for r in grid}
    dst={r:q[sum(r)]*F(prod(comb(a,v) for a,v in zip(sizes,r)),comb(n,sum(r))) for r in grid}
    if sum(src.values())!=1 or sum(dst.values())!=1:raise ArithmeticError("mass")
    return transport(src,dst)

def release(labels,live,refs,rng=None):
    n=len(labels)
    if n not in (2,3) or any(type(g) is not int or not 0<=g<len(refs) for g in labels):
        raise ValueError("need two or three valid group labels")
    if any(len(row)!=n or any(type(x) is not int or x not in (0,1) for x in row)
           for row in (live,*refs)):
        raise ValueError("binary rows required")
    if rng is None:rng=SystemRandom()
    totals=[sum(live[i] if g==h else row[i] for i,h in enumerate(labels))
            for g,row in enumerate(refs)]
    if min(totals)==0:return (0,)*n
    active=sorted(set(labels))
    sizes=tuple(labels.count(g) for g in active)
    slots=[[i for i,h in enumerate(labels) if h==g and live[i]] for g in active]
    rows=plan(sizes,tuple(totals[g] for g in active),tuple(sorted(totals)[:n]))
    row=rows[tuple(map(len,slots))]
    den=lcm(*(p.denominator for p in row.values()))
    z=rng.randrange(den)
    for choice,p in row.items():
        z-=int(p*den)
        if z<0:
            out=[0]*n
            for loc,number in zip(slots,choice):
                for j in rng.sample(loc,number):out[j]=1
            return tuple(out)
    raise ArithmeticError("draw")
