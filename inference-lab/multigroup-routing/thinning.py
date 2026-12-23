# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""One means a short path. Exactly n observations per group including live."""
from collections import Counter
from fractions import Fraction as F
from random import SystemRandom

def _steps(labels,totals,choose):
    n=len(labels)
    k=min(totals)
    states=[{v:F(1)} for v in totals]
    left=[n]*len(totals)
    s=0
    for g in labels:
        weights=states[g]
        v=sum(i*w for i,w in weights.items())/left[g]
        target=F(k-s,n-s)
        if v<target:raise ArithmeticError("posterior bound")
        a=target/v if target else F(0)
        y=choose(a)
        yield a,y
        new=Counter()
        for i,w in weights.items():
            one=w*i/left[g]
            if y:
                if one:new[i-1]+=one*a
            else:
                if one and a<1:new[i-1]+=one*(1-a)
                if w>one:new[i]+=w-one
        mass=sum(new.values())
        if mass!=(target if y else 1-target) or not mass:
            raise ValueError("unreachable output history")
        states[g]={i:w/mass for i,w in new.items() if w}
        left[g]-=1
        s+=y

def probabilities(labels,totals,output):
    """Acceptance probabilities along a feasible output history for verification."""
    if len(output)!=len(labels):raise ValueError("length")
    it=iter(output)
    return tuple(a for a,y in _steps(labels,totals,lambda a:next(it)))

def release(labels,live,refs,rng=None):
    """Use independent private coins. A seeded RNG is for reproducible tests only."""
    n=len(labels)
    if not n or any(type(g) is not int or not 0<=g<len(refs) for g in labels):
        raise ValueError("need valid zero-based labels")
    if any(len(row)!=n or any(type(i) is not int or i not in (0,1) for i in row)
           for row in (live,*refs)):raise ValueError("binary observations required")
    counts=Counter(labels)
    totals=[sum(row[:n-counts[g]]) for g,row in enumerate(refs)]
    for g,x in zip(labels,live):totals[g]+=x
    if rng is None:rng=SystemRandom()
    it=iter(live)
    def sample(a):
        return int(next(it) and rng.randrange(a.denominator)<a.numerator)
    return tuple(y for a,y in _steps(labels,totals,sample))
