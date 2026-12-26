"""Independent exact vertex check for support-limited randomized planning.

A client distribution with true support t gives t free variables (including
the regret after enforcing normalization). At a vertex with positive mass on
all retained actions, t independent demand bounds are tight. Zero masses
are covered by smaller supports. No catalogue reduction is used by sparse().
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from check_game import matrix, certificate


def unique(rows):
    """Solve a square augmented system exactly; None for deficient rank."""
    m = [list(map(F,row)) for row in rows]
    n = len(m)
    for i in range(n):
        pivot = next((j for j in range(i,n) if m[j][i]),None)
        if pivot is None:
            return None
        m[i], m[pivot] = m[pivot], m[i]
        d = m[i][i]
        m[i] = [x/d for x in m[i]]
        for j in range(n):
            if i != j and m[j][i]:
                coeff = m[j][i]
                m[j] = [x-coeff*y for x,y in zip(m[j],m[i])]
    return [row[-1] for row in m]


@lru_cache(maxsize=16)
def vertices(base,ds,penalty,r):
    actions, cost = matrix(base,ds,penalty)
    best = None
    values = []
    for t in range(1,r+1):
        for support in combinations(range(len(actions)),t):
            pay = [tuple(cost[i][j] for i in support) for j in range(len(ds))]
            for binding in combinations(pay,t):
                result = unique([[1]*t+[0,1]]+[list(row)+[-1,0] for row in binding])
                if result is None:
                    continue
                p, z = result[:-1],result[-1]
                if min(p)<=0 or (best is not None and z>=best[0]):
                    continue
                if all(sum(a*b for a,b in zip(row,p))<=z for row in pay):
                    best = z,dict(zip((actions[j] for j in support),p))
        assert best is not None
        values.append(best)
    return values


def sparse(base,demands,penalty,r):
    """Return exact optimal value and one mix on at most r actions."""
    ds=tuple(dict.fromkeys(demands))
    assert ds and penalty>0 and r>=1 and all(d is None or d>=base for d in ds)
    value,mix=vertices(base,ds,penalty,min(r,len(ds)))[-1]
    return value,mix.copy()


def circle(base,ds,penalty,r):
    """Evaluate the cyclic formula by enumerating reduced supports."""
    anchor=any(d is None or d==base or d>=base+penalty for d in ds)
    start=base if anchor else min(ds)
    path=[start]+sorted(set(d for d in ds if d is not None and start<d<base+penalty))
    end=path[1:]+[start+penalty]
    gap=[b-a for a,b in zip(path,end)]
    best=None
    for indices in combinations(range(len(path)),min(len(path),r)):
        prev=end[indices[-1]]-penalty
        p={}
        num=penalty**2
        for i in indices:
            skipped=path[i]-prev
            num+=skipped**2-gap[i]**2
            p[path[i]]=F(skipped+gap[i],penalty)
            prev=end[i]
        value=F(num,2*penalty)
        if best is None or value<best[0]:
            best=value,p
    return best


def cases():
    for n in range(1,5):
        for ds in combinations((11,12,13,14,16,None),n):
            for penalty in (3,6):
                for r in range(1,n+1):
                    yield 11,ds,penalty,r
    for ds in [(1200,1250,1299,1300,1400),(1201,1300,1350,1399),
               (1201,1201,1300,1350,None),(None,),(1200,)]:
        for r in range(1,len(set(ds))+1):
            yield 1200,ds,201,r


def compare(solver):
    """solver(base,demands,penalty,r) -> (exact value, {absolute bytes: mass})."""
    checks=0
    for base,ds,price,r in cases():
        # Enumerate vertices once for all support sizes on this instance.
        truth=vertices(base,tuple(dict.fromkeys(ds)),price,len(set(ds)))[r-1][0]
        v,p=solver(base,ds,price,r)
        assert v==truth and len(p)<=r and min(p.values())>=0 and sum(p.values())==1
        actions,cost=matrix(base,ds,price)
        assert set(p)<=set(actions)
        assert max(sum(p.get(a,0)*x for a,x in zip(actions,row))
                   for row in zip(*cost))==truth
        exact,deterministic,*_=certificate(base,ds,price)
        assert exact<=truth<=min(deterministic,exact+F(price,2*r))
        checks+=1
    print(checks,'support-limited game checks passed')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    compare(circle)
