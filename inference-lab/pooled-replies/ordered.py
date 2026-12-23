# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact comparison of ordered binary masks and pooled short counts, n=2..5.

law(n, totals) and aggregate(n, totals) give rational probabilities of
K=0,...,n. The ordered law uses a uniform subset conditional on K. Its
default objective is the expected count. For a nonlinear value of K, pass
the n+1 nondecreasing values as law(n, totals, values). The pooled law
maximizes all upper tails simultaneously. This file computes distributions,
not their conditional sampling couplings for a particular live input.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
import json
from math import comb, prod
from numbers import Integral

import numpy as np


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def dot(a,b):
    return sum(u*v for u,v in zip(a,b))


@lru_cache(None)
def upsets(n):
    """One bit per mask in the n-cube. Split on the highest coordinate."""
    if not n:
        return (0,1)
    prev = upsets(n-1)
    return tuple(lo | (hi << (1 << (n-1))) for lo in prev for hi in prev
                 if lo & hi == lo)


@lru_cache(None)
def matrix(n):
    """Group proper nonempty upward events by counts at levels 1 through n."""
    width = 1 << n
    levels = tuple(sum(1 << j for j in range(width) if j.bit_count() == k)
                   for k in range(1, n+1))
    rows = sorted((tuple((u & m).bit_count() for m in levels),u)
                  for u in upsets(n) if 0 < u < (1 << width)-1)
    starts = [i for i,(a,u) in enumerate(rows) if i == 0 or a != rows[i-1][0]]
    profiles = tuple(rows[i][0] for i in starts)
    events = np.array([[(u >> j) & 1 for j in range(width)] for a,u in rows],
                      dtype=np.int64)
    return events, starts, profiles


def compositions(n, d):
    """Ordered positive parts. Use the d smallest group totals in sorted order."""
    if d == 1:
        yield (n,)
    else:
        for a in range(1,n-d+2):
            for rest in compositions(n-a,d-1):
                yield (a,)+rest


@lru_cache(None)
def supplies(n, totals, sizes):
    """Minimum live probability for each profile and given multiplicities.

    Each mask numerator counts ways to complete the live bits with references.
    NumPy multiplies only nonnegative integers. Every sum is at most the
    denominator, bounded by 10**5 for n <= 5.
    """
    raw = [1]
    denominator = 1
    for i,a in zip(totals,sizes):
        denominator *= comb(n,i)
        updated = []
        for mask in range(1 << a):
            r = i-mask.bit_count()
            weight = comb(n-a,r) if 0 <= r <= n-a else 0
            updated.extend(weight*v for v in raw)
        raw = updated
    check(sum(raw) == denominator <= 100000, 'count of completions')
    events, starts, _ = matrix(n)
    rhs = np.minimum.reduceat(events @ np.asarray(raw,dtype=np.int64),starts)
    return tuple(F(int(x),denominator) for x in rhs)


@lru_cache(None)
def constraints(n, totals):
    """One inequality per profile, including all the count tails.

    For d active groups replacing their ordered totals by the d smallest
    makes every live mask smaller in a common-uniform-permutation coupling.
    A relabeling of the n positions preserves all profile constraints.
    """
    _, _, profiles = matrix(n)
    bounds = [F(1)]*len(profiles)
    for d in range(1,len(totals)+1):
        for a in compositions(n,d):
            rhs = supplies(n,totals[:d],a)
            bounds = list(map(min,bounds,rhs))
    # Threshold upsets comprise entire levels, so each has a unique profile.
    index = dict(zip(profiles,bounds))
    tails = [F(1)]
    for r in range(1,n+1):
        tails.append(index[tuple(comb(n,k) if k>=r else 0 for k in range(1,n+1))])
    tails.append(F(0))
    pooled = tuple(u-v for u,v in zip(tails,tails[1:]))
    check(min(pooled)>=0 and sum(pooled)==1, 'count law')
    return profiles,tuple(bounds),pooled


def simplex(rows, bounds, cost):
    """Rational dictionary simplex for max cost*x, rows*x <= bounds, x>=0.

    Basic values b-D*x_N and reduced costs are updated by exact pivoting.
    A nonbasic slack of reduced cost r reveals a dual variable of value -r.
    Bland's entering and leaving rules resolve degenerate pivots.
    """
    n,m = len(cost),len(rows)
    nonbasic,basic = list(range(n)),list(range(n,n+m))
    D = [list(map(F,row)) for row in rows]
    b,r = list(bounds),list(map(F,cost))
    while any(z>0 for z in r):
        j = min((j for j in range(n) if r[j]>0),key=nonbasic.__getitem__)
        i = min((i for i in range(m) if D[i][j]>0),
                key=lambda h:(b[h]/D[h][j],basic[h]))
        pivot = D[i][j]
        b[i] /= pivot
        D[i][j] = F(1)
        D[i] = [x/pivot for x in D[i]]
        for h in range(m):
            if h!=i and D[h][j]:
                a = D[h][j]
                D[h][j] = F(0)
                b[h] -= a*b[i]
                D[h] = [x-a*y for x,y in zip(D[h],D[i])]
        a = r[j]
        r[j] = F(0)
        r = [x-a*y for x,y in zip(r,D[i])]
        nonbasic[j],basic[i] = basic[i],nonbasic[j]

    x,y = [F(0)]*n,[F(0)]*m
    for i,v in zip(basic,b):
        if i<n:
            x[i] = v
    for i,v in zip(nonbasic,r):
        if i>=n:
            y[i-n] = -v
    check(min(x)>=0 and all(dot(row,x)<=h for row,h in zip(rows,bounds)), 'primal')
    check(min(y)>=0 and all(dot(col,y)>=c for col,c in zip(zip(*rows),cost)), 'dual')
    check(dot(cost,x)==dot(bounds,y), 'strong duality')
    return x,y


def state(n,totals):
    totals = tuple(totals)
    if n not in (2,3,4,5) or not totals or any(
            not isinstance(t,Integral) or t<0 or t>n for t in totals):
        raise ValueError('require n=2..5 and nonempty totals in 0..n')
    return tuple(sorted(map(int,totals))[:n])


@lru_cache(None)
def solve(n,totals,values):
    rows,bounds,pooled = constraints(n,totals)
    cost = tuple((values[k]-values[0])*comb(n,k) for k in range(1,n+1))
    x,y = simplex(rows,bounds,cost)
    # x[k-1] is mass of one specific k-subset, not its entire level.
    q = tuple(v*comb(n,k) for k,v in enumerate(x,1))
    q = (1-sum(q),)+q
    check(min(q)>=0 and sum(q)==1, 'ordered law')
    check(all(sum(q[j:])<=sum(pooled[j:]) for j in range(n+1)), 'tail comparison')
    dual = tuple((a,str(b),str(w)) for a,b,w in zip(rows,bounds,y) if w)
    return q,dual


def law(n,totals,values=None):
    """Optimal ordered probabilities at balanced totals for a given cost saving."""
    totals = state(n,totals)
    values = tuple(map(F,range(n+1) if values is None else values))
    if len(values)!=n+1 or tuple(sorted(values))!=values:
        raise ValueError('need n+1 nondecreasing values')
    return solve(n,totals,values)[0]


def aggregate(n,totals):
    """Optimal probabilities for a stream with no visible individual boundaries."""
    return constraints(n,state(n,totals))[2]


def report(n):
    events,_,rows = matrix(n)
    records = []
    for totals in combinations_with_replacement(range(1,n+1),n):
        q,dual = solve(n,totals,tuple(map(F,range(n+1))))
        pooled = aggregate(n,totals)
        ordered_mean = dot(range(n+1),q)
        pooled_mean = dot(range(n+1),pooled)
        check(ordered_mean>=n*prod(F(t,n) for t in totals), 'column product')
        if min(totals)==1:
            check(pooled==q, 'singleton formula')
        records.append(dict(totals=totals,ordered=list(map(str,q)),pooled=list(map(str,pooled)),
                            ordered_mean=str(ordered_mean),pooled_mean=str(pooled_mean),
                            gap=str(pooled_mean-ordered_mean),dual=dual))
    peak = max(F(r['gap']) for r in records)
    return dict(n=n,profiles=len(rows),proper_nonempty_upsets=len(events),
                compositions_per_state=2**(n-1),states=len(records),
                exact_duals=len(records),strict_gaps=sum(F(r['gap'])>0 for r in records),
                max_gap=str(peak),maximizers=[r['totals'] for r in records if F(r['gap'])==peak],
                records=records)


def two_deficient(n):
    """Two groups have total n-1. All others have total n. Exact means."""
    if n < 2:
        raise ValueError('require n >= 2')
    crossing = (n//2)*(n-n//2)
    ordered = n-1-F(comb(n,2),n*n)
    pooled = n-1-F(crossing,n*n)
    return ordered,pooled


def witness():
    """Check two deficient groups by enumerating missing positions and coins.

    Assign every slot of a perfect group to either deficient group as a
    virtual slot. A missing observation at that slot is safe to pad since
    the actual slot is short. Each group then has a uniformly random
    missing position among its n slots, independently of the other group.
    Relabel positions to put the first group before the second.
    """
    states = trials = inequalities = 0
    for n in range(2,41):
        ordered,pooled = two_deficient(n)
        C = comb(n,2)
        cross = (n//2)*(n-n//2)
        check(pooled-ordered == F((n-1)**2//4,n*n), 'gap')
        for k in range(1,n+1):
            # Expected indicators of crossing a balanced cut under a uniform
            # k-subset are bounded above by (k-1) times the two-subset value.
            hits = comb(n,k)-comb(n//2,k)-comb(n-n//2,k)
            check(hits*C <= (k-1)*cross*comb(n,k), 'crossing inequality')
            inequalities += 1
        worst = 0
        for a in range(n+1):
            singles = [0]*n
            pairs = {}
            both = 0
            for u in range(n):
                for v in range(n):
                    # All entries count outcomes of a fair coin.
                    actual = (1<<u if u<a else 0) | (1<<v if v>=a else 0)
                    if u<a<=v:
                        out = (actual,actual)
                        both += 1
                    elif v<a<=u:
                        out = (1<<u,1<<v)
                    else:
                        out = (actual,(1<<u)|(1<<v))
                    for mask in out:
                        check(mask & actual == actual and mask, 'no truncation')
                        if mask.bit_count() == 1:
                            singles[mask.bit_length()-1] += 1
                        else:
                            pairs[mask] = pairs.get(mask,0)+1
                        trials += 1
            check(singles == [n+1]*n and len(pairs)==C and set(pairs.values())=={2},
                  'uniform singletons and doubletons')
            check(n-F(sum(singles)+2*sum(pairs.values()),2*n*n)==ordered,
                  'ordered witness mean')
            worst = max(worst,both)
            states += 1
        check(n-1-F(worst,n*n)==pooled, 'pooled witness mean')
        if n <= 5:
            totals = (n-1,n-1)+(n,)*(n-2)
            check(dot(range(n+1),law(n,totals))==ordered and
                  dot(range(n+1),aggregate(n,totals))==pooled,'LP agreement')
    return dict(n_range=[2,40],splits=states,position_and_coin_outcomes=trials,
                crossing_inequalities=inequalities)


if __name__=='__main__':
    print(json.dumps(dict(
        scope='Balanced sampling. Every sorted positive vector of n totals for n groups, '
              'with n=2..5. The objective is expected short count per block. '
              'An ordered mask is uniform at fixed count. Pooled output hides positions.',
        certificate='Each nonzero dual term is [counts of masks by level 1..n, '
                    'minimum live mass of an upset with this profile, multiplier]. '
                    'Primal variables are probabilities per specific subset. '
                    'The displayed laws instead give total mass at each count 0..n.',
        two_deficient=witness(), tests=[report(n) for n in range(2,6)]),indent=2))
