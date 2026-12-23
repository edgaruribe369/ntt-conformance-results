# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Common count law for two simultaneous requests with secret ordered group labels.

Run python3 -B pairs.py | cmp - pairs-results.json.
The first LP uses all upward-closed subsets of the count grid and reconstructs
exact rational primal and dual certificates. A separate transport LP enumerates
draws from the groups directly without using upward-closed sets.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import lcm
import os
import json

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
from scipy.optimize import linprog


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


@lru_cache(None)
def grid(m):
    # A set above a row threshold c_i in each row i is upward-closed if the
    # thresholds decrease. Skip empty and full. Counts use 1..m in both axes.
    points = list(product(range(1,m+1),repeat=2))
    masks = []
    for cut in combinations_with_replacement(range(1,m+2),m):
        row = [j >= cut[m-i] for i,j in points]
        if any(row) and not all(row):
            masks.append(row)
    return np.asarray(masks,dtype=np.int64),np.asarray([i+j for i,j in points])


def constraints(groups,m):
    # Probability units are 1/(n^2*(n-1)) for every ordered pair.
    n = len(groups[0])
    d = n*n*(n-1)
    margins = [np.bincount(g,minlength=m+1)[1:] for g in groups]
    laws = []
    for i,a in enumerate(margins):
        for j,b in enumerate(margins):
            law = (np.outer(a,a)-np.diag(a))*n if i==j else np.outer(a,b)*(n-1)
            check(law.min()>=0 and law.sum()==d,"pair law")
            laws.append(law.ravel())
    A,c = grid(m)
    return A,c,(A@np.stack(laws,axis=1)).max(axis=1),d


def integral(vec):
    ratios = [F(float(x)).limit_denominator(100000) for x in vec]
    scale = lcm(*(v.denominator for v in ratios))
    # Keep all integer certificate products comfortably within int64
    # for the finite grids used below.
    check(scale <= 100000 and max(map(abs,ratios))<=100,"integer safety")
    return np.asarray([int(v*scale) for v in ratios],dtype=np.int64),scale


def upset_opt(groups,m):
    A,c,r,d = constraints(groups,m)
    ans = linprog(c,A_ub=-A,b_ub=-r/d,A_eq=np.ones((1,m*m)),b_eq=[1],method="highs")
    check(ans.success,"upper-set optimization")
    q,s = integral(ans.x)
    check(q.min()>=0 and q.sum()==s and (d*(A@q)>=r*s).all(),"primal")
    dual,w = integral(np.r_[-ans.ineqlin.marginals,ans.eqlin.marginals])
    y,z = dual[:-1],int(dual[-1])
    check(y.min()>=0 and (A.T@y+z<=w*c).all(),"dual")
    price = F(int(c@q),s)
    check(price==F(int(y@r)+d*z,d*w),"exact LP equality")
    return price


def transport_opt(groups,m):
    # Explicitly enumerate all pairs of physical sample indices and create
    # a variable only for a transport edge that increases neither coordinate
    # in reverse (equivalently, output is at least input in both coordinates).
    points = list(product(range(1,m+1),repeat=2))
    n = len(groups[0])
    maps = []
    rhs = []
    edges = []
    for g,h in product(range(len(groups)),repeat=2):
        law = Counter((groups[g][u],groups[h][v])
                      for u,v in product(range(n),repeat=2) if g!=h or u!=v)
        first = len(rhs)
        rhs.extend([0.]*len(points))
        maps.append(first)
        for (a,b),weight in law.items():
            row = len(rhs)
            rhs.append(weight/sum(law.values()))
            edges.extend((row,first+k) for k,(i,j) in enumerate(points) if i>=a and j>=b)
    k = len(points)
    mat = np.zeros((len(rhs),k+len(edges)))
    for first in maps:
        mat[first:first+k,:k] = -np.eye(k)
    for col,(row,dest) in enumerate(edges,k):
        mat[row,col] = mat[dest,col] = 1
    costs = [a+b for a,b in points]+[0]*len(edges)
    ans = linprog(costs,A_eq=mat,b_eq=rhs,method="highs")
    check(ans.success and np.abs(mat@ans.x-rhs).max()<1e-8,"transport")
    return ans.fun


def bounds(groups,m):
    n = len(groups[0])
    lo = hi = F(2)
    for t in range(2,m+1):
        fractions = [F(sum(x>=t for x in row),n) for row in groups]
        p = max(fractions)
        extra = p*(1-p)/(n-1)
        lo += 2*p + (extra if fractions.count(p)>1 else 0)
        hi += 2*p + extra
    return lo,hi


def report():
    # Separate groups may have identical histograms. Distinct group indices
    # always use independent draws, including when the rows happen to match.
    totals = Counter()
    detail = []
    largest = None
    for m,k,sizes in [(2,2,range(2,9)), (2,3,range(2,6)),
                      (3,2,range(2,6)), (3,3,[2,3]), (4,2,[2,3])]:
        for n in sizes:
            histograms = list(combinations_with_replacement(range(1,m+1),n))
            counts = Counter()
            for j,groups in enumerate(combinations_with_replacement(histograms,k)):
                optimum = upset_opt(groups,m)
                lo,hi = bounds(groups,m)
                check(lo<=optimum<=hi,"sum bounds")
                counts["certified"] += 1
                counts["strict_lower"] += int(lo<optimum)
                counts["strict_upper"] += int(optimum<hi)
                counts["strict_both"] += int(lo<optimum<hi)
                if m==2:
                    check(lo==optimum,"binary equality")
                    counts["binary"] += 1
                if largest is None or optimum-lo>largest[0]:
                    largest = (optimum-lo,groups,lo,optimum,hi)
                if j%19==0 or groups==((1,1,3),(1,2,2)):
                    check(abs(transport_opt(groups,m)-float(optimum))<1e-8,"transport disagreement")
                    counts["direct_transport"] += 1
            detail.append(dict(levels=m,groups=k,block_size=n,**counts))
            totals.update(counts)
    check(totals["strict_both"]>0,"no intermediate optimum")
    exact = Counter()
    for n in range(3,12):
        for i in range(1,n-1):
            for j in range(i+1,n):
                groups = ((1,)*(n-i)+(3,)*i,(1,)*(n-j)+(2,)*j)
                a,c = F(i,n),F(j,n)
                gap = max(F(0),(a*(1-a)+c*(1-c))/(n-1)-(a-c)**2)
                v = upset_opt(groups,3)
                check(v==2+2*(a+c)+gap,"three-level law")
                exact["certified"] += 1
                exact["strict"] += int(gap>0)
                if n==3:
                    lo,hi = bounds(groups,3)
                    check(lo==4 and v==F(37,9),"worked example")
                    example = dict(groups=groups,lower=str(lo),optimum=str(v),upper=str(hi))
    gap,g,lo,v,hi = largest
    return dict(scope="Unordered multisets of group histograms, all ordered live group pairs.",
                totals=dict(totals),cases=detail,
                largest_additive_gap=dict(groups=g,lower=str(lo),optimum=str(v),upper=str(hi),gap=str(gap)),
                structured_family=dict(n="3..11",fractions="0 < i/n < j/n < 1",**exact),
                example=example)


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
