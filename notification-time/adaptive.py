# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact minimax uncertainty when one date may remain unexamined.

Inputs are closed rational windows and coefficients of a linear function of
the ordered event dates. A constant comparator gives a linear area with
coefficients equal to the pre-change rates minus the post-change rates.
All returned event indices are zero-based. Dates range over REAL numbers.
"""
from fractions import Fraction as F


def tighten(windows):
    if not windows:
        raise ValueError("at least one event required")
    lower = [F(a) for a,b in windows]
    upper = [F(b) for a,b in windows]
    for j in range(1,len(windows)):
        lower[j] = max(lower[j-1],lower[j])
        upper[-1-j] = min(upper[-1-j],upper[-j])
    if any(a>b for a,b in zip(lower,upper)):
        raise ValueError("infeasible windows")
    return lower,upper


def plan(windows, coeff):
    """Return sharp width, indices to reserve for the second round, worst dates."""
    L,U = tighten(windows)
    n = len(L)
    if len(coeff)!=n:
        raise ValueError("one coefficient required per event")
    w = [abs(F(k)) for k in coeff]
    if not all(w):
        return F(0), [w.index(0)], L
    # Maximum reciprocal weight for nonadjacent indices in each interval.
    best = None
    for a in range(n):
        prev = cur = F(0)
        for b in range(a,n):
            prev,cur = cur,max(cur,prev+1/w[b])
            row = ((U[b]-L[a])/cur,a,b)
            if best is None or row<best:
                best=row
    value,a,b = best
    dp = [F(0),F(0)]
    for j in range(a,b+1):
        dp.append(max(dp[-1],dp[-2]+1/w[j]))
    I=[]
    j=b
    while j>=a:
        k=j-a+2
        if dp[k]==dp[k-1]:
            j-=1
        else:
            I.append(j)
            j-=2
    I.reverse()
    # A simultaneously difficult assignment, using the target recurrence.
    x=[]
    carry=L[0]
    for l,u,v in zip(L,U,w):
        low=max(l,x[-1]) if x else l
        x.append(max(l,carry))
        carry=max(carry,low+value/v)
        assert l<=x[-1]<=u and carry<=u
    return value,I,x


def last(windows, coeff, I, dates):
    """After querying all indices outside I, choose which one to omit.

    dates is a mapping from the queried zero-based indices to observed values.
    The remaining indices except the returned one must still be queried.
    """
    if not I or any(j<=i+1 for i,j in zip(I,I[1:])):
        raise ValueError('need ascending non-neighboring indices')
    n=len(windows)
    if len(coeff)!=n or min(I)<0 or max(I)>=n:
        raise ValueError("inconsistent input lengths")
    if set(dates)!=set(range(n))-set(I):
        raise ValueError("expected all and only first-round dates")
    pinned=list(windows)
    for j,t in dates.items():
        l,u=map(F,windows[j])
        if not l<=F(t)<=u:
            raise ValueError("reported time outside its window")
        pinned[j]=(t,t)
    L,U=tighten(pinned)
    return min((abs(F(coeff[i]))*(U[i]-L[i]),i) for i in I)
