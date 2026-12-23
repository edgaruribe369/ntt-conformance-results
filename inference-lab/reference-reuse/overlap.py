# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Two possible work levels with unseen reference buffers. All probabilities are
low-count probabilities. A high request is always released as high.
"""
from math import comb
from fractions import Fraction as F
import numpy as np

def kernel(n,design):
    """Return a matrix of exact low-release probabilities given a low A request.
    Transpose for B. Rows and columns count low references from A and B.
    """
    if n<1: raise ValueError("positive buffer size required")
    if design not in {'product','rank','shift'}: raise ValueError("unknown rule")
    if design=='shift' and (n<3 or n%2==0):
        raise ValueError("this perturbation uses odd n >= 3")
    if design=='product':
        return [[F(s,n) for s in range(n+1)] for r in range(n+1)]
    j=n-2
    def w(r,s):
        if r<0 or s<0 or max(r,s)>=n:return 0
        m=max(r,s)
        return (comb(n-1,min(r,s))*comb(n,m+1)
                + ((-1)**abs(r-s) if design=='shift' and m==j else 0))
    a=[[F(w(r-1,s-1)+w(r,s-1),comb(n,r)*comb(n,s))
        for s in range(n+1)] for r in range(n+1)]
    if not all(0<=v<=1 for row in a for v in row):raise ArithmeticError("kernel")
    if design=='rank':
        for r,row in enumerate(a):
            for s,v in enumerate(row):
                if v!=min(1,F((n+1)*s,n*(r+1))): raise ArithmeticError("rank")
    return a

def mass(n,p):
    return np.array([comb(n,r)*(p**r)*((1-p)**(n-r)) for r in range(n+1)])

def transitions(n,p,keep):
    """Law of the second total given the first, after independent retention."""
    return np.array([np.convolve(mass(i,keep+(1-keep)*p),
                                 mass(n-i,(1-keep)*p)) for i in range(n+1)])

def moments(a,p,q,keep=1.0):
    """Closed calculations for binary requests. No simulation of rare outputs."""
    n=len(a)-1
    m=np.outer(mass(n,p),mass(n,q))
    f=p*a
    g=q*a.T
    d=f-g
    u=float((m*f).sum())
    if abs((m*d).sum())>1e-12 or abs(m.sum()-1)>1e-12:raise ArithmeticError("marginal")
    def shift(x):
        if keep==1:return x
        return transitions(n,p,keep) @ x @ transitions(n,q,keep).T
    z=shift(d)
    delta=float((m*d*z).sum())
    bound=keep*u*u*((1-p)/p+(1-q)/q)/n
    # Pair probabilities for AA, AB (equal to BA), BB are reported relative to AB.
    diffs=[float((m*f*z).sum()),0.0,float(-(m*g*z).sum())]
    diam=2*(max(diffs)-min(diffs))
    if min(delta-bound,diam-delta)>-1e-11 and abs(sum(diffs)-delta)<1e-11:
        return dict(low=u,mean_heads=10-9*u,delta=delta,floor=bound,diameter=diam)
    raise ArithmeticError("distance bound")
