# SPDX-License-Identifier: MIT
"""Offline planning for a known linked batch. Eligibility is externally supplied."""
from fractions import Fraction as F
from itertools import product
from math import prod
import numpy as np
from scipy.optimize import linprog

INF=1<<60

def validate(n,services):
    if not isinstance(n,int) or n<1 or n>22 or not services:
        raise ValueError("1..22 profiles and a nonempty batch required")
    for service in services:
        if not service:raise ValueError("empty service catalogue")
        for mask,cost in service:
            if not isinstance(mask,int) or not (0<=mask<1<<n):
                raise ValueError("invalid profile mask")
            if not isinstance(cost,int) or not (0<=cost<INF//len(services)):
                raise ValueError("nonnegative bounded integer price required")

def cost_table(n,services):
    """Minimum price to jointly serve each profile subset (not exactly it)."""
    validate(n,services)
    total=np.zeros(1<<n,dtype=np.int64)
    for service in services:
        a=np.full(1<<n,INF,dtype=np.int64)
        for mask,c in service:a[mask]=min(a[mask],c)
        for bit in range(n):
            half=1<<bit
            block=a.reshape(-1,2*half)
            np.minimum(block[:,:half],block[:,half:],out=block[:,:half])
        np.minimum(total+a,INF,out=total)
    return total

def maximal(n,table,budget):
    feasible=np.asarray(table)<=budget
    # An immediate feasible superset suffices iff any strict superset exists.
    maximal=feasible.copy()
    for bit in range(n):
        half=1<<bit
        maximal.reshape(-1,2*half)[:,:half] &= ~feasible.reshape(-1,2*half)[:,half:]
    return [int(i) for i in np.flatnonzero(maximal) if i]

def reconstruct(services,mask):
    witness=[]
    for service in services:
        opts=[(cost,j) for j,(m,cost) in enumerate(service) if mask&m==mask]
        if not opts:raise ValueError("no feasible witness")
        witness.append(min(opts)[1])
    return tuple(witness)

def evaluate(n,services,witness):
    mask=(1<<n)-1; cost=0
    for s,j in zip(services,witness,strict=True):
        m,c=s[j];mask&=m;cost+=c
    return mask,cost

def prune(states):
    """Cost-support dominance. Each entry is support -> (price, witness)."""
    kept={}
    for m,(c,w) in sorted(states.items(),key=lambda kv:(kv[1][0],-kv[0].bit_count(),kv[0])):
        if any(m&other==m for other in kept):continue
        kept[m]=(c,w)
    return kept

def sparse(n,services,budget):
    validate(n,services)
    if not 0<=budget<INF:raise ValueError("invalid budget")
    states={(1<<n)-1:(0,())};peak=1; operations=0
    for service in services:
        nxt={}
        for m,(c,w) in states.items():
            for j,(a,k) in enumerate(service):
                operations+=1
                q=m&a;v=c+k
                if v<=budget and (q not in nxt or v<nxt[q][0]):
                    nxt[q]=(v,w+(j,))
        states=prune(nxt);peak=max(peak,len(states))
    # Terminal maximal masks independent of cost, because all fit the budget.
    cols={m:v for m,v in states.items() if m and not any(m!=j and m&j==m for j in states)}
    return cols,peak,operations

def cover(n,masks):
    """Exact rational primal/dual fractional cover certificate or None."""
    if not masks or any(not any(m>>i&1 for m in masks) for i in range(n)):return None
    a=np.array([[(m>>i)&1 for m in masks] for i in range(n)],dtype=float)
    p=linprog(np.ones(len(masks)),A_ub=-a,b_ub=-np.ones(n),bounds=(0,None),method="highs")
    d=linprog(-np.ones(n),A_ub=a.T,b_ub=np.ones(len(masks)),bounds=(0,None),method="highs")
    if not p.success or not d.success:raise RuntimeError("LP failed")
    x,y=([F(float(max(0,v))).limit_denominator(10**7) for v in z] for z in (p.x,d.x))
    verify_cover(n,masks,x,y)
    return x,y

def verify_cover(n,masks,x,y):
    if len(x)!=len(masks) or len(y)!=n or any(v<0 for v in x+y) or sum(x)!=sum(y):
        raise ValueError("invalid exact cert")
    if any(sum(x[j] for j,m in enumerate(masks) if m>>i&1)<1 for i in range(n)):
        raise ValueError("infeasible cover")
    if any(sum(y[i] for i in range(n) if m>>i&1)>1 for m in masks):
        raise ValueError("infeasible dual")

def solve(n,services,budget,e,method="sparse"):
    if not isinstance(budget,int) or not 0<=budget<INF:raise ValueError("invalid budget")
    e=F(e)
    if e<1:raise ValueError("privacy multiplier must be at least 1")
    if method=="sparse":
        states,peak,ops=sparse(n,services,budget)
        masks=sorted(states);plans=[states[m][1] for m in masks]
    elif method=="dense":
        c=cost_table(n,services);masks=maximal(n,c,budget)
        plans=[reconstruct(services,m) for m in masks];peak=None;ops=None
    else:raise ValueError("invalid method")
    for m,w in zip(masks,plans):
        actual,c=evaluate(n,services,w)
        assert actual==m and c<=budget
    cert=cover(n,masks)
    if cert is None:return dict(value=F(0),masks=masks,plans=plans,cert=None,peak=peak,operations=ops)
    x,y=cert;tau=sum(x)
    s=e/(e+tau-1)
    b=[w/(e+tau-1) for w in x]
    q=[]
    for i in range(n):
        v=b.copy();left=1-sum(b)
        for j in sorted(range(len(masks)),key=lambda j:not(masks[j]>>i&1)):
            inc=min(left,(e-1)*b[j]);v[j]+=inc;left-=inc
        assert left==0
        q.append(v)
    assert all(sum(r)==1 and min(r)>=0 for r in q)
    assert all(max(q[i][j] for i in range(n))<=e*min(q[i][j] for i in range(n)) for j in range(len(masks)))
    assert min(sum(q[i][j] for j,m in enumerate(masks) if m>>i&1) for i in range(n))==s
    return dict(value=s,masks=masks,plans=plans,cert=cert,q=q,peak=peak,operations=ops)

def independent_certificate(n,services,e):
    """Exact rational conservative Holder bound for rational E.
    The dual is checked exactly. A rational lower bound of E^(-1/h)
    is found by integer/rational bisection, not an unchecked float.
    """
    e=F(e);h=len(services)
    if e<1:raise ValueError
    cert=cover(n,sorted(set(m for s in services for m,_ in s)))
    if cert is None:return F(0),None,F(0)
    _,y=cert;tau=sum(y);ymax=max(y)
    denominator=10**9
    lo=0;hi=denominator+1
    while lo+1<hi:
        k=(lo+hi)//2
        if e*F(k,denominator)**h<=1:lo=k
        else:hi=k
    q=F(lo,denominator)
    assert q**h*e<=1
    z=ymax+(tau-ymax)*q
    return F(1) if z<=1 else z**(-h),y,q

def independent_upper(n,services,e):
    """Numerical display of the analytic Holder bound (checked dual)."""
    e=float(e);h=len(services)
    if e<1:raise ValueError
    cert=cover(n,sorted(set(m for s in services for m,_ in s)))
    if cert is None:return 0.,None
    _,y=cert;tau=float(sum(y));ymax=float(max(y))
    import math
    bound=min(1.,math.exp(-h*math.log(ymax+(tau-ymax)*math.exp(-math.log(e)/h))))
    return bound,y

def independent_equal(n,services,e):
    """A feasible E-private product using optimal per-service equal log budget.
    Does NOT enforce a cross-service cost budget; ignore price for this control."""
    e=float(e);h=len(services);success=np.ones(n)
    for s in services:
        masks=sorted(set(m for m,_ in s));cert=cover(n,masks)
        if cert is None:return 0.
        x,_=cert;t=float(sum(x));r=e**(1/h); b=np.array([float(v)/(r+t-1) for v in x])
        for i in range(n):
            z=b.copy();residual=1-z.sum()
            for j in sorted(range(len(masks)),key=lambda j:not(masks[j]>>i&1)):
                inc=min(max(0,residual),(r-1)*b[j]);z[j]+=inc;residual-=inc
            success[i]*=sum(z[j] for j,m in enumerate(masks) if m>>i&1)
    return float(np.min(success))

def budget_for(n,services,e,target):
    """Minimum finite cost to realize target under full privacy model."""
    e=F(e);target=F(target)
    if not 0<target<=1 or e<1:raise ValueError("positive target and E>=1 required")
    c=cost_table(n,services);thresholds=sorted(set(int(z) for z in c if z<INF))
    lo=0;hi=len(thresholds)
    while lo<hi:
        k=(lo+hi)//2;cols=maximal(n,c,thresholds[k]);cert=cover(n,cols)
        value=F(0) if cert is None else e/(e+sum(cert[0])-1)
        if value>=target:hi=k
        else:lo=k+1
    return None if lo==len(thresholds) else thresholds[lo]
