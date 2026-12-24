# SPDX-License-Identifier: MIT
"""Offline finite compatibility models. No network or certificate validation."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

def _matrix(rows):
    a=np.asarray(rows)
    if a.ndim!=2 or min(a.shape)==0 or not np.all((a==0)|(a==1)):
        raise ValueError("nonempty rectangular binary incidence matrix required")
    return a.astype(int)

def _rational(v):
    return [F(float(max(0,x))).limit_denominator(10**7) for x in v]

def fractional_cover(rows):
    """Return exact checked primal and dual vectors or None if a row is empty.

    Numerics discover a candidate rational witness, never establish exactness.
    """
    a=_matrix(rows); n,m=a.shape
    if not np.all(a.sum(axis=1)): return None
    p=linprog(np.ones(m),A_ub=-a,b_ub=-np.ones(n),bounds=(0,None),method='highs')
    d=linprog(-np.ones(n),A_ub=a.T,b_ub=np.ones(m),bounds=(0,None),method='highs')
    if not p.success or not d.success: raise RuntimeError("fractional LP failed")
    x,y=_rational(p.x),_rational(d.x)
    if not (all(v>=0 for v in x+y)
            and all(sum(x[j] for j in range(m) if a[i,j])>=1 for i in range(n))
            and all(sum(y[i] for i in range(n) if a[i,j])<=1 for j in range(m))
            and sum(x)==sum(y)):
        raise RuntimeError("no exact primal/dual witness at chosen denominator bound")
    return x,y

def construct(rows, e, baseline):
    """From column lower bounds produce a rational row-stochastic channel.

    Fill eligible positions first, then remaining positions if needed.
    """
    a=_matrix(rows); n,m=a.shape; e=F(e); b=list(map(F,baseline))
    if e<1 or len(b)!=m or any(v<0 for v in b) or not sum(b)<=1<=e*sum(b):
        raise ValueError("invalid column baseline")
    q=[]
    for row in a:
        v=b.copy(); deficit=1-sum(v)
        for j in sorted(range(m),key=lambda j:-int(row[j])):
            inc=min(deficit,(e-1)*b[j])
            v[j]+=inc
            deficit-=inc
        assert deficit==0
        q.append(v)
    return q

def check(rows,e,q):
    a=_matrix(rows); n,m=a.shape; e=F(e)
    assert len(q)==n and all(len(r)==m for r in q)
    assert all(sum(r)==1 and min(r)>=0 for r in q)
    for j in range(m):
        c=[q[i][j] for i in range(n)]
        assert max(c)<=e*min(c)
    return [sum(q[i][j] for j in range(m) if a[i,j]) for i in range(n)]

def optimal(rows,e):
    a=_matrix(rows); e=F(e)
    if e<1: raise ValueError("privacy multiplier must be >= 1")
    cert=fractional_cover(a)
    if cert is None:
        # An empty row necessarily makes the minimum utility zero.
        m=a.shape[1]; q=[[F(1,m)]*m for _ in a]
        return F(0),q,None
    x,y=cert; tau=sum(x)
    b=[v/(tau+e-1) for v in x]
    q=construct(a,e,b)
    s=e/(tau+e-1)
    assert min(check(a,e,q))==s
    return s,q,cert

def per_profile(rows,e,targets):
    """Reduced feasibility LP for heterogeneous success targets.

    Returns a numerical witness only after direct numerical checks.
    Used independently of the exact uniform theorem.
    """
    a=_matrix(rows); n,m=a.shape; e=float(e)
    t=np.array(targets,dtype=float)
    if e<1 or t.shape!=(n,) or min(t)<0 or max(t)>1: raise ValueError
    ub=np.concatenate((np.ones((1,m)),-np.ones((1,m)),-a,1-a))
    rhs=np.concatenate(([1,-1/e],-t/e,1-t))
    r=linprog(np.zeros(m),A_ub=ub,b_ub=rhs,bounds=(0,None),method="highs")
    if r.status==2:return None
    if not r.success:raise RuntimeError("solver failed")
    assert max(ub@r.x-rhs)<1e-7
    return r.x

def baselines(rows,e):
    a=_matrix(rows); m=a.shape[1]; e=F(e)
    k=int(min(a.sum(axis=1)))
    if k==0:return F(0),F(0)
    uniform_weight=F(e*k,m+(e-1)*k)
    one_favorite=F(e+k-1,e+m-1)
    return uniform_weight,one_favorite
