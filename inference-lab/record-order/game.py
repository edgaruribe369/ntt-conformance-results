# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Choose one public unit for a session. Verify minimax overhead in exact arithmetic."""
from fractions import Fraction as F
from pathlib import Path
from math import lcm
from random import SystemRandom
import json
import numpy as np
from scipy.optimize import linprog
from frames import breakpoints,divup

HERE=Path(__file__).resolve().parent

def require(ok,msg):
    if not ok:raise ArithmeticError(msg)

def linear(rows):
    """Solve a square system with rational coefficients and final RHS column."""
    a=[list(map(F,row)) for row in rows]
    for i in range(len(a)):
        j=next(j for j in range(i,len(a)) if a[j][i])
        a[i],a[j]=a[j],a[i]
        d=a[i][i]
        a[i]=[v/d for v in a[i]]
        for j,r in enumerate(a):
            if j!=i and r[i]:
                a[j]=[v-r[i]*w for v,w in zip(r,a[i])]
    return [r[-1] for r in a]

def game(a,capped=False):
    xs=sorted(set(a))
    u=sorted({s for x in a for s in breakpoints(x)})
    if capped:
        u=[s for s in u if all(5*(s+22)*divup(x,s)<=7*(x+22) for x in xs)]
    return xs,u

def cost(x,s):
    if not 0<x<=16384 or not 0<s<=16384:raise ValueError('single-flush study cap')
    return F((s+22)*divup(x,s),x+22)

def solve(a,capped=False):
    xs,units=game(a,capped)
    mat=np.array([[float(cost(x,s)) for s in units] for x in xs])
    n,m=mat.shape
    res=linprog([0]*m+[1],A_ub=np.c_[mat,-np.ones(n)],b_ub=np.zeros(n),
                A_eq=[[1]*m+[0]],b_eq=[1],method='highs',options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
    require(res.success,'support search')
    ss=[s for s,v in zip(units,res.x) if v>1e-9]
    xx=[x for x,v in zip(xs,res.ineqlin.marginals) if v< -1e-9]
    if len(ss)<len(xx):ss=[s for s,v in zip(units,res.lower.marginals) if v<1e-9]
    k=len(ss)
    require(k==len(xx),'use archived rational basis on a degenerate solve')
    mu=linear([[cost(x,s) for s in ss]+[-1,0] for x in xx]+[[1]*k+[0,1]])
    nu=linear([[cost(x,s) for x in xx]+[-1,0] for s in ss]+[[1]*k+[0,1]])
    require(mu[-1]==nu[-1],'basis')
    return dict(value=str(mu[-1]),units={str(s):str(v) for s,v in zip(ss,mu) if v},
                sizes={str(x):str(v) for x,v in zip(xx,nu)})

def verify(a,cert,capped=False):
    xs,units=game(a,capped)
    v=F(cert['value'])
    p={int(s):F(z) for s,z in cert['units'].items()}
    q={int(x):F(z) for x,z in cert['sizes'].items()}
    require(set(p)<=set(units) and set(q)<=set(xs),'supports')
    for t in (p,q):require(min(t.values())>0 and sum(t.values())==1,'normalization')
    avg={x:sum(w*cost(x,s) for s,w in p.items()) for x in xs}
    lower={s:sum(w*cost(x,s) for x,w in q.items()) for s in units}
    require(max(avg.values())==min(lower.values())==v,'exact duality')
    d,s=min((max(cost(x,s) for x in xs),s) for s in units)
    require(d>v,'strict gain on this inventory')
    return dict(distinct_sizes=len(xs),candidate_units=len(units),unit_support=len(p),
                deterministic_unit=s,deterministic_peak=str(d),
                peak_percent=round(float((d-1)*100),8),mixed_percent=round(float((v-1)*100),8),
                max_single_session_percent=round(100*float(max(cost(x,u) for x in xs for u in p)-1),8),
                uniform_mean_bytes=round(float(sum(avg[x]*(x+22) for x in a)/len(a)),8))

def draw(cert,rng=None):
    """Select once independently of requests. Retain the unit for the entire stream."""
    probs=[(int(k),F(t)) for k,t in cert['units'].items()]
    denom=lcm(*(t.denominator for k,t in probs))
    ticket=(rng or SystemRandom()).randrange(denom)
    for k,p in probs:
        ticket-=int(denom*p)
        if ticket<0:return k
    raise ArithmeticError('draw')

def datasets():
    for name,values in json.loads((HERE/'corpus-results.json').read_text())['lengths'].items():
        for mode,extra in [('source',4),('signed',3377)]:
            yield name+'_'+mode,[x+extra for x in values]

if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--solve']:
        print(json.dumps({k+suffix:solve(a,cap) for k,a in datasets() for suffix,cap in [('',False),('_cap',True)]},indent=2))
    else:
        certs=json.loads((HERE/'policies.json').read_text())
        print(json.dumps({k+suffix:verify(a,certs[k+suffix],cap) for k,a in datasets() for suffix,cap in [('',False),('_cap',True)]},indent=2))
