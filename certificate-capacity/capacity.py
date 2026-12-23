# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Planning arithmetic. No CA requests, production data, or network calls."""
from itertools import accumulate
import json

def need(n,delay,slots):
    """Cumulative issuance required through t, including the t=0 feasibility test."""
    if any(type(i)!=int or i<0 for i in (n,delay,*slots)):
        raise ValueError('nonnegative integral inputs required')
    suffix=[0]+list(accumulate(reversed(slots)))
    H=len(slots)
    return [max(0,n-suffix[max(0,H-t-delay)]) for t in range(H+1)]

def feasible(c,demands,scenarios,k,y):
    """Exact test for any portfolio given totals y at the end of common slot k."""
    H=len(c)
    if not scenarios or not demands or not 0<=k<=H or len(y)!=len(demands):
        raise ValueError('dimensions')
    if any(type(i)!=int or i<0 for i in (*c,*demands,*y)):
        raise ValueError('nonnegative integral totals required')
    if any(len(w)!=len(demands) or any(len(b)!=H+1 or b[-1]!=n or
        any(i>j or i<0 for i,j in zip(b,b[1:])) for b,n in zip(w,demands)) for w in scenarios):
        raise ValueError('invalid prefix requirements')
    C=[0]+list(accumulate(c))
    if sum(y)>C[k] or any(z>n for z,n in zip(y,demands)):
        return False
    for t in range(k+1):
        L=[max(b[t] for b in by_group) for by_group in zip(*scenarios)]
        if sum(L)>C[t] or any(a>r for a,r in zip(L,y)):
            return False
    for t in range(k+1,H+1):
        if any(sum(max(0,b[t]-r) for b,r in zip(w,y))>C[t]-C[k] for w in scenarios):
            return False
    return True

def balanced(total,m):
    return [(total+i)//m for i in range(m)]

def schedules(m=3,n=5000000,H=120,delay=6,down=24,install=75000):
    if not (m>=1 and 0<=down<=H):
        raise ValueError('bad scenario')
    good=need(n,delay,[install]*H)
    bad=need(n,delay,[install]*(H-down)+[0]*down)
    return [[bad if i==g else good for i in range(m)] for g in range(m)]

def possible(perminute,k,worlds):
    m=len(worlds[0])
    H=len(worlds[0][0])-1
    n=worlds[0][0][-1]
    # Precondition: equal demands and a scenario family invariant under group relabeling.
    y=balanced(min(m*n,60*perminute*k),m)
    return feasible([60*perminute]*H,[n]*m,worlds,k,y)

def rate(k,worlds):
    lo,hi=-1,sum(b[-1] for b in worlds[0])
    if not possible(hi,k,worlds):
        return None
    while hi-lo>1:
        mid=(hi+lo)//2
        if possible(mid,k,worlds):
            hi=mid
        else:
            lo=mid
    return hi

def report():
    out={'horizon_hours':120,'slots_minutes':60,'groups':3,
         'demand_per_group':5000000,'deployment_per_group_per_hour':75000,
         'lag_hours':6,'lost_tail_hours':24,'reported_approx_issuance_per_minute':1200}
    worlds=schedules()
    # Integer rates in certificates per minute, held constant through each hour.
    bounds=[rate(k,worlds) for k in range(121)]
    if any(i>j for i,j in zip(bounds,bounds[1:])):
        raise ValueError('notice monotonicity')
    out['minimum_by_notice_hour']=bounds
    out['latest_feasible_notice']={str(r):max((i for i,v in enumerate(bounds) if v<=r),default=None)
                                   for r in [1200,2084,2193,2250,2300,2400,2500,2600,2700,2778]}
    out['sensitivity_columns']=['lag','lost_tail','k0','k48','k72','k96','k120']
    out['sensitivity']=[[ell,tail]+[rate(k,schedules(delay=ell,down=tail)) for k in [0,48,72,96,120]]
                        for ell in [0,6,12] for tail in [0,12,24,36,48,54]]
    return out

def last_notice(m,n,H,delay,down,r,c):
    """Latest end-of-slot revelation for one unknown lost tail, positive supply. Units per slot."""
    if min(m,n,r)<1 or min(delay,down)<0 or delay+down>=H or c<0:
        raise ValueError('outside the closed-form regime')
    A=H-delay-down
    B=H-delay
    if n>r*A or c*B<m*n or c*A<n+(m-1)*max(0,n-r*down):
        return None
    s=min(c,r)
    if c*A>=m*n:
        return H
    return m*(s*A-n)//(m*s-c)

if __name__=='__main__':
    print(json.dumps(report(),indent=1))
