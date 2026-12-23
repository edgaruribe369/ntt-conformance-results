# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Count distinct approval seats after eligibility and signature checks.
These are planning constraints, not a signature format or validation routine.
"""
import json
from itertools import combinations
from pathlib import Path

C_BYTES,P_BYTES=64,3309

def check(condition):
    if not condition:
        raise ValueError('invalid planning data or inconsistent result')

def floors(profile,absences=0):
    check(len(profile)==4 and all(type(v)==int and v>=0 for v in (*profile,absences)))
    a,b,h,u=(k+absences if k else 0 for k in profile)
    return max(a,h),max(b,h),h,u

def minimum(c,p,d,profile,absences=0,costs=(C_BYTES,P_BYTES)):
    """c,p count all eligible seats in each pool. d counts common seats."""
    check(all(type(v)==int and v>=0 for v in (c,p,d)) and d<=min(c,p))
    check(len(costs)==2 and all(type(v)==int and v>0 for v in costs))
    a,b,h,u=floors(profile,absences)
    if c<a or p<b or d<h or c+p-d<u:
        return None
    total=max(a+b,u+h)
    lo=max(a,total-p)
    hi=min(c,total-b)
    x=hi if costs[0]<=costs[1] else lo
    y=total-x
    z=max(h,total-(c+p-d))
    check(lo<=hi and x>=a and y>=b and x<=c and y<=p and z<=min(x,y,d))
    check(total-z>=u)
    return dict(classical=x,pq=y,both=z,distinct=total-z,
                bytes=x*costs[0]+y*costs[1])

def plan(C,P,profile,absences=0):
    """Realize a minimum using seat identifiers only. No private keys required."""
    C,P=set(C),set(P)
    opt=minimum(len(C),len(P),len(C&P),profile,absences)
    if opt is None:
        return None
    z=opt['both']
    shared=set(sorted(C&P)[:z])
    def take(pool,count):
        return set(sorted(pool)[:count])
    c=take(C-P,opt['classical']-z)
    p=take(P-C,opt['pq']-z)
    common=(C&P)-shared
    c|=take(common,opt['classical']-z-len(c))
    p|=take(common-c,opt['pq']-z-len(p))
    X,Y=c|shared,p|shared
    check((len(X),len(Y),len(X&Y))==(opt['classical'],opt['pq'],z))
    return X,Y

def verify_plan(X,Y,profile,f):
    # Check every allowed absence set for the small paper examples.
    seats=X|Y
    for k in range(min(f,len(seats))+1):
        for missing in combinations(seats,k):
            x,y=X-set(missing),Y-set(missing)
            if not all(v>=r for v,r in zip((len(x),len(y),len(x&y),len(x|y)),profile)):
                return False
    return True

EXAMPLES={
    'classical':([5,0,0,5],0),
    'parallel':([3,3,2,5],0),
    'late_transition':([0,3,0,5],0),
    'pair_continuity':([3,3,2,4],1),
    'pq_only':([0,5,0,5],0),
}

def examples():
    data={}
    for label,(profile,f) in EXAMPLES.items():
        C=set(range(5)) if label!='pq_only' else set()
        P=set(range(5))
        x,y=plan(C,P,profile,f)
        check(verify_plan(x,y,profile,f))
        data[label]={'profile':profile,'absences':f,'plan':minimum(len(C),len(P),len(C&P),profile,f)}
    return data

if __name__=='__main__':
    print(json.dumps(examples(),indent=2))
