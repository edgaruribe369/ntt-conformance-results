# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline ordered transmission budget, integer microseconds and kilobits/s."""
from bisect import bisect_left


def check(ts,age,D,full,resume):
    if (any(type(t)!=int or t<0 for t in [*ts,age,D,full,resume])
        or D<1 or resume<1 or full<=resume or not ts or any(a>=b for a,b in zip(ts,ts[1:]))):
        raise ValueError('increasing releases, nonnegative age, positive deadline and full>resume')


def cycle(parent):
    # A current dependency loop contains at least one strict stale inequality.
    done=[0]*len(parent)
    for mark,i in enumerate(range(len(parent)),1):
        while i>=0 and not done[i]:
            done[i]=mark
            i=parent[i]
        if i>=0 and done[i]==mark:
            return True
    return False


def place(ts,age,D,full,resume,rate):
    """Minimum full count at a given integer rate or None if infeasible."""
    check(ts,age,D,full,resume)
    if type(rate)!=int or rate<0:
        raise ValueError('nonnegative integer rate')
    n=len(ts)
    if 8000*full>rate*D:
        return None
    w=8000*resume
    gap=8000*(full-resume)
    p=[bisect_left(ts,t-age) for t in ts]
    z=[0]+[i*w-rate*t for i,t in enumerate(ts,1)]
    delta=rate*D
    B=[0]*(n+1)
    parent=[-1]*(n+1)
    for sweep in range(n+1):
        old=B[:]
        for j in range(1,n+1):
            if B[j-1]>B[j]:
                B[j],parent[j]=B[j-1],j-1
            k=p[j-1]
            if B[k]+1>B[j]:
                B[j],parent[j]=B[k]+1,k
        high=None
        for j in range(n,0,-1):
            v=B[j]*gap+z[j]-delta
            if high is None or v>high:
                high,source=v,j
            if B[j]-1>B[j-1]:
                B[j-1],parent[j-1]=B[j]-1,j
            val=(high-z[j]+w+gap-1)//gap
            if val>B[j-1]:
                B[j-1],parent[j-1]=val,source
            if B[j-1]>j-1:
                return None
        if sweep>=1 and B!=old and cycle(parent):
            return None
        if B==old:
            plan=[y-x for x,y in zip(B,B[1:])]
            if not valid(ts,age,D,full,resume,rate,plan):
                raise ArithmeticError('invalid certificate')
            return plan
    return None


def valid(ts,age,D,full,resume,rate,plan):
    if len(ts)!=len(plan):
        return False
    stamp=None
    end=0
    for t,x in zip(ts,plan):
        if x not in (0,1):
            return False
        if x:
            stamp=t
        if stamp is None or t-stamp>age:
            return False
        end=max(end,t*rate)+(full if x else resume)*8000
        if end>(t+D)*rate:
            return False
    return True


def threshold(ts,age,D,full,resume,forced=None):
    check(ts,age,D,full,resume)
    lo=0
    hi=(8000*len(ts)*full+D-1)//D
    if forced is not None and not valid(ts,age,D,full,resume,hi,forced):
        raise ValueError('invalid forced policy')
    while hi-lo>1:
        mid=(lo+hi)//2
        if (valid(ts,age,D,full,resume,mid,forced) if forced is not None else
            place(ts,age,D,full,resume,mid) is not None):
            hi=mid
        else:
            lo=mid
    return hi


def earliest_expiry(ts,age):
    flags=[]
    stamp=None
    for t in ts:
        x=stamp is None or t-stamp>age
        flags.append(int(x))
        if x:
            stamp=t
    return flags
