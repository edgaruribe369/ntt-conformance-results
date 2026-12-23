# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp reserve range from cumulative demand bounds and per-slot ceilings.

Supply and ceilings have length n. Lower and upper have length n+1,
and count from an exact zero at time zero. All quantities are nonnegative
integers in the same units. There is no expiration. Supply and demand
are netted within each slot and the store starts full.
"""
from collections import deque
from itertools import accumulate


def _inputs(supply, caps, lower, upper):
    n = len(caps)
    if (len(supply) != n or len(lower) != n+1 or len(upper) != n+1
            or lower[0] != 0 or upper[0] != 0
            or any(type(x) != int or x < 0 for seq in (supply,caps,lower,upper) for x in seq)):
        raise ValueError('nonnegative integer inputs, n+1 bounds and exact zero origin required')
    a = list(lower)
    b = list(upper)
    for i in range(1,n+1):
        a[i] = max(a[i-1],a[i])
        b[i] = min(b[i-1]+caps[i-1],b[i])
    for i in range(n-1,-1,-1):
        a[i] = max(a[i],a[i+1]-caps[i])
        b[i] = min(b[i],b[i+1])
    if any(x > y for x,y in zip(a,b)):
        raise ValueError('inconsistent demand bounds')
    return list(accumulate(supply,initial=0)),list(accumulate(caps,initial=0)),a,b


def _worst(S,C,a,b):
    # Track a prefix minimum left of p and a window minimum on [p,j].
    q = deque()
    p = 0
    left = None
    best = (0,0,0)
    for j in range(len(C)):
        while p < j and a[p]-C[p] > b[j]-C[j]:
            if left is None or a[p]-S[p] < a[left]-S[left]:
                left = p
            p += 1
        if left is not None:
            best = max(best,(b[j]-S[j]-a[left]+S[left],left,j))
        while q and q[0] < p:
            q.popleft()
        while q and C[q[-1]]-S[q[-1]] >= C[j]-S[j]:
            q.pop()
        q.append(j)
        i = q[0]
        best = max(best,(C[j]-S[j]-C[i]+S[i],i,j))
    reserve,i,j = best
    witness = a[:i+1] + [min(b[t],a[i]+C[t]-C[i]) for t in range(i+1,len(C))]
    return reserve,(i,j),witness


def _greedy(S,C,a,b,H):
    path = [0]
    floor = 0
    for j in range(1,len(C)):
        x = min(b[j],path[-1]+C[j]-C[j-1],H+S[j]+floor)
        if x < a[j]:
            return None
        path.append(x)
        floor = min(floor,x-S[j])
    return path


def worst(supply, caps, lower, upper):
    """Return the largest possible reserve, tight interval (i,j] and cumulative witness."""
    return _worst(*_inputs(supply,caps,lower,upper))


def reserve_range(supply, caps, lower, upper):
    """Return attainable endpoint reserves and cumulative witness paths for each."""
    model = _inputs(supply,caps,lower,upper)
    upper_bound,interval,path = _worst(*model)
    lo,hi = -1,upper_bound
    while hi-lo > 1:
        mid = (lo+hi)//2
        if _greedy(*model,mid) is None:
            lo = mid
        else:
            hi = mid
    return dict(minimum=hi, maximum=upper_bound, critical_interval=interval,
                min_path=_greedy(*model,hi), max_path=path)


def evaluate(supply, path):
    """Maximum segment deficit for a cumulative demand witness."""
    balance = low = value = 0
    if len(path)!=len(supply)+1 or path[0]!=0:
        raise ValueError('path length or origin')
    for x0,x1,y in zip(path,path[1:],supply):
        balance += x1-x0-y
        low = min(low,balance)
        value = max(value,balance-low)
    return value


def witness(supply,caps,lower,upper,target):
    """Find a cumulative path requiring exactly target units, or raise ValueError."""
    out=reserve_range(supply,caps,lower,upper)
    if type(target)!=int or not out['minimum']<=target<=out['maximum']:
        raise ValueError('reserve outside attainable integer interval')
    low=out['min_path']
    high=out['max_path']
    pivot=list(map(min,low,high))
    # Adjacent paths differ pointwise by 0 or 1. Bracket the target by values.
    # The function along this walk need not be monotone.
    if evaluate(supply,pivot)<=target:
        start,end=pivot,high
    else:
        start,end=low,pivot
    gap=max(abs(x-y) for x,y in zip(start,end))
    l,r=0,gap
    def path(h):
        if start is pivot:
            return [min(y,x+h) for x,y in zip(start,end)]
        return [min(x,y+gap-h) for x,y in zip(start,end)]
    while r-l>1:
        m=(l+r)//2
        if evaluate(supply,path(m))<=target:
            l=m
        else:
            r=m
    for h in (l,r):
        x=path(h)
        if evaluate(supply,x)==target:
            return x
    raise ArithmeticError('missing attainable value')
