# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Bounded TLS offer declines, deadlines and certificate freshness in release order."""
from collections import deque


def inputs(t, age, deadline, size, b, stall):
    if (not t or any(type(x) is not int or x < 0 for x in (*t, age, deadline, *size, b, stall))
            or any(i >= j for i, j in zip(t, t[1:])) or not deadline or len(size) != 3
            or not 0 < size[1] < size[0] <= size[2]):
        raise ValueError('need ordered integer times, positive deadline, 0 < resumed < full <= declined')


def rewrite(q, j, expired, full, upper, lower, cap, dead):
    """Decreasing j, q consists of (inclusive right endpoint, shifted latest finish)."""
    # The new top is j, so index j+1 is no longer needed.
    stop, value = q.pop()
    if not q or q[-1][0] < j:
        q.append((j, value))
    if full < lower:
        full = dead
    if upper < lower or upper <= full:
        q.clear()
        q.append((j, min(full, cap)))
        return
    # Offer not allowed or cannot help for these old anchors.
    while q and (q[0][0] <= expired or q[0][1] < lower or q[0][1] <= full):
        end, _ = q.popleft()
        expired = max(expired, end)
    if expired:
        q.appendleft((expired, full))
    high = min(upper, cap)
    if q[-1][1] >= high:
        while q and q[-1][1] >= high:
            q.pop()
        q.append((j, high))


def feasible(t, age, deadline, size, b, rate, stall=0, offers=None, direct=None):
    """Assumes checked inputs. Rate is positive integer kbit/s. Times in microseconds."""
    f,r,h = (8000*x + stall*rate for x in size)
    n = len(t)
    dead = -n*r - 1
    q = [deque([(n, rate*(t[-1]+deadline) - n*r)]) for _ in range(b+1)]
    expired = n-1
    for j in range(n-1,0,-1):
        while expired and t[expired-1] >= t[j]-age:
            expired -= 1
        lower = rate*t[j] - j*r
        cap = rate*(t[j-1]+deadline) - j*r
        if offers is not None and b:
            offers[j] = q[b-1][-1][1] + (j+1)*r - h
        for k in range(b,-1,-1):
            full = q[k][-1][1] - (f-r)
            if direct is not None:
                direct[j][k] = full + j*r
            upper = q[k-1][-1][1] - (h-r) if k else q[k][-1][1]
            rewrite(q[k], j, expired, full, upper, lower, cap, dead)
    return q[b][-1][1] - (f-r) >= rate*t[0]


def fixed(t, deadline, size, b, rate, flags, stall=0):
    """Worst finish for an age-legal fixed bitmap. First full. Declines only refresh."""
    f,r,h = (8000*x + stall*rate for x in size)
    end = [0]*(b+1)
    for x, z in zip(t, flags):
        start = x*rate
        if z:
            end = [max(start,y)+f for y in end]
        else:
            for k in range(b,0,-1):
                end[k] = max(end[k]+r, max(start,end[k-1])+h)
            end[0] = max(start, end[0])+r
        if end[b] > start + deadline*rate:
            return False
    return True


def threshold(t, age, deadline, size, b, stall=0, flags=None):
    inputs(t, age, deadline, size, b, stall)
    if flags is not None:
        stamp = None
        if len(t) != len(flags):
            raise ValueError('length')
        for x,z in zip(t,flags):
            if z == 1:
                stamp = x
            if z not in (0,1) or stamp is None or x-stamp > age:
                raise ValueError('fixed policy must be age-legal even without declines')
        test = lambda v: fixed(t,deadline,size,b,v,flags,stall)
    else:
        test = lambda v: feasible(t,age,deadline,size,b,v,stall)
    # An interval with nonpositive time left after mandatory serial stalls precludes service.
    end = 0
    for x in t:
        end = max(end,x)+stall
        if end >= x+deadline:
            return None
    # Integer releases imply every window then has at least one microsecond left.
    lo, hi = 0, (8000*size[-1] + deadline - stall - 1)//(deadline-stall)
    while not test(hi):
        lo, hi = hi, hi*2
    while hi-lo > 1:
        v = (lo+hi)//2
        if test(v):
            hi = v
        else:
            lo = v
    return hi



def suffix(t, age):
    """Least possible number of additional full jobs after each full job."""
    out = [0]*len(t)
    k = len(t)
    for j in reversed(range(len(t))):
        while t[k-1] > t[j]+age:
            k -= 1
        if k < len(t):
            out[j] = 1 + out[k]
    return out


def nominal(t, age, deadline, size, b, rate, slack=0, stall=0):
    """Whether a robust policy uses at most K+slack fulls if every ticket is accepted."""
    f,r,h = (8000*x + stall*rate for x in size)
    offers = [None]*len(t)
    if not feasible(t,age,deadline,size,b,rate,stall,offers):
        return False
    after = suffix(t,age)
    limit = after[0]+1+slack
    live = {(0,1):rate*t[0]+f}
    for j in range(1,len(t)):
        start = rate*t[j]
        bound = start + rate*deadline
        nxt = {}
        for (l,k),end in live.items():
            now = max(start,end)
            if k+1+after[j] <= limit and now+f <= bound:
                key = (j,k+1)
                nxt[key] = min(nxt.get(key,bound),now+f)
            if (t[j]-t[l] <= age and now+r <= bound and
                    (not b or now <= offers[j])):
                nxt[l,k] = now+r
        if not nxt:
            return False
        live = nxt
    return True


def policy(t, age, deadline, size, b, rate, stall=0):
    """Latest scaled starts allowing a full job. Initial job mandatory, later choose full
    when scaled start <= direct[j][remaining], else offer. Entry j=0 unused.
    Valid only on a feasible history starting at job 0 with this exact release trace.
    """
    inputs(t, age, deadline, size, b, stall)
    if type(rate) is not int or rate < 1:
        raise ValueError("positive integer rate required")
    direct = [[None]*(b+1) for x in t]
    if feasible(t,age,deadline,size,b,rate,stall,direct=direct):
        return direct
    return None
