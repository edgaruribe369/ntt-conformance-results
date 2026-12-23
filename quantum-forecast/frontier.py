# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline count model for preauthorized classes. No key material or network I/O."""
from bisect import bisect_right
from collections import deque


def _check(jobs, ends=None, targets=None):
    for s,d,u in jobs:
        if any(type(v) is not int or v < 0 for v in (s,d,u)) or u>d:
            raise ValueError("integer service counts, with 0 <= u <= d, required")
    if ends is not None and (len(ends)!=len(jobs) or any(type(t) is not int for t in ends)
            or any(a>=b for a,b in zip(ends,ends[1:]))):
        raise ValueError("one strictly increasing integer timestamp per slot required")
    if targets is not None and (len(targets)!=len(jobs)
            or any(type(t) is not int or t<0 for t in targets)):
        raise ValueError("one nonnegative integer target per slot required")


def capacity(jobs, targets=None):
    """Return minimum stock capacity and the corresponding suffix requirements.

    None uses unrestricted planning within the eligibility ceiling. Specifying
    targets imposes the capped assignment policy, EVEN if the targets are high.
    q[i] is the minimum stock needed after i slots, assuming capacity >= max(q).
    """
    _check(jobs,targets=targets)
    q=[0]*(len(jobs)+1)
    for i in range(len(jobs)-1,-1,-1):
        s,d,u=jobs[i]
        allowed = u if targets is None or targets[i]>=q[i+1] else 0
        q[i]=max(0,q[i+1]+d-s-allowed)
    return max(q),q


def run(jobs, B, targets):
    """Return an assignment vector. None indicates negative primary inventory."""
    _check(jobs,targets=targets)
    if type(B) is not int or B<0:
        raise ValueError("nonnegative integer capacity required")
    stock=B
    schedule=[]
    for (s,d,u),target in zip(jobs,targets):
        stock+=s-d
        x=min(u,max(0,min(B,target)-stock))
        stock=min(B,stock+x)
        if stock<0:
            return None
        schedule.append(x)
    return schedule


def preview(jobs, ends, horizon):
    """Truncated perfect targets. Complete slots only. The present slot is known."""
    _check(jobs,ends)
    if type(horizon) is not int or horizon<0:
        raise ValueError("nonnegative integer duration required")
    z=[]
    total=0
    for s,d,u in jobs:
        total+=d-s-u
        z.append(total)
    last=0
    maxima=deque()
    targets=[]
    for i,t in enumerate(ends):
        while last<len(z) and ends[last]<=t+horizon:
            while maxima and z[maxima[-1]]<=z[last]:
                maxima.pop()
            maxima.append(last)
            last+=1
        while maxima[0]<i:
            maxima.popleft()
        targets.append(z[maxima[0]]-z[i])
    return targets


def thresholds(jobs, ends):
    """Return (minimum full capacity, full targets, capacity cutoffs, lookahead).

    Lists use zero-based slot order. For feasible B, full assignment is positive
    in slot i iff B < cutoffs[i]. Unneeded entries use a cutoff of zero.
    """
    _check(jobs,ends)
    B0,q=capacity(jobs)
    r=q[1:]
    delay=[0]*len(jobs)
    for i in range(len(jobs)-1,-1,-1):
        if r[i]==0:
            first=ends[i]
        delay[i]=first-ends[i]
    G=[0]
    for s,d,u in jobs:
        G.append(G[-1]+d-s)
    # Both stacks use prefix indices. neg_high holds the negatives of
    # suffix maxima in increasing order. low holds indices of suffix minima.
    high,neg_high,low=[],[],[]
    cuts=[]
    for i,(_,_,u) in enumerate(jobs):
        while high and G[high[-1]]<=G[i]:
            high.pop()
            neg_high.pop()
        high.append(i)
        neg_high.append(-G[i])
        while low and G[low[-1]]>=G[i]:
            low.pop()
        low.append(i)
        E=G[i+1]+r[i]
        cut=0
        if u and E>G[i]:
            p=bisect_right(neg_high,-E)
            j=high[p-1] if p else -1
            k=low[bisect_right(low,j)]
            cut=E-G[k]
        cuts.append(cut)
    return B0,r,cuts,delay


def frontier(B0,cuts,delay):
    """All (minimum duration, required capacity) steps, in increasing duration."""
    if (type(B0) is not int or B0<0 or len(cuts)!=len(delay) or
        any(type(v) is not int or v<0 for seq in (cuts,delay) for v in seq)):
        raise ValueError("invalid thresholds")
    events={}
    for k,t in zip(cuts,delay):
        if t>0 and k>B0:
            events[t]=max(events.get(t,0),k)
    output=[]
    value=B0
    for t in sorted(events,reverse=True):
        if events[t]>value:
            output.append((t,value))
            value=events[t]
    output.append((0,value))
    return output[::-1]


def horizon_for(B, B0, cuts, delays):
    if B<B0:
        return None
    return max((t for k,t in zip(cuts,delays) if k>B),default=0)


def one_sided_capacity(B0,cuts,r,targets):
    """Exact required capacity for pointwise underestimates of full targets."""
    if len(cuts)!=len(r) or len(r)!=len(targets) or any(
            type(b) is not int or b<0 or b>a for a,b in zip(r,targets)):
        raise ValueError("targets outside required range")
    return max(B0,max((k for k,a,b in zip(cuts,r,targets) if b<a),default=0))
