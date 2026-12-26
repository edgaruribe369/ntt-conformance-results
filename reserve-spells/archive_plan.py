"""Worst continuous low-stock spell and exact loss-resilient archive sizing.
Reports are (safe start, safe end, collection batch), ordered in all fields.
a counts erased batches, b additional erased records. All times use one unit.
"""
# SPDX-License-Identifier: MIT
from itertools import groupby


def groups(intervals,H,a,b):
    if min(H,a,b)<0:
        raise ValueError("negative horizon or budget")
    last = None
    for point in intervals:
        l,r,_ = point
        if not 0<=l<=r<=H or (last and any(x>y for x,y in zip(last,point))):
            raise ValueError("invalid or unordered supports")
        last = point
    for _,group in groupby(enumerate(intervals),lambda kv:kv[1][2]):
        yield [(i,l,r) for i,(l,r,_) in group]


def merge(p,tail,a,b):
    """tail contains up to b+1 most recent right endpoints, latest first."""
    if not tail:
        return p
    w = b+1
    return tuple(min(p[i-w] if i>=w else tail[0],
                     tail[j] if j<len(tail) else p[i-len(tail)])
                 for i in range(len(p)) for j in (i%w,))


def worst(intervals,H,a,b):
    intervals = tuple(intervals)
    a,b = min(a,len(intervals)),min(b,len(intervals))
    if min(a,b,H)<0:
        raise ValueError("negative bound")
    p = (0,)*((a+1)*(b+1))
    ans = 0
    for batch in groups(intervals,H,a,b):
        tail = ()
        current = p
        for _,l,r in batch:
            ans = max(ans,l-current[-1])
            tail = (r,)+tail[:b]
            current = merge(p,tail,a,b)
        p = current
    return max(ans,H-p[-1])


def pareto(states):
    frontier = {}
    for key in sorted(states,key=lambda k:(states[k][0],-sum(k))):
        if not any(all(x>=y for x,y in zip(other,key)) for other in frontier):
            frontier[key] = states[key]
    return frontier


def solve(intervals,H,D,a,b,*,stats=None):
    """Return optimal zero-based retained indices, or None when infeasible."""
    if D<0 or min(a,b,H)<0:
        raise ValueError("negative bound")
    intervals = tuple(intervals)
    a,b = min(a,len(intervals)),min(b,len(intervals))
    frontier = {(0,)*((a+1)*(b+1)):(0,None)}
    peak = 1
    for batch in groups(intervals,H,a,b):
        # Keep old profile and recent selected endpoints of the active batch.
        working = {(p,()):v for p,v in frontier.items()}
        for i,l,r in batch:
            nxt = {}
            for (p,t), (cost,chain) in working.items():
                if l-merge(p,t,a,b)[-1]>D:
                    continue
                for key,inc in (((p,t),0),((p,(r,)+t[:b]),1)):
                    if key not in nxt or cost+inc<nxt[key][0]:
                        nxt[key] = cost+inc, ((i,chain) if inc else chain)
            working = nxt
        end = {}
        for (p,t),v in working.items():
            q = merge(p,t,a,b)
            if q not in end or v[0]<end[q][0]:
                end[q] = v
        if not end:
            return None
        frontier = pareto(end)
        peak = max(peak,len(frontier))
    if stats is not None:
        stats["peak"] = peak
    options = [v for q,v in frontier.items() if H-q[-1]<=D]
    if not options:
        return None
    _,chain = min(options,key=lambda v:v[0])
    out = []
    while chain:
        i,chain = chain
        out.append(i)
    return tuple(reversed(out))
