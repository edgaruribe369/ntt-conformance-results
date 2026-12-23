# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact finite-trace storage for repeated, disjoint duplicate-service events."""
from dataclasses import dataclass
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from handoff import EMPTY, Queue, leaf, join
from rates import observations, SCALE


@dataclass(frozen=True)
class Event:
    c: int                 # index of start boundary
    d: int                 # index of end boundary
    start: int             # time
    end: int
    alone: int             # capacity in isolation
    leaving: int           # A
    entering: int          # V
    extra: int             # E
    reference: int         # baseline depletion at entry minus Gc


def calendar(t, g, e, length):
    """Output baseline, ordered events with one duration rounded to boundaries."""
    n = len(g)
    if len(t) != n+1 or len(e) != n or any(a>=b for a,b in zip(t,t[1:])):
        raise ValueError("increasing clock and matching shapes required")
    if (any(type(x) is not int for v in (g, t, e) for x in v) or
            type(length) is not int or length <= 0 or any(x<0 for x in e)):
        raise ValueError("integer inputs, positive duration, nonnegative increments required")
    right = [EMPTY]*(n+1)
    for i in range(n-1,-1,-1):
        right[i] = join(leaf(g[i]), right[i+1])
    q = Queue()
    left = EMPTY
    d = 0
    rows = []
    for c in range(n):
        if t[c]+length > t[-1]:
            break
        while t[d] < t[c]+length:
            q.put(leaf(g[d]+e[d]))
            d += 1
        middle = q.aggregate()
        pre = join(left, middle)
        post = join(middle, right[d])
        Gc = left[0]
        Gd = right[0][0] - right[d][0]
        rows.append(Event(c, d, t[c], t[d], join(pre, right[d])[3],
                          pre[2]-Gd, post[1]+Gc, middle[0]-(Gd-Gc), left[2]-Gc))
        q.pop()
        left = join(left, leaf(g[c]))
    return right[0][3], rows


def worst(base, rows, gap=0, limit=None):
    """Largest requirement and one schedule attaining it. None permits any count."""
    if type(gap) is not int or gap<0 or (limit is not None and
           (type(limit) is not int or limit<0)):
        raise ValueError("nonnegative integer gap and count required")
    if not rows or limit == 0:
        return base, []
    top = max(range(len(rows)), key=lambda i:rows[i].alone)
    result = rows[top].alone, (top,None)
    if limit == 1:
        return result[0], [top]
    # A link in a path is (event index, previous link).
    history = [(row.leaving,(i,None)) for i,row in enumerate(rows)]
    for _ in range(1 if limit is None else min(limit, len(rows))-1):
        prev = history if limit is None else history.copy()
        best = None
        p = 0
        for j, event in enumerate(rows):
            while p<j and rows[p].end+gap <= event.start:
                if best is None or prev[p][0]>best[0]:
                    best = prev[p]
                p += 1
            if best is None:
                continue
            # The current event may close a critical segment or lie inside one.
            if best[0] + event.entering > result[0]:
                result = best[0] + event.entering, (j,best[1])
            if best[0] + event.extra > history[j][0]:
                history[j] = best[0]+event.extra, (j,best[1])
    cap, link = result
    indices = []
    while link is not None:
        i, link = link
        indices.append(i)
    return cap, indices[::-1]


def min_gap(base, rows, capacity, limit=None):
    """Smallest nonnegative whole-second rest guaranteeing all schedules."""
    if type(capacity) is not int or capacity < 0:
        raise ValueError("nonnegative integer storage required")
    if worst(base, rows, 0, limit)[0] <= capacity:
        return 0
    if not rows or limit == 0 or max(x.alone for x in rows)>capacity:
        return None
    lo, hi = 0, rows[-1].start - rows[0].start + 1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if worst(base,rows,mid,limit)[0] <= capacity:
            hi = mid
        else:
            lo = mid
    return hi


def read(folder, name, hold):
    t,dt,s = observations(folder,name,hold)
    e = [950_000_000*u for u in dt]
    return t,[d-b for d,b in zip(e,s)],e


def refine(t, g, e, length):
    """Split slots at exact ends. Preserve constant within-slot rates."""
    original=set(t)
    points=sorted(original | {a+length for a in t if a+length<=t[-1]})
    gg, ee = [], []
    j=0
    for a,b in zip(points,points[1:]):
        if a == t[j+1]:
            j+=1
        for arr, out in ((g,gg),(e,ee)):
            amount, rem = divmod((b-a)*arr[j],t[j+1]-t[j])
            if rem:
                raise ValueError('insufficient volume resolution')
            out.append(amount)
    return points,gg,ee


def instance(t,g,e,length,split=False):
    starts=set(t)
    if split:
        t,g,e=refine(t,g,e,length)
    base,rows=calendar(t,g,e,length)
    return t,g,e,base,[x for x in rows if x.start in starts]


def reset(rows, gap):
    """Can every event start at the original, unmodified level of depletion?"""
    p, high = 0, None
    for j,r in enumerate(rows):
        while p<j and rows[p].end+gap<=r.start:
            if high is None or rows[p].leaving>high:
                high=rows[p].leaving
            p+=1
        if high is not None and high>r.reference:
            return False
    return True


def reset_gap(rows):
    if not rows:
        return 0
    lo,hi = -1,rows[-1].start-rows[0].start+1
    while hi-lo>1:
        mid=(lo+hi)//2
        if reset(rows, mid):
            hi=mid
        else:
            lo=mid
    return hi

