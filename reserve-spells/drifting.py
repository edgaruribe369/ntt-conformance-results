"""Exact archive selection against a movable blackout and b lost records."""
# SPDX-License-Identifier: MIT
from archive_plan import pareto


def check(v,H,W,b):
    if W<=0 or min(H,b)<0:
        raise ValueError("invalid width, horizon or budget")
    last = None
    for point in v:
        l,r,t = point
        if not 0<=l<=r<=H or (last and any(x>y for x,y in zip(last,point))):
            raise ValueError("invalid supports")
        last = point


def worst(intervals,H,W,b):
    v = tuple(intervals)
    check(v,H,W,b)
    prof = (0,)*(min(b,len(v))+1)
    best = start = 0
    for i,(l,r,t) in enumerate(v):
        best = max(best,l-prof[-1])
        while start<i and v[start][2]<=t-W:
            start += 1
        prof = tuple(min(v[start-1-j][1] if start>j else 0,
                         prof[j-1] if j else r) for j in range(len(prof)))
    return max(best,H-prof[-1])


def solve(intervals,H,D,W,b,*,stats=None,required=()):
    v = tuple(intervals)
    check(v,H,W,b)
    if D<0:
        raise ValueError("negative duration")
    required=frozenset(required)
    if any(i<0 or i>=len(v) for i in required):
        raise ValueError("required index out of range")
    w = min(b,len(v))+1
    states = {():{(0,)*(2*w):(0,None)}}
    peak = 1
    for i,(l,r,t) in enumerate(v):
        nxt = {}
        for recent,profiles in states.items():
            k = 0
            while k<len(recent) and v[recent[k]][2]<=t-W:
                k += 1
            retired = tuple(v[h][1] for h in reversed(recent[:k]))
            buf = recent[k:]
            for profile,(cost,chain) in profiles.items():
                if l-profile[-1]>D:
                    continue
                old = (retired+profile[:w])[:w]
                gaps = profile[w:]
                added = (old[0],)+tuple(min(x,y) for x,y in zip(old[1:],gaps))
                for idx,q,inc in ((buf,old+gaps,0),(buf+(i,),old+added,1)):
                    if not inc and i in required:
                        continue
                    dest = nxt.setdefault(idx,{})
                    if q not in dest or cost+inc<dest[q][0]:
                        dest[q] = cost+inc, ((i,chain) if inc else chain)
        if not nxt:
            return None
        states = {idx:pareto(d) for idx,d in nxt.items()}
        peak = max(peak,sum(map(len,states.values())))
    if stats is not None:
        stats["peak"] = peak
    options = [item for profiles in states.values() for p,item in profiles.items()
               if H-p[-1]<=D]
    if not options:
        return None
    _,node=min(options,key=lambda pair:pair[0])
    chosen = []
    while node:
        index,node = node
        chosen.append(index)
    return tuple(reversed(chosen))
