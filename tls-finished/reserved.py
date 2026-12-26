"""Guaranteed TLS return-flight completion with three FIFO reservations."""
# SPDX-License-Identifier: MIT
from collections import deque
from dataclasses import dataclass
from itertools import islice


@dataclass(frozen=True)
class Bound:
    lag: int
    scale: int
    start: int
    first_pivot: int
    second_pivot: int
    end: int
    declines: tuple


class Pipeline:
    def __init__(self, release, hello, server, finished, offers, extra, transit=0):
        fields = tuple(map(tuple,(release,hello,server,finished,offers)))
        self.release,self.hello,self.server,self.finished,self.offers = fields
        self.extra,self.transit = extra,transit
        if not self.release or any(len(x)!=len(self.release) for x in fields):
            raise ValueError("supply equal nonempty sequences")
        if min(extra,transit)<0 or any(a>b for a,b in zip(self.release,self.release[1:])):
            raise ValueError("invalid penalty, transit or release times")
        if any(x<=0 for seq in fields[1:4] for x in seq):
            raise ValueError("flight sizes must be positive")

    def worst(self, first, second, last, budget, witness=False, *, down_only=False):
        if min(first,second,last)<=0 or budget<0:
            raise ValueError("invalid rate or decline budget")
        scale = first*second*last
        unit_first,unit_second,unit_last = 8000*second*last,8000*first*last,8000*first*second
        if down_only:
            unit_first = unit_last = 0
        penalty = self.extra*unit_second
        up = server_prefix = offer_prefix = split = 0
        first_start = 0
        path_candidates, open_pivots = [], deque()
        saturated = None
        third_prefix = 0
        third_anchor = None
        result = None
        rows = zip(self.release,self.hello,self.server,self.finished,self.offers,strict=True)
        for j,(r,h,s,f,offer) in enumerate(rows):
            tick = r*scale
            if j==0 or tick>=up:
                up = tick
                first_start = j
            up += h*unit_first
            intercept = up-server_prefix
            path_candidates.append((offer_prefix,intercept,first_start))
            score = intercept-penalty*offer_prefix
            while open_pivots and open_pivots[-1][0]<=score:
                open_pivots.pop()
            open_pivots.append((score,j))
            offer_prefix += bool(offer)
            server_prefix += s*unit_second

            while split<=j and path_candidates[split][0]<=offer_prefix-budget:
                entry = (path_candidates[split][1],split)
                if saturated is None or entry[0]>saturated[0]:
                    saturated = entry
                split += 1
            while open_pivots and open_pivots[0][1]<split:
                open_pivots.popleft()
            options = []
            if saturated is not None:
                options.append((saturated[0]+penalty*budget,saturated[1]))
            if open_pivots:
                options.append((open_pivots[0][0]+penalty*offer_prefix,open_pivots[0][1]))
            value,pivot = max(options)
            server_departure = value+server_prefix
            new_anchor = server_departure-third_prefix
            if third_anchor is None or new_anchor>third_anchor[0]:
                third_anchor = new_anchor,path_candidates[pivot][2],pivot,j
            third_prefix += f*unit_last
            delay = third_anchor[0]+third_prefix+self.transit*scale-tick
            if result is None or delay>result[0]:
                result = delay,*third_anchor[1:],j
        lag,i,p,q,j = result
        declines = tuple(islice((k for k in range(p,q+1) if self.offers[k]),min(budget,q-p+1))) if witness else ()
        return Bound(lag,scale,i,p,q,j,declines)


def best_uplink(pipeline, total_up, down, budget):
    """At fixed physical uplink total, allocate integer rates to first and final."""
    if total_up<2:
        raise ValueError("two uplink reservations need positive rates")
    lo,hi = 1,total_up-1
    values = {}

    def lag(first):
        if first not in values:
            values[first] = pipeline.worst(first,down,total_up-first,budget)
        return values[first]
    while lo<hi:
        mid = (lo+hi)//2
        a,b = lag(mid),lag(mid+1)
        if a.lag*b.scale<=b.lag*a.scale:
            hi = mid
        else:
            lo = mid+1
    return lo,total_up-lo,lag(lo)


def minimum_uplink(pipeline, down, budget, deadline):
    """Least total uplink for an externally fixed downstream reservation."""
    if down<=0 or deadline<=pipeline.transit:
        raise ValueError("invalid downlink or deadline")
    # Removing both uplink phases gives an exact lower bound and its slack.
    lower = pipeline.worst(1,down,1,budget,down_only=True)
    slack = deadline*lower.scale-lower.lag
    if slack<=0:
        return None
    # Every path adds at most the serial time of all first/final bytes.
    # Equal reservations at this rate therefore fit within the strict slack.
    high = 1+8000*sum(pipeline.hello+pipeline.finished)*lower.scale//slack

    def fit(total):
        _,_,w = best_uplink(pipeline,total,down,budget)
        return w.lag<=deadline*w.scale
    upper = 2*high
    hi = 2
    while not fit(hi):
        if hi>=upper:
            raise AssertionError("upper bound must be feasible")
        hi = min(2*hi,upper)
    lo = 1
    while hi-lo>1:
        mid = (lo+hi)//2
        if fit(mid):
            hi = mid
        else:
            lo = mid
    a,c,_ = best_uplink(pipeline,hi,down,budget)
    return a,c,pipeline.worst(a,down,c,budget,witness=True)
