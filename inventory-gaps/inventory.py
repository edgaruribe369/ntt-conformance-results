"""Sharp inventory drawdown intervals under directional per-slot limits."""
# SPDX-License-Identifier: MIT
from dataclasses import dataclass
from itertools import accumulate, chain


@dataclass(frozen=True)
class Bounds:
    least: int
    greatest: int
    peak_tick: int
    trough_tick: int
    peak: int
    trough: int


def envelopes(capacity, rise, fall, observations):
    """Return the simultaneous pointwise minima and maxima."""
    n = len(rise)+1
    if (capacity<0 or len(fall)!=n-1 or any(x<0 for x in chain(rise,fall))
            or any(not (0<=i<n and 0<=x<=capacity) for i,x in observations.items())):
        raise ValueError("invalid grid, bounds or observation")
    low, high = [0]*n, [capacity]*n
    for i,value in observations.items():
        low[i] = high[i] = value
    for i,(up,down) in enumerate(zip(rise,fall,strict=True),1):
        low[i] = max(low[i],low[i-1]-down)
        high[i] = min(high[i],high[i-1]+up)
    for i in range(n-2,-1,-1):
        low[i] = max(low[i],low[i+1]-rise[i])
        high[i] = min(high[i],high[i+1]+fall[i])
    if any(a>b for a,b in zip(low,high,strict=True)):
        raise ValueError("infeasible observations")
    return low, high


def visible_drop(values):
    most = best = 0
    for x in values:
        most = max(most,x)
        best = max(best,most-x)
    return best


def scan(low, high, fall):
    """Largest peak-to-later-trough difference from compatible envelope paths."""
    cumulative = list(accumulate(fall,initial=0))
    split = 0
    leader = None
    best = 0
    endpoints = (0,0)
    for j,(d,l) in enumerate(zip(cumulative,low,strict=True)):
        while split<=j and high[split]+cumulative[split]<=l+d:
            if leader is None or high[split]>high[leader]:
                leader = split
            split += 1
        if leader is not None and high[leader]-l>best:
            best,endpoints = high[leader]-l,(leader,j)
        if split<=j and d-cumulative[split]>best:
            best,endpoints = d-cumulative[split],(split,j)
    i,j = endpoints
    return best,i,j,high[i],high[i]-best


def bounds(capacity, rise, fall, observations):
    low,high = envelopes(capacity,rise,fall,observations)
    least = visible_drop(observations[i] for i in range(len(low)) if i in observations)
    return Bounds(least,*scan(low,high,fall))


def trajectory(capacity, rise, fall, observations, maximum=True):
    """Construct an integer history attaining either endpoint."""
    pins = dict(observations)
    if maximum:
        target = bounds(capacity,rise,fall,pins)
        pins[target.peak_tick] = target.peak
        pins[target.trough_tick] = target.trough
    else:
        envelopes(capacity,rise,fall,pins)
    if not pins:
        return [0]*(len(rise)+1)
    ticks = [i for i in range(len(rise)+1) if i in pins]
    result = [pins[ticks[0]]]*(ticks[0]+1)
    for a,b in zip(ticks,ticks[1:]):
        target = pins[b]
        for i in range(a,b):
            current = result[-1]
            if current<target:
                result.append(min(target,current+rise[i]))
            else:
                result.append(max(target,current-fall[i]))
        assert result[-1]==target
    result.extend([pins[ticks[-1]]]*(len(rise)+1-len(result)))
    return result
