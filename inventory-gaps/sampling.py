"""Minimax audit sampling before inventory values are known."""
# SPDX-License-Identifier: MIT
from dataclasses import dataclass


def ceil_div(x, y):
    return -(-x//y)


def single_gap_error(length, up, down):
    """Largest unseen bump against constant endpoints, in integer units."""
    if min(length,up,down)<0:
        raise ValueError("negative gap or cap")
    if up==0 or down==0:
        return 0
    lo,hi = 0,length*min(up,down)
    while lo<hi:
        peak = (lo+hi+1)//2
        if ceil_div(peak,up)+ceil_div(peak,down)<=length:
            lo = peak
        else:
            hi = peak-1
    return lo


def error_bound(ticks, capacity, up, down):
    if len(ticks)<2 or any(a>=b for a,b in zip(ticks,ticks[1:])):
        raise ValueError("include both endpoints and sort the distinct ticks")
    amounts = sorted((single_gap_error(b-a,up,down) for a,b in zip(ticks,ticks[1:])),
                     reverse=True)
    return min(capacity,sum(amounts[:2]))


@dataclass(frozen=True)
class Plan:
    ticks: tuple[int,...]
    proven_error: int


def smallest_plan(horizon, capacity, up, down, tolerance):
    """Choose the fewest observed ticks for a uniform drawdown error limit."""
    if horizon<1 or min(capacity,up,down,tolerance)<0:
        raise ValueError("invalid planning parameters")
    if tolerance>=capacity or up==0 or down==0:
        return Plan((0,horizon),error_bound((0,horizon),capacity,up,down))

    def max_gap(peak):
        return ceil_div(peak+1,up)+ceil_div(peak+1,down)-1

    best = None
    for small in range(tolerance//2+1):
        cap_big,cap_small = max_gap(tolerance-small),max_gap(small)
        count = 1+max(0,ceil_div(horizon-cap_big,cap_small))
        trial = (count,-cap_big,-cap_small)
        if best is None or trial<best:
            best = trial
    count,neg_big,neg_small = best
    sizes = []
    remaining = horizon
    for i in range(count):
        limit = -(neg_big if i==0 else neg_small)
        gap = min(limit,remaining-(count-i-1))
        sizes.append(gap)
        remaining -= gap
    assert remaining==0 and all(gap>0 for gap in sizes)
    ticks = [0]
    for gap in sizes:
        ticks.append(ticks[-1]+gap)
    return Plan(tuple(ticks),error_bound(ticks,capacity,up,down))


def worst_history(ticks, capacity, up, down):
    """Construct a history attaining error_bound for these report times."""
    gaps = sorted((single_gap_error(b-a,up,down),a,b) for a,b in zip(ticks,ticks[1:]))
    chosen = sorted(gaps[-2:],key=lambda row:row[1])
    high_range,a,b = chosen[0]
    low_range = chosen[1][0] if len(chosen)>1 else 0
    z_hi = min(high_range,capacity)
    z_lo = min(low_range,capacity-z_hi)
    seq = [z_lo]*(ticks[-1]-ticks[0]+1)

    def excursion(a,b,amount,first,second,sign):
        for i in range(a,b+1):
            seq[i-ticks[0]] += sign*min(amount,first*(i-a),second*(b-i))

    excursion(a,b,z_hi,up,down,1)
    if len(chosen)>1:
        _,c,d = chosen[1]
        excursion(c,d,z_lo,down,up,-1)
    return seq
