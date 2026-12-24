"""Select a shortest subsequence of audited inventory readings."""
# SPDX-License-Identifier: MIT
from dataclasses import dataclass
from functools import lru_cache
from inventory import envelopes,scan


@dataclass(frozen=True)
class PlanLink:
    index: int
    count: int
    prior: "PlanLink | None" = None


def select(capacity, rise, fall, readings, limit, candidates=None):
    """Return kept grid indices or None. Both endpoints must be candidates."""
    n = len(readings)
    if n!=len(rise)+1 or len(rise)!=len(fall) or n<1 or limit<0:
        raise ValueError("invalid audit model or limit")
    envelopes(capacity,rise,fall,dict(enumerate(readings)))
    indices = tuple(range(n) if candidates is None else candidates)
    if (not indices or indices[0]!=0 or indices[-1]!=n-1
            or any(a>=b for a,b in zip(indices,indices[1:]))):
        raise ValueError("candidate list must be strictly increasing with both endpoints")

    @lru_cache(None)
    def segment(a,b):
        u,d = rise[a:b],fall[a:b]
        low,high = envelopes(capacity,u,d,{0:readings[a],b-a:readings[b]})
        return max(high),min(low),scan(low,high,d)[0]

    # A smaller maximum possible past peak and weakly fewer pins dominate.
    plans = {0:{readings[0]:PlanLink(0,1)}}
    for j in indices[1:]:
        new_plans = {}
        for i in indices:
            if i==j:
                break
            if not plans[i]:
                continue
            top,bottom,internal = segment(i,j)
            if internal>limit:
                continue
            for previous_peak,trace in plans[i].items():
                if previous_peak-bottom>limit:
                    continue
                peak = max(previous_peak,top)
                if peak not in new_plans or new_plans[peak].count>trace.count+1:
                    new_plans[peak] = PlanLink(j,trace.count+1,trace)
        plans[j] = {}
        best = n+1
        for peak,trace in sorted(new_plans.items()):
            if trace.count<best:
                plans[j][peak] = trace
                best = trace.count
    winner = min(plans[indices[-1]].values(),key=lambda plan:plan.count,default=None)
    if winner is None:
        return None
    reversed_indices = []
    while winner is not None:
        reversed_indices.append(winner.index)
        winner = winner.prior
    return tuple(reversed(reversed_indices))
