"""Joint integer rate sizing by generation of necessary path inequalities."""
# SPDX-License-Identifier: MIT
from fractions import Fraction
from math import isqrt


def coefficients(pipe, budget, deadline, path):
    i,p,q,j = path
    if not 0 <= i <= p <= q <= j < len(pipe.release):
        raise ValueError("invalid path")
    extra = pipe.extra * min(budget, sum(map(bool,pipe.offers[p:q+1])))
    return (8000 * sum(pipe.hello[i:p+1]),
            8000 * (sum(pipe.server[p:q+1]) + extra),
            8000 * sum(pipe.finished[q:j+1]),
            deadline + pipe.release[j] - pipe.release[i] - pipe.transit)


def candidate(total, rows):
    """Find an integer triple of the given sum satisfying the known rows."""
    # Every term must be strictly below the available slack.
    start, down, tail = (1 + max((row[k] // row[3] for row in rows), default=0)
                         for k in range(3))
    for u in range(start, total-down-tail+1):
        r = total-u
        lo,hi = down,r-tail
        for a,b,c,s in rows:
            h = u*s-a
            m = h*r + u*(b-c)
            disc = m*m - 4*h*u*b*r
            if disc < 0:
                break
            t = isqrt(disc)
            lo = max(lo, (m-t+2*h-1)//(2*h))
            hi = min(hi, (m+t)//(2*h))
            if lo > hi:
                break
        else:
            d = (lo+hi)//2
            return [u,d,r-d]
    return None


def reduce_paths(total, rows, cuts):
    """Delete redundant paths at an infeasible total (fixed-total integer Helly)."""
    rows, cuts = list(rows), list(cuts)
    if total < 3:
        return []
    for j in reversed(range(len(rows))):
        if candidate(total, rows[:j]+rows[j+1:]) is None:
            del rows[j]
            del cuts[j]
    assert len(cuts)<=4
    return cuts


def minimum_total(pipeline, budget, deadline):
    """Return exact minimum sum, feasible rates and paths ruling out one less."""
    if deadline <= pipeline.transit or budget < 0:
        raise ValueError("need positive service slack and nonnegative budget")
    rate = 1
    while True:
        w = pipeline.worst(rate,rate,rate,budget)
        if w.lag <= deadline*w.scale:
            break
        rate *= 2
    upper = 3*rate
    lower = 2
    cuts,rows = [],[]
    while True:
        lo,hi = lower,upper
        while hi-lo>1:
            mid = (lo+hi)//2
            if candidate(mid,rows) is None:
                lo = mid
            else:
                hi = mid
        rates = candidate(hi,rows)
        w = pipeline.worst(*rates,budget)
        if w.lag <= deadline*w.scale:
            return dict(total=hi,rates=rates,worst_us=str(Fraction(w.lag,w.scale)),
                        cuts=cuts,short=reduce_paths(hi-1,rows,cuts))
        path = [w.start,w.first_pivot,w.second_pivot,w.end]
        assert path not in cuts
        cuts.append(path)
        rows.append(coefficients(pipeline,budget,deadline,path))
        lower = lo


if __name__ == "__main__":
    import json
    import sys
    from hashlib import sha256
    from pathlib import Path
    from study import pipeline, read_clock, ZIP_SHA, CLOCKS
    archive = Path(sys.argv[1])
    if sha256(archive.read_bytes()).hexdigest() != ZIP_SHA:
        raise ValueError("unexpected data archive")
    output = []
    for name in CLOCKS:
        times = read_clock(archive,name)
        for trust in ("direct","chain"):
            for policy,k in (("offer",0),("offer",1),("offer",2),("full",0)):
                pipe = pipeline(times,trust,policy=="full")
                solution = minimum_total(pipe,k,50000)
                output.append(dict(clock=name,trust=trust,policy=policy,budget=k,
                                   deadline_us=50000,**solution))
    print(json.dumps(output,indent=2))
