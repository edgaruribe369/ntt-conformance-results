# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent direct enumeration for arbitrary track configurations."""
from itertools import combinations
import random
import sys
import json


def literal(row, calendar, track):
    if track.discrete and not set(row).issubset(calendar):
        return False
    return (all(x < y for x,y in zip(row,row[1:]))
            and all(sum(u <= t < u+h for t in row) <= k
                    for k,h in track.rules for u in row))


def check(solver, n=500):
    rng = random.Random(136308)
    counts = subsets = excluded = positives = 0
    for test in range(n):
        stop = rng.randrange(3, 10)
        t = tuple(i for i in range(1,stop) if rng.random() < .68)
        t = (0,) + t + (stop,)
        tracks = []
        for i in range(rng.randint(1,5)):
            discrete = i == 0 or rng.random() < .55
            rules = [(rng.randint(1,4), rng.randint(0,7))
                     for _ in range(rng.randint(0,3))]
            if not discrete:
                rules.append((1,rng.randint(1,2)))
            tracks.append(solver.Track(discrete,tuple(rules)))
        size = min(len(t)+1,7)
        all_costs = solver.profile(t,size,tracks)
        for r in range(1,size+1):
            counts += 1
            domain = [tuple(row for row in combinations(
                        t if x.discrete else range(stop+1), r)
                     if literal(row, t, x)) for x in tracks]
            bad = set()
            for mask in range(1 << max(r-2,0)):
                marks = tuple(i for i in range(2,r) if (mask >> (i-2)) & 1)
                subsets += 1
                idx = sorted({1,r,*marks})
                common = set.intersection(*[
                    {tuple(v[i-1] for i in idx) for v in options}
                    for options in domain])
                schedules = solver.histories(t,r,tracks,marks)
                if not common:
                    bad.add(marks)
                    excluded += 1
                    if schedules is not None:
                        raise AssertionError((t,r,tracks,marks,'false positive'))
                elif (schedules is None or len(schedules) != len(tracks)
                      or any(len(v)!=r or not literal(v,t,x)
                             for x,v in zip(tracks,schedules))
                      or len({tuple(v[i-1] for i in idx) for v in schedules}) != 1):
                    raise AssertionError((t,r,tracks,marks,'feasible'))
            minimum = min(map(len,bad),default=None)
            out = solver.obstruction(t,r,tracks)
            if (all_costs[r-1]!=minimum
                or (bad and (out not in bad or len(out)!=minimum))
                or (not bad and out is not None)):
                raise AssertionError((t,r,tracks,minimum,out))
            positives += minimum is not None and minimum>0
        for limit in (0,1,2):
            expected = tuple(x if x is not None and x <= limit else None
                             for x in all_costs)
            if expected != solver.profile(t,size,tracks,limit):
                raise AssertionError('limit')
    return dict(scenarios=n,counts=counts,rank_sets=subsets,
                excluded_rank_sets=excluded,positive_minima=positives)


if __name__=='__main__':
    if len(sys.argv)>1:
        sys.path.insert(0,sys.argv[1])
    import solver
    print(json.dumps(check(solver),indent=2))
