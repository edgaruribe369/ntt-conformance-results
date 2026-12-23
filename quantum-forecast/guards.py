# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Upper corners of nonnegative target boxes. All computations are offline."""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path
import json
from frontier import capacity,run
from replay import read,SOURCE,verify


def largest_free_increment(jobs,B,r,positive_only):
    """None means the upper corner never raises independent volume."""
    base=run(jobs,B,r)
    if base is None:
        raise ValueError("infeasible baseline")
    base=sum(base)
    def free(m):
        targets=[v+m if v or not positive_only else 0 for v in r]
        return sum(run(jobs,B,targets))==base
    lo=0
    hi=B
    if free(hi):
        return None
    while hi-lo>1:
        mid=(lo+hi)//2
        if free(mid):
            lo=mid
        else:
            hi=mid
    return lo


def test():
    jobs=[(s,d,u) for s in range(2) for d in range(3) for u in range(d+1)]
    # A target above the physical store must never trigger assignment
    # merely to fill space beyond capacity.
    for B in [0,1]:
        verify(run([(5,1,1)],B,[6])==[0])
        verify(largest_free_increment([(5,1,1)],B,[0],False) is None)
    cases=0
    for n in range(4):
        for stream in product(jobs,repeat=n):
            B0,q=capacity(stream)
            r=q[1:]
            for B in range(B0,4):
                base=sum(run(stream,B,r))
                for positive in (False,True):
                    free=largest_free_increment(stream,B,r,positive)
                    for m in range(B+2):
                        ranges=[range(v,v+m+1) if v or not positive else (0,) for v in r]
                        outcomes=[sum(run(stream,B,t)) for t in product(*ranges)]
                        if min(outcomes)!=base or (max(outcomes)==base)!=(free is None or free>=m):
                            raise ArithmeticError("target box disagreement")
                        cases+=1
    return cases


def analyze(folder):
    rows=[]
    for label in SOURCE:
        t,y=read(folder,label)
        dt=[b-a for a,b in zip(t,t[1:])]
        for hold,rate in [("earlier",y[:-1]),("later",y[1:])]:
            def stream(p):
                return [(a*b,950_000_000*b,p*9_500_000*b) for a,b in zip(rate,dt)]
            B=(capacity(stream(0))[0]+capacity(stream(1))[0])//2
            for p in (1,5,10):
                jobs=stream(p)
                r=capacity(jobs)[1][1:]
                base=sum(run(jobs,B,r))
                upper=sum(run(jobs,B,[v+10**9 for v in r]))
                zeros=sum(run(jobs,B,[v+10**9 if v else 0 for v in r]))
                verify(upper>=zeros>=base)
                caps=[largest_free_increment(jobs,B,r,mode) for mode in (False,True)]
                rows.append([label,hold,p,B,base,upper-base,zeros-base,*caps])
    return dict(tests=test(),source="https://doi.org/10.5281/zenodo.15873852",
                units="1e-9 normalized rate-seconds, null for unbounded free increase",
                columns=["trace","hold","eligible_pct","B","optimal_volume",
                         "extra_if_add_one_normalized_second_to_all",
                         "extra_if_add_one_normalized_second_to_positive",
                         "largest_free_increase_all","largest_free_increase_positive"],
                rows=rows)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    print(json.dumps(analyze(p.parse_args().folder),indent=1))
