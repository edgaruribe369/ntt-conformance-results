# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact hindsight benchmark for perfect previews of bounded duration."""
from collections import deque
from itertools import product
from argparse import ArgumentParser
from pathlib import Path
from continuity import TRACES, data, plan, requirements
import json


def preview(jobs, ends, capacity, seconds):
    if len(jobs)!=len(ends) or seconds<0 or capacity<0 or any(a>=b for a,b in zip(ends,ends[1:])):
        raise ValueError('invalid horizon')
    if any(min(s,d,u)<0 or u>d for s,d,u in jobs):
        raise ValueError('invalid service counts')
    # At the end of interval i, the decision can use future intervals ending
    # through ends[i]+seconds. The present interval is always available.
    z = []
    current = 0
    for s,d,u in jobs:
        current += d-u-s
        z.append(current)
    q = deque()
    stop = 0
    inventory = capacity
    volume = 0
    for i,(s,d,u) in enumerate(jobs):
        while stop < len(jobs) and ends[stop]<=ends[i]+seconds:
            while q and z[q[-1]] <= z[stop]:
                q.pop()
            q.append(stop)
            stop += 1
        while q[0]<i:
            q.popleft()
        target = z[q[0]]-z[i]
        x = max(0,target-inventory-s+d)
        if x > u or target>capacity:
            return None
        inventory = min(capacity,inventory+s-d+x)
        volume += x
    return volume


def binary_minimum(jobs, ends, capacity):
    full = plan(jobs,capacity)
    if full is None:
        return None
    lo,hi = -1, ends[-1]-ends[0] if ends else 0
    while hi-lo>1:
        mid = (hi+lo)//2
        v=preview(jobs,ends,capacity,mid)
        if v is None:
            lo=mid
        elif v==full[0]:
            hi=mid
        else:
            raise ArithmeticError('nonminimum feasible volume')
    if preview(jobs,ends,capacity,hi)!=full[0] or (hi>0 and preview(jobs,ends,capacity,hi-1) is not None):
        raise ArithmeticError('preview boundary')
    return hi


def minimum(jobs, ends, capacity):
    """Earliest attainable maximizing future prefix. One pass each way."""
    if len(ends)!=len(jobs) or any(a>=b for a,b in zip(ends,ends[1:])):
        raise ValueError('invalid observation times')
    full = plan(jobs,capacity)
    if full is None:
        return None
    _, schedule = full
    largest = 0
    target = 0
    for i in range(len(jobs)-1,-1,-1):
        if target == 0:
            first = ends[i]
        if schedule[i] > 0:
            largest = max(largest,first-ends[i])
        s,d,u=jobs[i]
        target = max(0,target+d-u-s)
    return largest


def brute(jobs,ends,capacity,h):
    balance = capacity
    volume = 0
    for i,(s,d,u) in enumerate(jobs):
        best=val=0
        for j in range(i+1,len(jobs)):
            if ends[j]>ends[i]+h:
                break
            sj,dj,uj=jobs[j]
            val+=dj-uj-sj
            best=max(best,val)
        x=max(0,best-balance-s+d)
        if x>u or best>capacity:
            return None
        volume+=x
        balance=min(capacity,balance+s-d+x)
    return volume


def test():
    slots = [(s,d,u) for s in range(3) for d in range(3) for u in range(d+1)]
    cases=0
    for seq in product(slots,repeat=3):
        for cap in range(4):
            end=[1,4,6]
            vals=[brute(seq,end,cap,h) for h in range(6)]
            if any(preview(seq,end,cap,h)!=v for h,v in enumerate(vals)):
                raise ArithmeticError('deque mismatch')
            valid=[h for h,v in enumerate(vals) if v is not None]
            answer=minimum(seq,end,cap)
            if answer!=binary_minimum(seq,end,cap):
                raise ArithmeticError("two solvers disagree")
            if valid!= ([] if answer is None else list(range(answer,6))) or len(set(vals[i] for i in valid))>1:
                raise ArithmeticError('threshold mismatch')
            cases+=1
    return cases


def replay(name,rows):
    start=rows[0][0]
    times=[int((stamp-start).total_seconds()) for stamp,_ in rows]
    windows=[b-a for a,b in zip(times,times[1:])]
    out=[]
    for hold in ('left','right'):
        values=rows[:-1] if hold=='left' else rows[1:]
        for eligible in (1,5,10):
            jobs=[(rate*dt,95*10**7*dt,95*eligible*10**5*dt) for dt,(_,rate) in zip(windows,values)]
            all_primary=max(requirements([(s,d,0) for s,d,_ in jobs]))
            mandatory=max(requirements(jobs))
            for percent in (0,50,100):
                capacity=mandatory+(all_primary-mandatory)*percent//100
                elapsed=minimum(jobs,times[1:],capacity)
                if elapsed!=binary_minimum(jobs,times[1:],capacity):
                    raise ArithmeticError("field check")
                volume=plan(jobs,capacity)[0]
                out.append([name,hold,eligible,percent,capacity,elapsed,volume])
    return out


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    folder=p.parse_args().folder
    rows=[]
    for name in TRACES:
        rows+=replay(name,data(name,(folder/('data_'+name+'.txt')).read_bytes()))
    print(json.dumps(dict(test_cases=test(),source='https://doi.org/10.5281/zenodo.15873852',
          note='Normalized 0.95 modeled demand, volume and storage in billionths of one normalized rate-second',
          columns=['series','rate_hold','eligible_pct','position_pct','capacity','minimum_preview_s','alternative_volume'],
          rows=rows),indent=1))
