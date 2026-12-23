# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact storage and lifetime minima with pooled first-expiring service."""
from itertools import accumulate,product
from random import Random
import argparse,json
from rates import observations, DOI


def minima(stamps,supply,demand,age=0):
    """Birth zero at stamps[0]-age. Other batches arrive before same-time service."""
    n=len(supply)
    if (len(stamps)!=n+1 or len(demand)!=n
        or any(type(v) is not int or v<0 for v in [*supply,*demand,age])
        or any(type(v) is not int for v in stamps)
        or any(x>=y for x,y in zip(stamps,stamps[1:]))):
        raise ValueError("integer data, nonnegative quantities, increasing clocks")
    R=[0]*(n+1)
    for i in reversed(range(n)):
        R[i]=max(0,R[i+1]+demand[i]-supply[i])
    S=list(accumulate(supply,initial=0))
    k=0
    limits=(0,0,0)
    opening=recent=0
    for i in range(n):
        if not R[i]:
            continue
        boundary=S[i]-R[i]
        if boundary<0:
            wait=stamps[i+1]-stamps[0]+age
            opening=max(opening,wait)
            j=0
        else:
            while k<i and S[k]<=boundary:
                k+=1
            wait=stamps[i+1]-stamps[k]
            recent=max(recent,wait)
            j=k
        limits=max(limits,(wait,i+1,j))
    return dict(capacity=max(R),lifetime=limits[0],critical_service=limits[1],
                oldest_required_birth=limits[2],opening_constraint=opening,
                later_constraint=recent)


def simulate(stamps,supply,demand,age,B,lifetime):
    """Deque of oldest-first batches. Count units of discarded stock by cause."""
    from collections import deque
    items=deque([(stamps[0]-age,B)]) if B else deque()
    level=B
    expired=spill=0
    for t,s,d in zip(stamps[1:],supply,demand):
        while items and t-items[0][0]>lifetime:
            units=items.popleft()[1]
            expired+=units
            level-=units
        if s:
            items.append((t,s))
            level+=s
        if level<d:
            return None
        overflow=max(0,level-d-B)
        spill+=overflow
        take=d+overflow
        level-=take
        while take:
            birth,units=items.popleft()
            if units>take:
                items.appendleft((birth,units-take))
            take-=min(units,take)
    return expired,spill,level


def reachable(stamps,supply,demand,age,B,lifetime):
    """Independent state search over every retained submultiset, including empty."""
    from itertools import combinations
    states={(stamps[0]-age,)*B}
    for t,s,d in zip(stamps[1:],supply,demand):
        new=set()
        for row in states:
            eligible=tuple(v for v in row if t-v<=lifetime)+(t,)*s
            for k in range(1+min(B,len(eligible)-d)):
                new.update(combinations(eligible,k))
        states=new
    return bool(states)


def test():
    counts=[0,0]
    def check(t,s,d,a,b,h,j):
        r=minima(t,s,d,a)
        expected=reachable(t,s,d,a,b,h)
        if (b>=r["capacity"] and h>=r["lifetime"])!=expected or (
            simulate(t,s,d,a,b,h) is not None)!=expected:
            raise ArithmeticError((t,s,d,a,b,h,r))
        counts[j]+=1
    for n in range(4):
        t=[0,1,3,4][:n+1]
        for s,d in product(product(range(3),repeat=n),repeat=2):
            for a,b,h in product([0,2],range(4),range(7)):
                check(t,s,d,a,b,h,0)
    rand=Random(4536)
    for _ in range(3000):
        n=rand.randrange(1,8)
        t=list(accumulate([rand.randrange(1,6) for i in range(n)],initial=0))
        check(t,[rand.randrange(4) for i in range(n)],[rand.randrange(4) for i in range(n)],
              rand.randrange(5),rand.randrange(5),rand.randrange(24),1)
    return counts


def replay(folder):
    out=[]
    for label,hold in product(("COW","T12"),("earlier","later")):
        t,gaps,s=observations(folder,label,hold)
        for pct in (90,95,99,100):
            d=[pct*10**7*v for v in gaps]
            for age in (0,3600):
                r=minima(t,s,d,age)
                b,h=r["capacity"],r["lifetime"]
                x=simulate(t,s,d,age,b,h)
                if x is None or (b>0 and simulate(t,s,d,age,b-1,h+10**7) is not None) or (
                      h>0 and simulate(t,s,d,age,b*2+1,h-1) is not None):
                    raise ArithmeticError("minimum boundary")
                if b+sum(s)-sum(d)!=sum(x):
                    raise ArithmeticError("accounting")
                out.append(dict(series=label,hold=hold,load_pct=pct,initial_age=age,
                                **r,expired=x[0],overflow=x[1],final=x[2]))
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",nargs="?")
    folder=p.parse_args().folder
    report=dict(test_counts_exhaustive_seeded=test())
    if folder:
        report.update(source=DOI,units="1e-9 normalized rate-seconds and integer seconds",
                      scenarios=replay(folder))
    print(json.dumps(report,indent=1))
