# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Cross-check volume and preview with explicit state simulation."""
from random import Random
from continuity import plan
from lookahead import minimum, brute


def full_oracle(jobs,capacity):
    costs = {capacity:0}
    for s,d,u in jobs:
        nxt={}
        for inventory,price in costs.items():
            for x in range(u+1):
                end=min(capacity,inventory+s-d+x)
                if end>=0 and (end not in nxt or price+x<nxt[end]):
                    nxt[end]=price+x
        costs=nxt
    return min(costs.values(),default=None)


def check():
    rng=Random(38233)
    count=feasible=0
    for _ in range(3000):
        times=[]
        jobs=[]
        for j in range(rng.randint(1,18)):
            d=rng.randrange(12)
            jobs.append((rng.randrange(12),d,rng.randrange(d+1)))
            times.append((times[-1] if times else 0)+rng.randrange(1,7))
        cap=rng.randrange(15)
        result=plan(jobs,cap)
        expected=full_oracle(jobs,cap)
        if expected!=(None if result is None else result[0]):
            raise ArithmeticError("DP mismatch")
        look=minimum(jobs,times,cap)
        if (expected is None)!=(look is None):
            raise ArithmeticError("feasibility mismatch")
        feasible+=int(expected is not None)
        for h in range(times[-1]-times[0]+1):
            observed=brute(jobs,times,cap,h)
            if observed!=(expected if look is not None and h>=look else None):
                raise ArithmeticError("horizon mismatch")
            count+=1
    print(dict(instances=3000,feasible=feasible,horizon_checks=count))


if __name__=='__main__':
    check()
