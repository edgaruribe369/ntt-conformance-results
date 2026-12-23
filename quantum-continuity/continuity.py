# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline service planning for fixed, policy-eligible classes. Counts only."""
from argparse import ArgumentParser
from decimal import Decimal
from datetime import datetime
from hashlib import sha256
from itertools import product
from pathlib import Path
import json

TRACES = {
    "COW": "88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac",
    "T12": "d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8",
}


def requirements(jobs):
    """Each slot has (usable primary supply, demand, independently eligible amount)."""
    r = [0] * (len(jobs) + 1)
    for i in range(len(jobs) - 1, -1, -1):
        s, d, u = jobs[i]
        if any(type(x) is not int or x < 0 for x in (s,d,u)) or u > d:
            raise ValueError("nonnegative integers with u <= d required")
        r[i] = max(0, r[i+1] + d - u - s)
    return r


def plan(jobs, capacity):
    """Return minimum alternative volume and a witness schedule, or None."""
    if type(capacity) is not int or capacity < 0:
        raise ValueError("nonnegative integer capacity required")
    r = requirements(jobs)
    if max(r) > capacity:
        return None
    balance = capacity
    witness = []
    for (s,d,u), target in zip(jobs, r[1:]):
        x = max(0, target - balance - s + d)
        balance = min(capacity, balance+s-d+x)
        if x > u or balance < target:
            raise ArithmeticError("infeasible witness")
        witness.append(x)
    return sum(witness), witness


def greedy(jobs, capacity, unrestricted=False):
    balance = capacity
    total = 0
    for s, d, u in jobs:
        x = max(0, d-balance-s)
        if not unrestricted and x > u:
            return None
        total += x
        balance = min(capacity, balance+s-d+x)
    return total


def exhaustive():
    slots = [(s,d,u) for s in range(3) for d in range(3) for u in range(d+1)]
    tested = feasible = immediate_failed = 0
    for n in range(4):
        for seq in product(slots, repeat=n):
            for B in range(4):
                best = None
                for choice in product(*(range(u+1) for _,_,u in seq)):
                    inv = B
                    for (s,d,_),x in zip(seq,choice):
                        inv = min(B,inv+s-d+x)
                        if inv < 0:
                            break
                    else:
                        best = sum(choice) if best is None else min(best,sum(choice))
                result = plan(seq,B)
                cost = None if result is None else result[0]
                if cost != best or (cost is not None and cost != greedy(seq,B,True)):
                    raise ArithmeticError("exhaustive check failed")
                tested += 1
                if cost is not None:
                    feasible += 1
                    immediate_failed += greedy(seq,B) is None
    return dict(cases=tested,feasible=feasible,immediate_failed=immediate_failed)


def data(name, raw):
    if sha256(raw).hexdigest() != TRACES[name]:
        raise ValueError("provide the original file")
    rows = []
    for line in raw.decode('ascii').splitlines():
        stamp, number = line.split()
        value = Decimal(number)*10**9
        if value < 0 or value != int(value):
            raise ValueError("expected normalized nonnegative rate")
        rows.append((datetime.fromisoformat(stamp),int(value)))
    return rows


def replay(name,rows):
    dt = [int((b[0]-a[0]).total_seconds()) for a,b in zip(rows,rows[1:])]
    records = []
    for hold in ("left","right"):
        vals = rows[:-1] if hold=="left" else rows[1:]
        for load in (95,99,100):
            for eligible in (1,5,10):
                # One illustrative policy. Eligibility cannot be accumulated or borrowed.
                flex = [int(x % 3600 < 1800) for x in [int((a[0]-rows[0][0]).total_seconds()) for a in rows[:-1]]]
                for pattern in ("constant","alternating"):
                    jobs = [(r*t,load*10**7*t,load*eligible*10**5*t*(open_ if pattern=="alternating" else 1))
                            for t,(_,r),open_ in zip(dt,vals,flex)]
                    full = max(requirements([(s,d,0) for s,d,_ in jobs]))
                    floor = max(requirements(jobs))
                    mid = (full + floor)//2
                    cost, witness = plan(jobs,mid)
                    if cost!=greedy(jobs,mid,True) or (floor and plan(jobs,floor-1) is not None):
                        raise ArithmeticError("field consistency failure")
                    records.append([name,hold,load,eligible,pattern,full,floor,mid,cost,
                                    greedy(jobs,mid) is None,sum(x>0 for x in witness),sum(d for _,d,_ in jobs)])
    return records


def run(folder):
    results = []
    for name in TRACES:
        results += replay(name,data(name,(folder/('data_'+name+'.txt')).read_bytes()))
    return dict(source='https://doi.org/10.5281/zenodo.15873852',unit='1e-9 normalized rate-seconds',
                tests=exhaustive(),columns=['link','hold','load_pct','eligible_pct','pattern','capacity_all_primary',
                    'capacity_mandatory','mid_capacity','alternative_volume','immediate_failed','positive_slots',
                    'total_demand'],scenarios=results)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path,help='folder containing data_COW.txt and data_T12.txt')
    print(json.dumps(run(p.parse_args().folder),indent=1))
