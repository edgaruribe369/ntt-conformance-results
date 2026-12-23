# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Validate with tiny complete issuance calendars and compare notice thresholds."""
from itertools import product,combinations_with_replacement
from capacity import feasible,need,possible,schedules,last_notice,report
from pathlib import Path
import json

def check(cond):
    if not cond:
        raise ValueError('comparison failed')

def small():
    n=0
    slots=list(product(range(2),repeat=3))
    worlds=list(product(slots,repeat=2))
    pairs=list(combinations_with_replacement(range(len(worlds)),2))
    for jobs in [(1,1),(1,2)]:
        for lag in [(0,0),(0,1),(1,0),(1,1)]:
            bound=[[need(jobs[i],lag[i],w[i]) for i in range(2)] for w in worlds]
            feasible_prefixes=[]
            orders=[q for q in product((-1,0,1),repeat=3)
                    if [q.count(i) for i in range(2)]==list(jobs)]
            for w in worlds:
                prefixes=[set() for _ in range(4)]
                for q in orders:
                    # Direct FIFO simulation of deployments, independent of the deadline formula.
                    ready=[0,0]
                    done=[0,0]
                    for t in range(3):
                        for i in range(2):
                            s=t-lag[i]
                            if s>=0 and q[s]==i:
                                ready[i]+=1
                            amount=min(ready[i],w[i][t])
                            ready[i]-=amount
                            done[i]+=amount
                    if tuple(done)==jobs:
                        for k in range(4):
                            prefixes[k].add(q[:k])
                feasible_prefixes.append(prefixes)
            for k in range(4):
                for a,b in pairs:
                    totals={(q.count(0),q.count(1)) for q in
                            feasible_prefixes[a][k]&feasible_prefixes[b][k]}
                    for y in product(range(jobs[0]+1),range(jobs[1]+1)):
                        result=feasible([1]*3,jobs,[bound[a],bound[b]],k,y)
                        check((y in totals)==result)
                        n+=1
    return n

def symmetric():
    count=0
    for m,H,lag,r in product(range(2,5),range(2,7),range(3),range(1,4)):
        for down in range(H-lag):
            for n in range(1,r*(H-lag)+2):
                worlds=schedules(m,n,H,lag,down,r)
                # possible() expresses a rate per minute. Here we only need per-slot units,
                # so instead use feasible() directly in integer units.
                for c in range(1,m*r+2):
                    valid=[]
                    for k in range(H+1):
                        y=[(min(k*c,m*n)+i)//m for i in range(m)]
                        if feasible([c]*H,[n]*m,worlds,k,y):
                            valid.append(k)
                    answer=last_notice(m,n,H,lag,down,r,c)
                    check(valid==([] if answer is None else list(range(answer+1))))
                    count+=1
    return count

if __name__=='__main__':
    d=json.loads(Path(__file__).with_name('results.json').read_text())
    check(d==report())
    for c,k in d['latest_feasible_notice'].items():
        check(last_notice(3,5000000,120,6,24,75000,int(c)*60)==k)
    print(json.dumps({'direct_cases':small(),'closed_form_cases':symmetric()},indent=2))
