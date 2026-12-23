# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Brute force on short traces. Additional calendar DP on railway observations."""
from bisect import bisect_left
from itertools import product
from random import Random
import json, sys
from pathlib import Path
from repeat import calendar, worst, min_gap, reset_gap, read


def validate(t,g,e,h):
    base,rows=calendar(t,g,e,h)
    windows=[(c,bisect_left(t,t[c]+h)) for c in range(len(g)) if t[c]+h<=t[-1]]
    def simulate(plan):
        w=[0]
        for i,x in enumerate(g):
            w.append(max(0,w[-1]+x+(e[i] if any(c<=i<d for c,d in plan) else 0)))
        return w
    initial=simulate([])
    schedules=[]
    for bits in product((0,1),repeat=len(windows)):
        selected=[p for p,b in zip(windows,bits) if b]
        rest=min((t[y[0]]-t[x[1]] for x,y in zip(selected,selected[1:])),default=t[-1]-t[0]+1)
        if rest<0:
            continue
        w=simulate(selected)
        schedules.append((len(selected),rest,max(w),all(w[c]==initial[c] for c,d in selected)))
    if reset_gap(rows)!=max([s+1 for _,s,_,ok in schedules if not ok]+[0]):
        raise ArithmeticError("reset")
    # Every integer breakpoint and its successor, plus 0.
    gaps={0}|{s+offset for k,s,_,_ in schedules if k>=2 for offset in (0,1)}
    for count in (0,1,2,3,None):
        cases=[v for v in schedules if count is None or v[0]<=count]
        for gap in gaps:
            expected=max(m for k,s,m,ok in cases if s>=gap)
            cap,trace=worst(base,rows,gap,count)
            if cap!=expected or max(simulate([windows[i] for i in trace]))!=expected:
                raise ArithmeticError((t,g,e,h,count,gap,cap,expected))
            if count is not None and len(trace)>count:
                raise ArithmeticError(trace)
        B=max(m for k,s,m,ok in cases if k<=1)
        target=max([s+1 for k,s,m,ok in cases if m>B]+[0])
        if min_gap(base,rows,B,count)!=target:
            raise ArithmeticError("minimum rest")
    return len(schedules)


def oracle(t,g,e,h,gap,exact,limit):
    """Maximum depletion on a decision DAG. Process all rest slots explicitly."""
    n=len(g)
    peak=0
    old=[-1]*(n+1)
    old[0]=0
    for step in range(1 if limit is None else limit+1):
        nxt=[-1]*(n+1) if limit is not None else old
        for i in range(n):
            w=old[i]
            if w<0:
                continue
            # Wait one slot, or choose this handoff and fast-forward to the
            # next eligible start after the imposed rest.
            old[i+1]=max(old[i+1],0,w+g[i])
            peak=max(peak,old[i+1])
            if t[i]+h>t[-1] or step==limit:
                continue
            end=t[i]+h if exact else t[bisect_left(t,t[i]+h)]
            stop=min(n,bisect_left(t,end+gap))
            for j in range(i,stop):
                dt=t[j+1]-t[j]
                used=max(0,min(dt,end-t[j]))
                if used:
                    w=max(0,w+(g[j]+e[j])*used//dt)
                    peak=max(peak,w)
                w=max(0,w+g[j]*(dt-used)//dt)
                peak=max(peak,w)
            nxt[stop]=max(w,nxt[stop])
        old=nxt
    return peak


def field(folder):
    rows=json.loads(Path(__file__).with_name("results.json").read_text())['rows']
    total=0
    for r in rows:
        t,g,e=read(folder,r['name'],r['hold'])
        for case in r["three_hours"]:
            result=oracle(t,g,e,600,10800,r["exact"],case["limit"])
            if case["capacity"]!=result:
                raise ArithmeticError((r["name"],result))
            total+=1
    return total


def small():
    exhaustive=plans=0
    for n in range(5):
        for g,e,h in product(product((-1,0,1),repeat=n),product((0,2),repeat=n),(1,2)):
            plans+=validate(list(range(n+1)),g,e,h)
            exhaustive+=1
    rng=Random(102401)
    for _ in range(1300):
        n=rng.randrange(1,9)
        t=[0]
        for _ in range(n):
            t.append(t[-1]+rng.randrange(1,10))
        plans+=validate(t,[rng.randrange(-7,7) for _ in range(n)],
                        [rng.randrange(8) for _ in range(n)],rng.randrange(1,13))
    print(f"exhaustive {exhaustive}, seeded 1300, schedules {plans}")


if __name__=="__main__":
    small()
    if len(sys.argv)>1:
        print("direct field capacities",field(sys.argv[1]))

