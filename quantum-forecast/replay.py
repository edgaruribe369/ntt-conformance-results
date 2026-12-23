# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run on normalized rate series, with explicitly modeled demand and eligibility."""
import argparse
import json
from datetime import datetime
from decimal import Decimal
from pathlib import Path
from hashlib import sha256
from frontier import capacity,frontier,horizon_for,one_sided_capacity,preview,run,thresholds


SOURCE={
    "COW":"88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac",
    "T12":"d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8"
}


def read(folder,label):
    raw=(folder/("data_"+label+".txt")).read_bytes()
    if sha256(raw).hexdigest()!=SOURCE[label]:
        raise ValueError("expected unmodified Zenodo deposit")
    t=[]
    y=[]
    for row in raw.decode("ascii").splitlines():
        stamp,number=row.split()
        when=datetime.fromisoformat(stamp)
        if not t:
            origin=when
        gap=(when-origin).total_seconds()
        rate=Decimal(number)*10**9
        if rate!=int(rate) or rate<0 or gap!=int(gap) or (t and gap<=t[-1]):
            raise ValueError("invalid data")
        t.append(int(gap))
        y.append(int(rate))
    return t,y


def verify(test):
    if not test:
        raise ArithmeticError("replay check")


def round_up(x,q):
    return ((x+q-1)//q)*q


def study(jobs,ends,B):
    B0,r,cuts,delay=thresholds(jobs,ends)
    curve=frontier(B0,cuts,delay)
    h=horizon_for(B,B0,cuts,delay)
    zero=capacity(jobs,[0]*len(jobs))[0]
    verify(zero==curve[0][1])
    verify(B>=B0)
    # Independently calculate the necessary capacity before and after each
    # breakpoint by backward viability, with the exact truncated targets.
    tests={0,60,300,900,1800,3600,7200}
    for d,_ in curve:
        tests.add(d)
        if d:
            tests.add(d-1)
    for w in sorted(tests):
        local=preview(jobs,ends,w)
        k=capacity(jobs,local)[0]
        verify(k==next(b for H,b in reversed(curve) if H<=w))
        verify(k==one_sided_capacity(B0,cuts,r,local))
    full=run(jobs,B,r)
    verify([x>0 for x in full]==[B<k for k in cuts])
    verify(full==run(jobs,B,preview(jobs,ends,h)))
    if h:
        verify(run(jobs,B,preview(jobs,ends,h-1)) is None)
    sensitive=[i for i,x in enumerate(full) if x and r[i]]
    if sensitive:
        i=sensitive[0]
        reduced=r[:]
        reduced[i]-=1
        verify(run(jobs,B,reduced) is None)
    totals=[]
    for q in [10**6,10**7,10**8,10**9]:
        lower=[v//q*q for v in r]
        upper=[round_up(v,q) for v in r]
        need=capacity(jobs,lower)[0]
        verify(need==one_sided_capacity(B0,cuts,r,lower))
        schedule=run(jobs,B,upper)
        verify(schedule is not None and sum(schedule)>=sum(full))
        totals.append([q,need,sum(schedule),sum(a!=b for a,b in zip(schedule,full))])
    return dict(B0=B0,zero_preview=zero,fixed_B=B,preview_seconds=h,
                independently_served=sum(full),positive_slots=sum(x>0 for x in full),
                sensitive_slots=len(sensitive),first_sensitive_slot_1based=sensitive[0]+1 if sensitive else None,
                rounding=totals,curve=curve,checked_durations=len(tests))


def run_study(folder):
    series=[]
    for label in SOURCE:
        t,y=read(folder,label)
        dt=[b-a for a,b in zip(t,t[1:])]
        for hold,rate in [("earlier",y[:-1]),("later",y[1:])]:
            def jobs(p):
                return [(a*b,950_000_000*b,p*9_500_000*b) for a,b in zip(rate,dt)]
            B=(capacity(jobs(0))[0]+capacity(jobs(1))[0])//2
            for p in (1,5,10):
                row=study(jobs(p),t[1:],B)
                series.append(dict(trace=label,hold=hold,eligible_pct=p,**row))
    return dict(source="https://doi.org/10.5281/zenodo.15873852",unit="1e-9 normalized rate-seconds",
                conditions="modeled demand rate .95, uniform eligible fraction, initially full, no expiration",
                curve_columns=["minimum_duration_s","minimum_capacity"],
                rounding_columns=["quantum","floor_required_capacity","ceiling_volume","ceiling_changed_slots"],
                results=series)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input_folder",type=Path)
    print(json.dumps(run_study(p.parse_args().input_folder),indent=1))
