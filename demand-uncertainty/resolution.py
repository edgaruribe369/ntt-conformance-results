# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Scale sensitivity for conditional Cambridge served-withdrawal reconstruction."""
from math import lcm
import argparse
import json
from pathlib import Path
from study import grid, cumul, readings, endpoints
from cambridge import reconstruct
from meter import evaluate, worst, reserve_range


def aggregate(dt,receipts,served,period):
    edges=grid(dt,period)
    return tuple([sum(x[i:j]) for i,j in zip(edges,edges[1:])] for x in (dt,receipts,served))


def check(dt,supply,served,ends):
    spans=[sum(dt[i:j]) for i,j in zip(ends,ends[1:])]
    unit=10*lcm(*spans)
    mean=[]
    peak=[]
    bad=[]
    maximum=0
    for i,j,t in zip(ends,ends[1:],spans):
        D=sum(served[i:j])
        m=[(unit//t)*D*z for z in dt[i:j]]
        c=[(x*11)//10 for x in m]
        mean.extend(m)
        peak.extend(c)
        if D:
            maximum=max(maximum,max(z*unit/x for z,x in zip(served[i:j],m)))
        bad.append(sum(v*unit>y for v,y in zip(served[i:j],c)))
    scaled=[v*unit for v in supply]
    flat=evaluate(scaled,cumul(mean))
    real=evaluate(supply,cumul(served))
    hi=worst(scaled,peak,*readings(mean,ends))[0]
    integer=None
    if not sum(bad):
        integer=reserve_range(supply,[z//unit for z in peak],*readings(served,ends))
        if not integer['minimum']<=real<=integer['maximum'] or integer['maximum']*unit>hi:
            raise ArithmeticError('admissible replay violates bound')
        integer=[integer['minimum'],integer['maximum']]
    return dict(slots=len(dt),blocks=len(spans),invalid_blocks=sum(bool(x) for x in bad),
                invalid_slots=sum(bad),peak_multiple=round(maximum,8),served_replay=real,
                flat=round(flat/unit,8),upper_fluid=round(hi/unit,8),
                upper_over_flat=round(hi/flat,8),replay_over_flat=round(real*unit/flat,8),
                integer_if_admitted=integer)


def analyze(folder):
    dt,s,d,_=reconstruct(folder)
    base=grid(dt,64*60)
    baseline=[[sum(v[i:j]) for i,j in zip(base,base[1:])] for v in (dt,s,d)]
    fixed=[]
    for step in (1,5,10,15,30,60,120,240):
        t,y,z=aggregate(dt,s,d,step)
        edges=grid(t,64*60)
        totals=[[sum(v[i:j]) for i,j in zip(edges,edges[1:])] for v in (t,y,z)]
        if totals!=baseline:
            raise ArithmeticError('aligned boundary totals differ')
        fixed.append(dict(seconds=step,**check(t,y,z,edges)))
    same_count=[]
    for step in (5,10,30,60,120,150,160,180,300,600):
        t,y,z=aggregate(dt,s,d,step)
        same_count.append(dict(seconds=step,**check(t,y,z,endpoints(len(t),64))))
    return dict(fixed_3840_seconds=fixed,blocks_of_64_slots=same_count)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    print(json.dumps(analyze(p.parse_args().folder),indent=2))
