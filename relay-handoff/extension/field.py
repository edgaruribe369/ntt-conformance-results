# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Replay and independently validate modeled schedules on measured rates."""
import json
import sys
from bisect import bisect_left
from itertools import product
from repeat import instance, read, worst, min_gap, reset_gap, reset


def forward(t,g,e,length,starts,exact,gap):
    """Independent simulation of a proposed schedule by raw observation index."""
    ends = [t[i]+length if exact else t[bisect_left(t,t[i]+length)] for i in starts]
    if any(a+gap > t[b] for a,b in zip(ends,starts[1:])):
        raise ArithmeticError("insufficient rest")
    by_start=dict(zip(starts,ends))
    w=peak=stop=0
    for i,x in enumerate(g):
        if i in by_start:
            stop=by_start[i]
        duration=t[i+1]-t[i]
        active=max(0,min(t[i+1],stop)-t[i])
        if active:
            w=max(0,w+(x+e[i])*active//duration)
            peak=max(peak,w)
        w=max(0,w+x*(duration-active)//duration)
        peak=max(peak,w)
    return peak


def run(folder,name,hold,exact):
    length=600
    src=read(folder,name,hold)
    t,g,e,base,rows=instance(*src,length,exact)
    raw={u:i for i,u in enumerate(src[0])}
    B=max(r.alone for r in rows)
    def evaluate(gap,count):
        need,indices=worst(base,rows,gap,count)
        starts=[raw[rows[i].start] for i in indices]
        check=forward(*src,length,starts,exact,gap)
        if check!=need or (count is not None and len(starts)>count):
            raise ArithmeticError((need,check,count))
        return dict(gap=gap,limit=count,capacity=need,starts=starts)
    thresholds=[]
    for k in (2,None):
        spacing=min_gap(base,rows,B,k)
        passed=evaluate(spacing,k)
        failed=evaluate(spacing-1,k)
        if passed["capacity"]!=B or failed["capacity"]<=B:
            raise ArithmeticError("integer inversion")
        thresholds.append(dict(minimum=spacing,limit=k,failure=failed))
    # Fixed capacity across both hold conventions and both timing conventions.
    fixed=(2100 if name=="COW" else 1100)*10**9
    fixed_gaps=[min_gap(base,rows,fixed,k) for k in (2,None)]
    rest=reset_gap(rows)
    if rest<thresholds[-1]["minimum"] or not reset(rows,rest) or reset(rows,rest-1):
        raise ArithmeticError("baseline recovery")
    return dict(name=name,hold=hold,exact=exact,events=len(rows),baseline=base,
                single=B,thresholds=thresholds,reset=rest,
                fixed=fixed,fixed_gaps=fixed_gaps,
                three_hours=[evaluate(10800,k) for k in (2,3,4,None)])


if __name__=="__main__":
    data=[run(sys.argv[1],*params) for params in
          product(("COW","T12"),("earlier","later"),(False,True))]
    print(json.dumps(dict(volume="1e-9 normalized rate-seconds",clock="seconds",
                     demand_rate=.95,duration=600,rows=data),
                     separators=(", ",": ")).replace('}, {','},\n{'))

