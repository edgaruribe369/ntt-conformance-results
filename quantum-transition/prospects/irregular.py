# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Timing sensitivity with unequal sampling intervals and block demand totals."""
from collections import deque
from itertools import product
from pathlib import Path
import argparse
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from field import inputs, timed
from demand_bounds import combine


def variable(supply, caps, demand):
    """Exact (net, maximum prefix, maximum suffix, maximum segment) over demands."""
    if (len(supply)!=len(caps) or any(type(v)!=int or v<0 for v in (*supply,*caps,demand))
            or demand>sum(caps)):
        raise ValueError('infeasible block')
    S = [0]
    C = [0]
    for y,c in zip(supply,caps):
        S.append(S[-1]+y)
        C.append(C[-1]+c)
    whole = C[-1]
    left = right = best = i = 0
    q = deque([0])
    for j in range(1,len(S)):
        left = max(left,min(demand,C[j])-S[j])
        right = max(right,min(demand,whole-C[j-1])-S[-1]+S[j-1])
        # Saturated interval starts are 0..i-1. Latest has minimum supply.
        while i<j and C[j]-C[i]>demand:
            i+=1
        if i:
            best = max(best,demand-S[j]+S[i-1])
        while q and q[0]<i:
            q.popleft()
        a = C[j]-S[j]
        if q:
            best = max(best,a-C[q[0]]+S[q[0]])
        while q and C[q[-1]]-S[q[-1]]>=a:
            q.pop()
        q.append(j)
    return demand-S[-1],left,right,best


def verify():
    # Independent enumeration, including zero ceilings and exactly saturated intervals.
    count = 0
    for n in range(5):
        for caps in product((0,1,2),repeat=n):
            for supply in product((0,2),repeat=n):
                outputs = {}
                for demand in product(*(range(c+1) for c in caps)):
                    x = [a-b for a,b in zip(demand,supply)]
                    y = (sum(x),max(sum(x[:i]) for i in range(n+1)),
                         max(sum(x[i:]) for i in range(n+1)),
                         max(sum(x[i:j]) for i in range(n+1) for j in range(i,n+1)))
                    total = sum(demand)
                    outputs[total] = tuple(map(max,zip(outputs.get(total,y),y)))
                for total,expected in outputs.items():
                    if variable(supply,caps,total)!=expected:
                        raise ArithmeticError('unequal-cap disagreement')
                    count+=1
    return count


def pilot(data):
    rows = []
    for protocol in ('COW','T12'):
        dt, rates = timed(data['data_'+protocol+'.txt'])
        for hold,values in [('left',rates[:-1]),('right',rates[1:])]:
            for load in (95,99,100):
                for width in (8,64,256):
                    required = []
                    for peak in (100,105,110):
                        total = (0,0,0,0)
                        for i in range(0,len(dt),width):
                            span = dt[i:i+width]
                            y = [s*r for s,r in zip(span,values[i:i+width])]
                            caps = [s*load*peak*10**5 for s in span]
                            nominal = sum(span)*load*10**7
                            total = combine(total,variable(y,caps,nominal))
                        required.append(total[3])
                    if sorted(required)!=required:
                        raise ArithmeticError('capacity monotonicity')
                    rows.append([protocol,hold,load,width,*required])
    return dict(units='1e-9 normalized rate seconds',small_cases=verify(),
                columns=['series','hold','load_pct','width','fixed','peak105','peak110'],rows=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    print(json.dumps(pilot(inputs(p.parse_args().folder)),indent=1))
