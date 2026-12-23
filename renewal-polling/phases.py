# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact integration over the phase of a regular wake calendar. Local input only."""
from fractions import Fraction as F
from functools import lru_cache
import json
from math import ceil
from pathlib import Path

def schedule(w, a, h, u, stationary):
    """Seconds relative to the window. Ideal continuous comparison with no ties."""
    assert 0 < a < w and h >= 12960 and 0 <= u < h
    b = F(max(0, min(8640,25919-h)),8640)
    x = 1/(1+b) if stationary else F(1)
    y = 1-x
    t = u
    mean = late = fallback = polls = norm = F(0)
    while x+y:
        polls += x
        z = min(F(1),F(t,w))
        other = y if t>a else F(0)
        p = x*z + other
        mean += t*p
        late += p * (t>=w)
        fallback += other
        norm += p
        left = x*(1-z)
        x,y = (1-b)*left + (y-other), b*left
        t += h
        assert t <= w+2*h
    assert norm == 1
    return mean/3600,late,fallback,polls

@lru_cache(None)
def quadrature(n):
    """Integrate the n-point Lagrange interpolant on [0,1] at interior midpoints."""
    nodes = [F(2*i+1,2*n) for i in range(n)]
    weights = []
    for x in nodes:
        p = [F(1)]
        for y in nodes:
            if x==y:
                continue
            p = [(v-y*u)/(x-y) for u,v in zip(p+[0],[0]+p)]
        weights.append(sum(v/(i+1) for i,v in enumerate(p)))
    for i in range(n):
        assert sum(c*x**i for x,c in zip(nodes,weights))==F(1,i+1)
    return list(zip(nodes,weights))

def average(w,a,h,extra=0):
    cuts = sorted({0,h,a%h,w%h})
    deg = ceil(F(w,h))+2
    total = [F(0)]*4
    for l,r in zip(cuts,cuts[1:]):
        for x,c in quadrature(deg+1+extra):
            q = schedule(w,a,h,l+x*(r-l),True)
            total = [s+c*F(r-l,h)*v for s,v in zip(total,q)]
    if w<=h:
        b = F(max(0,min(8640,25919-h)),8640)
        assert total[1]==1-(F(w,2)+b*(w-a))/(h*(1+b))
    return total

def main():
    runs=json.loads(Path('issuer/issuer.json').read_text())['windows']
    ref={r['lifetime_hours']:r for r in json.loads(Path('cross/cross.json').read_text())['runs']}
    out=[]
    for row in runs:
        L = 3600*row['hours']
        w = row['end']-row['start']
        a = L-1-F(L-1,2 if L<864000 else 3)-row['start']
        if row['lag']==0:
            check=schedule(w,a,21600,0,False)
            eq=ref[row['hours']]
            assert check[0]==F(eq['mean_hour']) and check[2]==F(eq['fallback_probability'])
        for hours in (4,6,8,12):
            h=hours*3600
            v=average(w,a,h)
            assert v==average(w,a,h,3)
            out.append(dict(lifetime_hours=row['hours'], lag_seconds=row['lag'],
                            every_hours=hours, width_seconds=w, fallback_at=str(a),
                            mean_hours=str(v[0]), at_or_after_end=str(v[1]),
                            via_default=str(v[2]), expected_polls=str(v[3])))
    print(json.dumps(dict(assumptions="uniform wake phase, stationary prior retry state, continuous targets",
                          aligned_cross_checks=4,cases=out),indent=2))

if __name__=='__main__':
    main()
