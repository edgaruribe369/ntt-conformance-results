# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact eventual header savings for compacting fixed stationary capacities."""
from math import gcd
import json
from frames import solve,divup,attainable
from game import datasets

def limit(p):
    b=p['b']
    s,c,h=p['unit'],p['limit'],p['overhead']
    k=set(p['exponents'])
    lo=min(k)
    denoms={0}
    for _ in range(b):
        denoms={y+x for y in denoms for x in k}
    if any(x%b for x in denoms):raise ValueError('residue')
    d=gcd(*(x//b for x in denoms))
    if divup(s*d,c)!=d*divup(s,c):raise ArithmeticError('not optimal')
    width=lo//d
    upper=lo
    while True:
        points=attainable(k,b,upper)
        run=1
        saved=0
        for a,z in zip(points,points[1:]):
            gap=z-a
            saved+=h*(gap*divup(s,c)-divup(gap*s,c))
            if gap%d:raise ArithmeticError('unit count')
            run=run+1 if gap==d else 1
            if run>=width:
                start=z-(width-1)*d if width>1 else 0
                return dict(gcd=d,minimum=lo,conductor_in_units=start,
                            max_bytes_saved_per_stream=saved)
        upper*=2

if __name__=='__main__':
    print(json.dumps({name:{str(b):limit(solve(a,b)) for b in (1,2,4,8)}
                      for name,a in datasets()},indent=2))
