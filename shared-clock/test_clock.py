# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive direct search for all paths and per-event jitter support."""
from itertools import product
from random import Random
from clock import extremes,realize


def brute(gs,A,d):
    all_values=[]
    for path in product(range(-A,A+1),repeat=len(gs)):
        if any(abs(x-y)>d for x,y in zip(path,path[1:])):
            continue
        lo=hi=0
        for c,events in zip(path,gs):
            for x,w,j,u in events:
                vals=[u*int(-w<=x+e-c<=w) for e in range(-j,j+1)]
                lo+=min(vals)
                hi+=max(vals)
        all_values.extend([lo,hi])
    bounds=extremes(gs,A,d)
    if [z[0] for z in bounds]!=[min(all_values),max(all_values)]:
        raise ArithmeticError((gs,A,d))
    for high,(val,path) in enumerate(bounds):
        if (realize(gs,path,high)!=val or any(abs(x)>A for x in path)
            or any(abs(x-y)>d for x,y in zip(path,path[1:]))):
            raise ArithmeticError("bad witness")


if __name__=='__main__':
    catalog=[[],[(-1,0,0,1)],[(1,0,0,1)],[(0,0,1,2)],[(0,1,1,1),(2,1,0,3)]]
    n=0
    for m in range(5):
        for gs in product(catalog,repeat=m):
            for d in (0,1,2):
                brute(gs,1,d)
                n+=1
    r=Random(11208)
    for _ in range(750):
        gs=[[(r.randint(-6,6),r.randrange(6),r.randrange(4),r.randrange(7))
             for _ in range(r.randrange(5))] for _ in range(r.randrange(5))]
        brute(gs,r.randrange(4),r.randrange(8))
    print(n,"exhaustive and 750 seeded cases passed")
