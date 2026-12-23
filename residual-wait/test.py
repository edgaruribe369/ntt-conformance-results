# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Direct multiset enumeration without packing or greedy order assumptions."""
from itertools import combinations_with_replacement
from probes import identify


def run():
    cases = schedules = 0
    for t in range(1,9):
        for w in range(1,t+2):
            for b in (1,2,3):
                for m in range(1+min(5,b*((t-1)//(2*w-1)+1))):
                    pts = [p for p in combinations_with_replacement(range(t),m)
                           if all(sum(a<=x<a+w for x in p)<=b for a in range(t))]
                    schedules += len(pts)
                    for mask in range(1<<t):
                        bad = [(j,j+1) for j in range(t) if mask>>j&1]
                        low,high = identify(t,bad,m,w,b)
                        counts = {sum((mask>>j)&1 for j in p) for p in pts}
                        if counts!=set(range(low,high+1)):
                            raise ArithmeticError((t,w,b,m,mask,counts))
                        cases += 1
    return dict(exhaustive=cases,feasible_multisets_before_marking=schedules)


if __name__=='__main__':
    print(run())
