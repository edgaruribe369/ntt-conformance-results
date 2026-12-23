# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Small instance checks against explicit enumeration of demands and orders."""
from itertools import product, permutations
from demand_bounds import demand_summary, combine


def explicit(x):
    n = len(x)
    return (sum(x), max(sum(x[:i]) for i in range(n+1)),
            max(sum(x[i:]) for i in range(n+1)),
            max(sum(x[i:j]) for i in range(n+1) for j in range(i,n+1)))


def oracle(supply, total, cap, coarse):
    for demand in product(range(cap+1),repeat=len(supply)):
        if sum(demand) != total:
            continue
        for sequence in (set(permutations(supply)) if coarse else [supply]):
            yield tuple(x-y for x,y in zip(demand,sequence))


def exhaustive():
    cases = 0
    pairs = []
    for n in range(5):
        for supply in product((0,1,3),repeat=n):
            for cap in range(4):
                for total in range(n*cap+1):
                    for coarse in (False,True):
                        ans = demand_summary(supply,total,cap,coarse)
                        seqs = list(oracle(supply,total,cap,coarse))
                        expected = tuple(map(max,zip(*(explicit(x) for x in seqs))))
                        if expected != ans:
                            raise ValueError((supply,total,cap,coarse,expected,ans))
                        cases+=1
                        if n==2 and cap==2:
                            pairs.append((seqs,ans))
    for (xs,a),(ys,b) in product(pairs,repeat=2):
        expected = tuple(map(max,zip(*(explicit(x+y) for x in xs for y in ys))))
        if expected != combine(a,b):
            raise ValueError((xs,ys,expected,a,b))
    print({'one_block':cases,'two_blocks':len(pairs)**2})


if __name__=='__main__':
    exhaustive()
