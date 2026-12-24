#!/usr/bin/env python3
"""Check singleton-calendar certificates for order-aware stage pruning."""
# SPDX-License-Identifier: MIT
from itertools import product
from random import Random
from verification import Window, exhaustive


def fits(sizes, windows):
    return exhaustive(sizes,windows,0,0)[0]==len(sizes)


def certificate(a,b,count_limited):
    n=len(a)
    first=[Window(size,1 if count_limited else n,0,n,size) for size in b]
    return fits(a,first)


def sample_test():
    rng=Random(2006418)
    count=0
    for _ in range(3000):
        a=tuple(rng.randint(1,5) for _ in range(rng.randint(1,6)))
        b=tuple(rng.randint(1,5) for _ in range(rng.randint(1,6)))
        for count_limited in (False,True):
            if not certificate(a,b,count_limited):
                continue
            # Every nondecreasing assignment in this tiny domain defines a
            # successful calendar for B through consecutive block cuts.
            for assign in product(range(3),repeat=len(b)):
                if any(i>j for i,j in zip(assign,assign[1:])):
                    continue
                blocks=[[s for s,t in zip(b,assign) if t==j] for j in range(3)]
                windows=[Window(sum(group),len(group) if count_limited else len(a),
                                0,len(a),max(group,default=0)) for group in blocks]
                assert fits(a,windows)
                count+=1
    print(f'{count:,} calendars constructed from a successful singleton witness')
    assert not certificate((17876,36060),(5754,17662,36060),False)
    assert not certificate((5754,17662,36060),(17876,36060),False)


if __name__=='__main__':
    sample_test()
