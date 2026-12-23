# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive check of all count-only fibers, ranks, checkpoint subsets and widths."""
from itertools import product
from parity import bounds, plan


def verify():
    ranks = plans = cuts = 0
    width = {}
    for n in range(1,10):
        words = list(product((0,1),repeat=n))
        for c in range(n+1):
            fiber = [w for w in words if sum(w)==c]
            largest = 0
            for j in range(n+1):
                answers = {sum(w[:j]) for w in fiber}
                low,high = bounds(n,c,j)
                if answers!=set(range(low,high+1)):
                    raise ArithmeticError('identity')
                ranks += 1
                largest=max(largest,max(answers)-min(answers))
            width[n,c] = largest
        for word in words:
            costs = {}
            for split in product((0,1),repeat=n-1):
                ends=[0]+[j+1 for j,v in enumerate(split) if v]+[n]
                loss=max(width[b-a,sum(word[a:b])] for a,b in zip(ends,ends[1:]))
                costs[loss]=min(costs.get(loss,n),len(ends)-1)
                cuts += 1
            for q in range(n//2+1):
                path=plan(list(enumerate(word)),q)
                if len(path)!=min(k for loss,k in costs.items() if loss<=q):
                    raise ArithmeticError('checkpoint optimum')
                if max(width[b-a,sum(word[a:b])] for a,b in path)>q:
                    raise ArithmeticError('checkpoint validity')
                plans += 1
    return dict(rank_checks=ranks, checkpoint_problems=plans, partitions=cuts)


if __name__=='__main__':
    print(verify())
