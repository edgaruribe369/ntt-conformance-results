# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Stress the two-round theorem on finite chains with arbitrary tabulated scores.

This checks a discrete analogue only. The proof for continuous functions is
analytic. No table or grid approximation enters the continuous theorem.
"""
from itertools import combinations_with_replacement as ordered
from collections import defaultdict
from functools import lru_cache
import random
import json


def check(intervals, f, grid):
    n = len(f)
    x = [z for z in ordered(grid,n) if all(a<=t<=b for (a,b),t in zip(intervals,z))]
    total = [sum(row[t] for row,t in zip(f,z)) for z in x]
    q = tuple(range(n))
    ids = tuple(range(len(x)))
    def groups(rows, queries):
        bags = defaultdict(list)
        for k in rows:
            bags[tuple(x[k][j] for j in queries)].append(k)
        return list(map(tuple,bags.values()))

    @lru_cache(None)
    def game(rows,left):
        if len(left)==1:
            vals = [total[k] for k in rows]
            return max(vals)-min(vals)
        return min(max(game(g,tuple(j for j in left if j!=i))
                       for g in groups(rows,[i])) for i in left)

    value = game(ids,q)
    widths = [[0]*n for k in ids]
    for i in q:
        for g in groups(ids,set(q)-{i}):
            for k in g:
                widths[k][i] = game(g,(i,))
    assert value == max(map(min,widths))

    # Over an integer-valued score table value+1 cannot be attained.
    lower = [min(z[i] for z in x) for i in q]
    upper = [max(z[i] for z in x) for i in q]
    b, prev = [], []
    for i in q:
        a,j = max([(lower[i],-1)]+[(b[k],k) for k in range(i-1)])
        prev.append(j)
        for t in range(a,upper[i]+1):
            vals=f[i][a:t+1]
            if max(vals)-min(vals)>value:
                b.append(t)
                break
        else:
            break
    assert len(b)<n
    keep = []
    i = len(b)
    while i>=0:
        keep.append(i)
        i=prev[i]
    assert all(a-b>=2 for a,b in zip(keep,keep[1:]))
    bags=groups(ids,set(q)-set(keep))
    for g in bags:
        assert all(len({widths[k][i] for k in g})==1 for i in keep)
    assert value==max(min(widths[g[0]][i] for i in keep) for g in bags)
    return game.cache_info().currsize


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    rng = random.Random(729825)
    grid = range(5)
    states=0
    N=2000
    for _ in range(N):
        n=rng.randrange(1,8)
        x=sorted(rng.choices(grid,k=n))
        windows=[(rng.randint(0,t),rng.randint(t,4)) for t in x]
        f=[rng.choices(range(-8,9),k=5) for _ in x]
        states+=check(windows,f,grid)
    print(json.dumps(dict(cases=N,decision_states=states,seed=729825),indent=2))
