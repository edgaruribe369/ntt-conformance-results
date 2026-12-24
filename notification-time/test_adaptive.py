# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite decision trees plus certificate verification."""
from adaptive import plan, last
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from functools import lru_cache
from collections import defaultdict
import json


def solve_tree(cases,coef):
    # Recursively choose a query, take the maximum over possible answers,
    # stop when exactly one index is still unobserved.
    @lru_cache(None)
    def rec(rows, left):
        if len(left)==1:
            vals=[coef[left[0]]*cases[k][left[0]] for k in rows]
            return max(vals)-min(vals)
        options=[]
        for j in left:
            parts=defaultdict(list)
            for k in rows:
                parts[cases[k][j]].append(k)
            rem=tuple(i for i in left if i!=j)
            options.append(max(rec(tuple(group),rem) for group in parts.values()))
        return min(options)
    answer=rec(tuple(range(len(cases))),tuple(range(len(coef))))
    return answer,rec.cache_info().currsize


def check(windows,coef):
    n=len(coef)
    bounds={F(t) for pair in windows for t in pair}
    fits=lambda x: all(l<=t<=r for (l,r),t in zip(windows,x))
    try:
        c,I,x=plan(windows,coef)
    except ValueError:
        assert not any(map(fits,combinations_with_replacement(sorted(bounds),n)))
        return None
    assert fits(x) and x==sorted(x)
    # Include the constructive dates in an otherwise independent game.
    grid=sorted(bounds|set(x)|{F(1,2),F(3,2)})
    cases=[z for z in combinations_with_replacement(grid,n) if fits(z)]
    v,count=solve_tree(cases,coef)
    assert v==c
    for j in range(n):
        t=[z[j] for z in cases if list(z[:j]+z[j+1:])==x[:j]+x[j+1:]]
        assert abs(coef[j])*(max(t)-min(t))>=c
    groups={tuple((j,a) for j,a in enumerate(z) if j not in I) for z in cases}
    for group in groups:
        width,omit=last(windows,coef,I,dict(group))
        assert omit in I and 0<=width<=c
    return count,len(groups)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    intervals=list(combinations_with_replacement(range(3),2))
    feasible=infeasible=states=queries=0
    for n in range(1,5):
        for w in product(intervals,repeat=n):
            for co in ([1]*n,[(-1)**i*(i+1) for i in range(n)],list(range(n))):
                out=check(w,co)
                if out is None:
                    infeasible+=1
                else:
                    feasible+=1
                    states+=out[0]
                    queries+=out[1]
    for n in range(1,65):
        c,I,x=plan([(0,1)]*n,[1]*n)
        assert c==F(1,(n+1)//2)
    print(json.dumps(dict(feasible=feasible,infeasible=infeasible,
                          decision_states=states,first_round_answers=queries,
                          equal_window_cases=64),indent=2))
