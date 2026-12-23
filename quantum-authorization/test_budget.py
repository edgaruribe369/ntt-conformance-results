# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent exhaustive and seeded partitions for exact-budget renewal.
Run with the directory containing renewal.py on PYTHONPATH.
"""
import itertools
import json
import random
from collections import Counter
from renewal import fixed_budget, greedy, priced


def instance(durations, gaps, breaks):
    at = 0
    result = [[]]
    for j, length in enumerate(durations):
        result[-1].append((at, at+length))
        if j < len(gaps):
            if breaks & (1 << j):
                result.append([])
            at += length+gaps[j]
    return result


def oracle(rows, grace):
    # Independent exhaustive lookup, including global request boundaries.
    flat = [entry for row in rows for entry in row]
    required = list(itertools.accumulate(len(row) for row in rows))
    optional = [k for k in range(1, len(flat)) if k not in required]
    answer = {}
    for k in range(len(optional)+1):
        for more in itertools.combinations(optional,k):
            ends = tuple(sorted(required+list(more)))
            spans = [(flat[first][0], flat[stop-1]) for first,stop in zip((0,)+ends,ends)]
            value = sum(max(0, end-start-grace) for start,(_,end) in spans)
            age = max(last-start for start,(last,_) in spans)
            answer[ends] = (value,age)
    return answer


def fail_if(test, details):
    if test:
        raise ArithmeticError(details)


def check(rows, L, age, stats, all_pairs):
    stats['instances'] += 1
    if len(rows)>1:
        stats['multi_request'] += 1
    if age is not None:
        stats['age_limited'] += 1
    records = oracle(rows,L)
    feasible = {cuts:v for cuts,(v,a) in records.items() if age is None or a<=age}
    best = {}
    for cuts,val in feasible.items():
        best[len(cuts)] = min(val,best.get(len(cuts),val))
    minimum, maximum = min(best), max(best)
    fail_if(len(best)!=maximum-minimum+1,'feasibility gap')
    fail_if(any(best[i-1]+best[i+1] < 2*best[i] or best[i+1]>best[i]
                for i in range(minimum+1,maximum)), 'nonconvex frontier')
    if all_pairs:
        for (u,x),(v,y) in itertools.combinations(feasible.items(),2):
            union = sorted(u+v)
            odd = tuple(union[::2])
            even = tuple(union[1::2])
            fail_if(odd not in feasible or even not in feasible or
                    feasible[odd]+feasible[even]>x+y,('alternation',u,v))
            stats['alternated_pairs']+=1
    for k in range(len(rows), maximum+1):
        if k not in best:
            try:
                fixed_budget(rows,L,k,age)
            except ValueError:
                stats['infeasible_k']+=1
                continue
            raise ArithmeticError(('infeasible k accepted', k))
        value, cuts, price, dual = fixed_budget(rows,L,k,age)
        fail_if(len(cuts)!=k or feasible.get(tuple(cuts))!=value or value!=best[k],
                ('budget',rows,L,k,age,value,cuts,best))
        fail_if(not isinstance(price,int) or price<0 or dual!=min(v+j*price for j,v in best.items())
                or dual!=value+k*price,('dual',rows,L,k,age))
        bracket = [j for j,v in best.items() if v+price*j==dual]
        for prefer, count in ((False,min(bracket)),(True,max(bracket))):
            cost, chosen = priced(rows,L,price,age,prefer)
            fail_if(cost!=dual or len(chosen)!=count or
                    feasible.get(tuple(chosen))!=cost-price*count,('tie',rows,L,k,age))
        stats['optimal_k']+=1
        if min(bracket)<k<max(bracket):
            stats['interior_brackets']+=1
    if age is not None:
        policy = tuple(greedy(rows,age))
        fail_if(policy not in feasible or len(policy)!=minimum, ('online count',rows,age))
        # Direct evaluation with the age-shifted grace. Sum only over group
        # ends, with no call to renewal.score or to its partition solver.
        flat = [x for row in rows for x in row]
        shifted = sum(max(0,flat[j-1][1]-flat[i][0]-age-L)
                      for i,j in zip((0,)+policy,policy))
        every = sum(max(0,b-a-L) for a,b in flat)
        fail_if(shifted>every,('shift',rows,L,age,shifted,every))
        stats['causal_bounds']+=1
        if shifted == every:
            stats['shift_equalities']+=1


def main():
    small = Counter()
    for n in range(1,5):
        for lengths in itertools.product((1,3),repeat=n):
            for gaps in itertools.product((1,2),repeat=n-1):
                for mask in range(1 << (n-1)):
                    rows = instance(lengths,gaps,mask)
                    for L in (0,1,3,6,20):
                        for A in (None,0,2,5,20):
                            check(rows,L,A,small,True)
    rng = random.Random(73291)
    extra = Counter()
    for _ in range(1000):
        n = rng.randint(1,10)
        lengths = [rng.randint(1,30) for _ in range(n)]
        gaps = [rng.randint(1,8) for _ in range(n-1)]
        mask = sum(1 << j for j in range(n-1) if rng.random()<0.22)
        check(instance(lengths,gaps,mask),rng.randint(0,100),
              rng.choice([None,rng.randrange(80),rng.randrange(150)]),extra,False)
    return dict(exhaustive=dict(small), seeded=dict(extra))


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
