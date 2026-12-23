# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Deterministic bridge calculations and tests, Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations, product
import json
from recourse import (grid_bound, checked_plan, conservative_slots, merge_cost,
                      optimum, require)


def cuts_direct(M,d):
    """Enumerate subsets of cuts and literally count unhit pairs."""
    cols = tuple(range(M-d+1))
    good = [(i,j) for i in range(M) for j in range(M) if i-j<=d]
    best = M*M
    total = 0
    for n in range(len(cols)+1):
        for ts in combinations(cols,n):
            unhit = sum(not any(i-d < t <= j for t in ts) for i,j in good)
            best = min(best, n*d*M+unhit)
            total += 1
    return best,total


def budgets():
    rows=[]
    for z in ('0','1/100','1/20','1/10','1/4','1/2','3/4','1'):
        s=F(z)
        prob,n=optimum(s)
        # One obligatory moved bridge, two cohorts of 100 old starts each.
        row={'slack':str(s),'cut_count':n,'optimal_joint_retention':str(prob),
             'expected_changes_100_each':str(1+100*(1-prob))}
        if 0<s<1:
            grid=[]
            for M in (100,200,400):
                d=conservative_slots(M,s)
                r=checked_plan(M,d)
                lower,_=optimum(F(d,M))
                require(lower<=r<=prob,'continuous sandwich')
                grid.append(dict(M=M,d=d,retention=str(r),difference=str(prob-r)))
            row['continuous_lower_bounds']=grid
        rows.append(row)
    return rows


def merge_checks():
    # Every column has a free choice of donor color. Enumerate assignments
    # independently of the max-per-column formula. Labels stand for distinct
    # phases. Cross-chain equality of new phases is allowed.
    count=0
    for n,m in [(2,2),(2,3),(3,2),(3,3)]:
        for flat in product(range(3 if n*m<=6 else 2),repeat=n*m):
            rows=[flat[j*m:j*m+m] for j in range(n)]
            optimum_cost=min(sum(flat)-sum(rows[i][j] for j,i in enumerate(a))
                             for a in product(range(n),repeat=m))
            require(1+optimum_cost==merge_cost(rows,1),'split and merge')
            count+=1
    return count


def run():
    plans = comparisons = subsets = inputs = 0
    for M in range(1,51):
        for d in range(M+1):
            bound,ts=grid_bound(M,d)
            if M<=10:
                best,n=cuts_direct(M,d)
                require(bound==best,'literal cuts')
                comparisons+=1
                subsets+=n
            for heavy in ('left','right'):
                r=checked_plan(M,d,heavy)
                require(r*M*M==bound,'formula mismatch')
                plans+=1
                inputs+=M*M
    fractions = sorted({F(j,k) for k in range(1,101) for j in range(1,k+1)})
    for s in fractions:
        best,n=optimum(s)
        candidates=[(i*s+(1+s)**2/(2*(i+1))-s*s,i)
                    for i in range(1+int(1/s))]
        require((best,n)==min(candidates),'continuous count')
        require((1+s)/(n+1)>=s,'cut spacing')
    return {'scope':'constructed uniform windows and exact arithmetic only',
            'grid_plans':plans,'checked_slot_pairs':inputs,
            'literal_cut_instances':comparisons,'cut_subsets':subsets,
            'positive_rational_slacks':len(fractions),
            'merge_matrices':merge_checks(),'examples':budgets()}


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
