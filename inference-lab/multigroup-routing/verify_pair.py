# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact checks of the two-slot controller and its optimality region.
Run python3 -B verify_pair.py | cmp - verify_pair-results.json.
"""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import prod,comb
from random import Random
from collections import defaultdict
from functools import lru_cache
import json
from pair import release, _row, expected

def check(b,msg):
    if not b:raise ArithmeticError(msg)

# Do not use the controller's coefficient formula. Reconstruct it recursively.
@lru_cache(None)
def target(k):
    if k<2:return F(1)
    return (8-4*target(k-1)-target(k-2))/4

BITS=((0,0),(1,0),(0,1),(1,1))

def enumerate_group(g,random,robust=False):
    # Probabilities are compared as polynomials in the Bernstein basis,
    # using the unnormalized coefficient at every combined total.
    # The target polynomial is raised in degree by adding dummy live bits.
    constraints=set()
    states=draws=coefficients=0
    for labels in product(range(g),repeat=2):
        raw=defaultdict(lambda:[0]*4)
        actual=defaultdict(lambda:[F(0)]*4)
        rhs=defaultdict(lambda:[0]*(2**g+1))
        for bank in product(range(3),repeat=g):
            refs=[(int(t>0),int(t>1)) for t in bank]
            weight=2**bank.count(1)
            singleton=sum(2**i for i,t in enumerate(bank) if t==1)
            for x,live in enumerate(BITS):
                states+=1
                z=list(bank)
                for l,d in zip(labels,live):z[l]+=d
                z=tuple(z)
                raw[z][x]+=weight
                row=_row(labels,live,bank,robust)
                check(sum(row)==1 and min(row)>=0,"row")
                for y,prob in enumerate(row):
                    check(not prob or (y&x)==y,"support")
                    actual[z][y]+=weight*prob
                if min(bank):
                    # Each live mask also occurs once as the dummy vector.
                    rhs[z][singleton]+=weight
                    if singleton==0:rhs[z][-1]+=weight
                sample=release(labels,live,refs,random,robust=robust)
                check(row[BITS.index(sample)]>0,"sample")
                draws+=1
        for z,inputs in raw.items():
            a=rhs[z]
            u=sum(t*target(s.bit_count()) for s,t in enumerate(a[:-1]))
            b=a[-1]
            if robust:u,b=sum(a[:-1])*F(8,9),b*F(8,9)
            check(actual[z]==[sum(inputs)-u,(u-b)/2,(u-b)/2,b],"polynomial law")
            coefficients+=4
            # Upper-set restrictions for the symmetrized target.
            union=tuple(a[:-1]+[0])
            both=tuple([0]*len(a[:-1])+[a[-1]])
            for row,cap in ((union,sum(inputs[1:])),(both,inputs[3]),
                            (tuple(a),2*min(inputs[1]+inputs[3],inputs[2]+inputs[3]))):
                if any(row):constraints.add((row,cap))
    return dict(groups=g,label_masks=g*g,states=states,draws=draws,
                coefficients=coefficients,constraints=len(constraints)),sorted(constraints)

def solve(p,rows):
    # Optimize independent variables c_S and the all-two probability t.
    # Exact rational checks take precedence over the floating-point solver.
    import numpy as np
    from scipy.optimize import linprog
    g=len(p); m=2**g
    coeff=[prod(2*x.numerator*(x.denominator-x.numerator) if s>>i&1
                else x.numerator**2 for i,x in enumerate(p)) for s in range(m)]
    coeff.append(coeff[0])
    denominator=prod(x.denominator**2 for x in p)
    # Include t <= c_empty. All other variables are nonnegative.
    tag=[-1]+[0]*(m-1)+[1]
    A=[r for r,b in rows]+[tuple(tag)]
    B=[b for r,b in rows]+[0]
    sol=linprog(-np.array(coeff,dtype=float),A_ub=A,b_ub=B,method="highs-ds")
    check(sol.success,"optimization")
    primal=[F(float(v)).limit_denominator(100000) for v in sol.x]
    dual=[F(-float(v)).limit_denominator(100000) for v in sol.ineqlin.marginals]
    check(min(primal)>=0 and min(dual)>=0,"signs")
    dot=lambda u,v:sum(a*b for a,b in zip(u,v) if a and b)
    check(all(dot(r,primal)<=b for r,b in zip(A,B)),"primal")
    check(all(dot(r,dual)>=b for r,b in zip(zip(*A),coeff)),"dual")
    check(dot(coeff,primal)==dot(B,dual),"gap")
    proposed=dot([target(i.bit_count()) for i in range(m)]+[1],coeff)/denominator
    optimal=dot(coeff,primal)/denominator
    check(proposed==expected(p) and 2*prod(p)<proposed<=optimal,"comparison")
    x=[(1-z)/z for z in p]
    if g==2:
        ideal=prod(z*(2-z) for z in p)+prod(p)**2
        check(optimal==ideal-prod(p)**2*min(2,*x,prod(x)),"two groups")
    if min(p)>=F(1,2) or p.count(F(1,2))>=2:check(optimal==proposed,"optimal")
    if min(p)<F(1,2)<max(p) and F(1,2) not in p:
        check(optimal>proposed,"mixed rates")
    if max(p)<F(1,2) and g%2==0:check(optimal>proposed,"even")
    return optimal==proposed

def main():
    rng=Random(20261222)
    stats=[]
    rates=(F(1,4),F(1,2),F(2,3),F(3,4))
    for g in range(2,6):
        r,rows=enumerate_group(g,rng)
        v,other=enumerate_group(g,rng,True)
        check(v==r and other==rows,"robust coverage")
        checks=[]
        for p in combinations_with_replacement(rates,g):
            checks.append(solve(p,rows))
        r.update(programs=len(checks),attained=sum(checks),improved_by_lp=checks.count(False))
        stats.append(r)
    for k in range(2,129):
        d=2**k*(1-target(k))
        check(0<=d<=2**k and
              9*d==2**k+(3*k-1)*(-1)**k,"closed form")
        check(target(k)>F(2,2**k),"strict improvement")
        check(expected([F(1,2)]*k)==F(8,9)*F(3,4)**k+F(1,4)**k,"midpoint")
    return dict(controllers_checked=["recurrence","constant eight ninths"],scope="Counts per controller. All ordered label patterns and every possible live mask and reference total. "
                "Each program optimizes a particular unordered rate vector under universal parity.",
                rate_grid=list(map(str,rates)),cases=stats,
                totals={k:sum(r[k] for r in stats) for k in stats[0] if k!='groups'},
                recurrence_through=128)

if __name__=="__main__":print(json.dumps(main(),indent=2))
