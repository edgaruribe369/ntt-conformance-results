# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact arithmetic checks of the interval minimax and its guard plateau."""
from fractions import Fraction as F
from math import ceil
import json

LO, HI, H = 446, 16384, 22
GUARD = F(7, 5)
LEFT = F(760, 543)
RIGHT = F(755, 539)


def check(claim):
    if not claim:
        raise ArithmeticError('invalid certificate')


def blocks(x, u):
    return (x + u - 1) // u


def ratio(x, u):
    return F((u+H)*blocks(x,u), x+H)


def peak(u):
    # On each step the first possible length maximizes the ratio.
    # The values at ku+1 are monotone in k, hence test both ends.
    first = blocks(LO,u)*u + 1
    last = ((HI-1)//u)*u + 1
    return max(ratio(x,u) for x in [LO,first,last] if LO <= x <= HI)


def certify_primal(alpha, guard):
    support = sorted(alpha)
    check(min(alpha.values()) > 0)
    v = 1/sum(a*F(1,u+H) for u,a in alpha.items())
    check(max(peak(u) for u in support) == guard)
    slope = sum(a*F(1,u) for u,a in alpha.items())
    check(slope < 1)
    cutoff = ceil((sum(alpha.values()) - H - slope)/(1-slope))
    candidates = {LO}
    for u in support:
        candidates.update(range(blocks(LO,u)*u+1, cutoff, u))
    tight = []
    # Use all lengths to cross-check the reduced search.
    for x in range(LO, HI+1):
        slack = x + H - sum(a*blocks(x,u) for u,a in alpha.items())
        check(slack >= 0)
        if slack == 0:
            tight.append(x)
    check(set(tight) <= candidates)
    return v, tight, dict(value=str(v),guard=str(guard),support=support,
                          cutoff=cutoff, reduced_checks=len(candidates),
                          tight_lengths=tight)


def main():
    costs = {u:peak(u) for u in range(1,HI+1)}
    pool = sorted(u for u,p in costs.items() if p <= GUARD)
    check(pool == [87,*range(100,110),*range(130,142)])
    check(min(p for p in costs.values() if p>GUARD)==RIGHT)
    check(min((v,u) for u,v in costs.items()) == (F(43,31),107))
    check(peak(107)==ratio(536,107))
    alpha = {100:49, 101:7, 130:19, **{k:4 for k in range(131,138)}}
    dual = {446:F(99,92720),701:F(1,122*123),708:F(2003,45618240)}
    dual.update({4*u+1:F(1,(u+22)*(u+23)) for u in range(130,138)})
    v,tight,first = certify_primal(alpha,LEFT)
    check(tight==sorted(dual) and min(dual.values())>0)
    check(sum(v*(x+H)*b for x,b in dual.items())==1)
    equality=[]
    for u in pool:
        weighted=(u+H)*sum(b*blocks(x,u) for x,b in dual.items())
        check(weighted>=1)
        if weighted==1:
            equality.append(u)
    check(equality==sorted([*alpha,138]))
    # Full column rank of the tight system certifies uniqueness.
    rows=[[F(blocks(x,u)) for u in equality] for x in tight]
    for i in range(len(equality)):
        pivot=next(k for k in range(i,len(rows)) if rows[k][i])
        rows[i],rows[pivot]=rows[pivot],rows[i]
        rows[i]=[z/rows[i][i] for z in rows[i]]
        for k in range(i+1,len(rows)):
            rows[k]=[a-rows[k][i]*b for a,b in zip(rows[k],rows[i])]
    alt = {100:42,129:29,138:F(7,2),**{k:4 for k in range(130,138)}}
    w,_,other = certify_primal(alt,RIGHT)
    check(w<v and peak(129)==ratio(517,129))
    return dict(object_sizes=HI-LO+1,candidate_units=pool,
                best_fixed_unit=107,best_fixed_factor='43/31',
                optimum=first,tight_columns=equality,
                strict_improvement_witness=other)


if __name__ == '__main__':
    print(json.dumps(main(), indent=2))
