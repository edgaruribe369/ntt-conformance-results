# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact saddle-point certificates for Section 5, including dominated actions."""
from fractions import Fraction as F
import json

def pay(s, j):
    return sum(i > j and (i in s or j not in s) for i in range(1,5))

def test(primal,dual,prefix,expected):
    masks = [tuple(j for j in range(1,5) if mask & (1 << (j-1))) for mask in range(16)]
    if prefix:
        masks = [s for s in masks if s == tuple(range(1,len(s)+1))]
    if not (set(primal)<=set(masks) and sum(primal.values())==sum(dual)==1
            and min(dual)>=0 and min(primal.values())>=0 and len(dual)==4):
        raise ValueError('infeasible policy')
    upper = max(sum(pay(s,j)*w for s,w in primal.items()) for j in range(1,5))
    lower = min(sum(pay(s,j)*w for j,w in enumerate(dual,1)) for s in masks)
    if upper != expected or lower != expected:
        raise ArithmeticError((upper, lower, expected))
    return {'primal':str(upper), 'dual':str(lower),'batches':len(masks)}

if __name__=='__main__':
    print(json.dumps(dict(
        prefix=test({(1,):F(1,3),(1,2):F(1,2),(1,2,3):F(1,6)},
                    [F(1,3),F(1,6),F(1,2),0],True,F(5,6)),
        arbitrary=test({(1,):F(1,5),(1,2):F(3,5),(1,3):F(1,5)},
                       [F(2,5),F(1,5),F(2,5),0],False,F(4,5))),indent=2))
