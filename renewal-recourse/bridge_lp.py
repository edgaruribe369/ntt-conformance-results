# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent four-variable check of the revised two-cohort model.

Uses SciPy to locate primal and dual solutions. Each optimum must also
pass exact rational feasibility and strong duality before being counted.
This program does not use the greedy scheduler or the cut LP.
"""
from fractions import Fraction as F
from itertools import product
import json
from math import isfinite
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def retained(m, lag):
    # Count retained phase pairs in integer units of probability 1/m^2.
    def value(n):
        q, r = divmod(m + lag, n+1)
        return (n*lag*m + (n+1)*q*(q+1)//2 + r*(q+1)
                - lag*(lag+1))
    return min(map(value, range(m+1)))


def continuum(s, m):
    if s == 0:
        return F(0)
    # s=lag/m with lag>=1. n>m is dominated.
    return min(n*s+(1+s)**2/(2*(n+1))-s*s for n in range(m+1))


def rational(v):
    if not isfinite(v):
        raise ArithmeticError('nonfinite solution')
    return F(float(v)).limit_denominator(100000)


def optimum(m, lag, a, b):
    # Variables are unnormalized masses on (old left,old right,new left,new right).
    # Old cells each have mass one. New left/right labels each have mass m.
    triples, costs = [], []
    M = m*m
    for i,j,x,y in product(range(m), repeat=4):
        if x-y <= lag:
            triples.append((i*m+j,M+x,M+m+y))
            costs.append(a*(i != x) + b*(j != y))
    rhs = [1]*M+[m]*(2*m)
    mat = coo_matrix((np.ones(3*len(costs)),
                      (np.array(triples).ravel(),np.arange(len(costs)).repeat(3))),
                     shape=(len(rhs),len(costs))).tocsr()
    answer = linprog(costs, A_eq=mat, b_eq=rhs, method='highs')
    if not answer.success:
        raise ArithmeticError(answer.message)
    dual = list(map(rational,answer.eqlin.marginals))
    totals = [F(0)]*len(rhs)
    obj = F(0)
    for mass, cost, (i,j,k) in zip(answer.x, costs, triples):
        if dual[i]+dual[j]+dual[k] > cost:
            raise ArithmeticError('dual constraint')
        if mass:
            mass = rational(mass)
            if mass < 0:
                raise ArithmeticError('negative mass')
            obj += mass*cost
            for v in (i,j,k):
                totals[v] += mass
    if totals != rhs or obj != sum(p*q for p,q in zip(rhs,dual)):
        raise ArithmeticError('primal feasibility or gap')
    return obj


def check():
    solves = columns = brackets = 0
    for m in range(1,11):
        for lag in range(m+1):
            s = F(lag,m)
            target = retained(m,lag)
            for a,b in [(1,1),(2,5),(7,3)]:
                obj = optimum(m,lag,a,b)
                if obj != min(a,b)*(m*m-target):
                    raise AssertionError((m,lag,a,b,obj,target))
                solves += 1
                columns += m*m*(m*m-(m-lag)*(m-lag-1)//2)
            hi = F(target,m*m)
            lo = F(retained(m,lag-1),m*m) if lag else F(0)
            if not lo <= continuum(s,m) <= hi:
                raise AssertionError((m,lag,lo,hi))
            brackets += 1
    print(json.dumps(dict(rational_primal_dual_checks=solves,
                          variables=columns,continuous_brackets=brackets),
                     indent=2))


if __name__ == '__main__':
    check()
