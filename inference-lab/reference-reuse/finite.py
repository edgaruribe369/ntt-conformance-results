# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact finite marginal comparisons with a reused two-group reference bank.

Run python3 -B finite.py | cmp - finite-results.json in this directory.
NumPy and SciPy suggest candidate LP solutions. All feasibility, dual
optimality, moment identities and comparisons are checked in integer or
rational arithmetic. The marginal laws need not give joint privacy on reuse.
"""
from fractions import Fraction as F
from math import comb
import json
from itertools import product

import numpy as np
from scipy.optimize import linprog


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def row_constraints(n):
    """0 <= adjacent sum <= cap, including zero neighbors at both ends."""
    for axis in range(2):
        for j in range(n):
            for r in range(n+1):
                ids = [i*n+j if axis == 0 else j*n+i
                       for i in (r-1, r) if 0 <= i < n]
                cap = comb(n, r)*comb(n, j+1)
                yield ids, cap


def product_rule(n):
    return [comb(n-1, i)*comb(n-1, j) for i,j in product(range(n),repeat=2)]


def rank_rule(n):
    return [comb(n-1, min(i,j))*comb(n, max(i,j)+1)
            for i,j in product(range(n),repeat=2)]


def release_rates(n, w):
    """a[r][s], b[r][s] are probabilities of retaining a live low count."""
    a = [[F(0) for _ in range(n+1)] for _ in range(n+1)]
    b = [row[:] for row in a]
    for k, (ids,cap) in enumerate(row_constraints(n)):
        axis, offset = divmod(k, n*(n+1))
        j,r = divmod(offset, n+1)
        rate = F(sum(w[i] for i in ids),cap)
        require(0 <= rate <= 1,"rate out of bounds")
        if axis == 0:
            a[r][j+1] = rate
        else:
            b[j+1][r] = rate
    return a,b


def check_rules(n):
    wp,wr = product_rule(n),rank_rule(n)
    ap,bp = release_rates(n,wp)
    ar,br = release_rates(n,wr)
    for r,s in product(range(n+1),repeat=2):
        require((ap[r][s],bp[r][s]) == (F(s,n),F(r,n)), "product identity")
        # Drop one uniformly chosen reference from the live group.
        prob = F(n-r,n)*min(1,F(s,r+1))
        if r:
            prob += F(r,n)*min(1,F(s,r))
        require(ar[r][s] == br[s][r] == prob, "rank identity")
    return wp,wr


def objective(n,p,q):
    """Positive integer scaling of u for interior rational p,q."""
    def side(x):
        k,t = x.numerator,x.denominator
        return [k**(i+1)*(t-k)**(n-1-i) for i in range(n)]
    return [x*y for x in side(p) for y in side(q)], (p.denominator*q.denominator)**n


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def solve(n,c):
    """Maximize c.w. Bounds are two-sided and w is unrestricted in sign."""
    rows = list(row_constraints(n))
    A = np.zeros((len(rows),n*n))
    b = np.empty(len(rows))
    for k,(ids,cap) in enumerate(rows):
        A[k,ids] = 1
        b[k] = cap
    result = linprog(-np.array(c,dtype=float), A_ub=np.vstack([A,-A]),
                     b_ub=np.r_[b,np.zeros_like(b)], bounds=(None,None),
                     method="highs-ds")
    require(result.success,"solver failure")
    w = list(map(round,result.x))
    upper,lower = [list(map(round,y)) for y in np.split(-result.ineqlin.marginals,2)]
    # Check the entire dual and primal without relying on solver tolerances.
    dual = [0]*(n*n)
    bound = 0
    for (ids,cap),u,l in zip(rows,upper,lower):
        require(0 <= sum(w[i] for i in ids) <= cap,"primal feasibility")
        require(min(u,l)>=0,"dual signs")
        for i in ids:
            dual[i] += u-l
        bound += u*cap
    require(dual==c and bound==dot(w,c),"primal and dual certificate mismatch")
    return w,upper,lower


def criterion(n,p,q):
    """Check rank optimality by layer prices or a one-unit improving move."""
    if min(p,q) == 0 or max(p,q) == 1 or n <= 2:
        return True
    a,b = (1-p)/p,(1-q)/q
    k = n-2 if n%2 else n-3
    return (a+a**(k+1))/(1+a) + (b+b**(k+1))/(1+b) >= 1


def perturb(n,w):
    k = n-2 if n%2 else n-3
    z = w.copy()
    for i,j in product(range(n),repeat=2):
        if max(i,j)==k:
            z[i*n+j] += (-1)**abs(i-j)
    release_rates(n,z)
    return z


def utility(n,p,q,w):
    """Direct average over the two independent binomials, checking both groups."""
    def probs(x):
        return [comb(n,r)*x**r*(1-x)**(n-r) for r in range(n+1)]
    a,b = release_rates(n,w)
    v = [F(0), F(0)]
    for r,x in enumerate(probs(p)):
        for s,y in enumerate(probs(q)):
            v[0] += x*y*p*a[r][s]
            v[1] += x*y*q*b[r][s]
    require(v[0]==v[1],"unequal marginals")
    return v[0]


def compare(n,p,q,wp,wr):
    c,den = objective(n,p,q)
    w,upper,lower = solve(n,c)
    vals = [F(dot(c,t),den) for t in (wp,wr,w)]
    require(vals[0]==p*q and vals[0]<=vals[1]<=vals[2]<=min(p,q),"ordering")
    require(utility(n,p,q,w)==vals[2],"direct evaluation")
    # Independent binomial expression for the rank utility.
    def masses(v):
        return [comb(n,i)*v**i*(1-v)**(n-i) for i in range(n+1)]
    expect = sum(min(i,j)*x*y for i,x in enumerate(masses(p))
                 for j,y in enumerate(masses(q)))/n
    require(expect==vals[1],"minimum identity")
    require((vals[1]==vals[2])==criterion(n,p,q),"pointwise criterion")
    if vals[1] < vals[2]:
        require(dot(c,perturb(n,wr))>dot(c,wr),"strict improvement witness")
    if p==q==F(1,2):
        require(w==wr and vals[2]==F(1,2)-F(comb(2*n,n),2*4**n),"midpoint formula")
    table = dict(n=n,product=str(vals[0]),rank=str(vals[1]),optimum=str(vals[2]))
    if (n,p,q)==(3,F(3,4),F(3,4)):
        a,b=release_rates(n,w)
        table.update(w=w,a=[[str(v) for v in row] for row in a],
                     b=[[str(v) for v in row] for row in b],
                     upper=upper,lower=lower,denominator=den)
    return table


def main():
    levels = [F(1,4),F(1,2),F(3,5),F(2,3),F(3,4),F(4,5)]
    pairs = [(p,q) for p,q in product(levels,repeat=2) if p<=q]
    report = {f"{p},{q}":[] for p,q in pairs}
    for n in range(1,9):
        wp,wr=check_rules(n)
        for p,q in pairs:
            report[f"{p},{q}"].append(compare(n,p,q,wp,wr))
    midpoint=[]
    for n in (9,10,12,14,16):
        wp,wr=check_rules(n)
        midpoint.append(compare(n,F(1,2),F(1,2),wp,wr))
    rows = midpoint+[r for records in report.values() for r in records]
    return dict(scope="Common marginal probability of releasing low. Each optimum uses a "
                      "universal marginal rule maximizing this single point. No joint guarantee.",
                certificates=len(rows),
                strict_improvements=sum(F(r["optimum"])>F(r["rank"]) for r in rows),
                midpoint_extra=midpoint,points=report)


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
