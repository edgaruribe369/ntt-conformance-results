# SPDX-License-Identifier: MIT
"""Exact LP check using all nonempty subsets and all nine group assignments.

Run python3 verify.py [multiple-of-three grid denominator]. No external packages.
The two contexts have masses (1-q,q). An assignment specifies the accepted
group in each context before the client draws its subset.
"""
from fractions import Fraction as F
from itertools import product
import sys


def simplex(A, b, c):
    """Maximize c*x given A*x<=b and x>=0, b>=0. Exact dictionary simplex.

    A row [h, ...d] represents a basic variable h + d*x_nonbasic.
    The last row gives the objective. Bland's rule breaks ties.
    """
    m, n = len(A), len(c)
    assert min(b) >= 0 and m == len(b) and all(len(row) == n for row in A)
    basic, free = list(range(n, n+m)), list(range(n))
    tab = [[F(h)] + [-F(t) for t in row] for h, row in zip(b, A)]
    tab.append([F(0)] + list(map(F, c)))
    while True:
        col = min((j for j in range(1, n+1) if tab[m][j] > 0),
                  key=lambda j: free[j-1], default=None)
        if col is None:
            break
        row = min((i for i in range(m) if tab[i][col] < 0),
                  key=lambda i: (tab[i][0]/-tab[i][col], basic[i]))
        t = tab[row]
        scale = -1/t[col]
        t[col] = F(-1)
        t = tab[row] = [v*scale for v in t]
        for i, r in enumerate(tab):
            if i == row or not r[col]:
                continue
            factor, r[col] = r[col], F(0)
            for j, v in enumerate(t):
                if v:
                    r[j] += factor*v
        basic[row], free[col-1] = free[col-1], basic[row]
    x = [F(0)]*n
    dual = [F(0)]*m
    for i, var in enumerate(basic):
        if var < n:
            x[var] = tab[i][0]
    for j, var in enumerate(free):
        if var >= n:
            dual[var-n] = -tab[m][j+1]
    # Independent primal and dual feasibility plus zero duality gap.
    def dot(u, v):
        return sum(i*j for i,j in zip(u,v) if i and j)
    assert min(x+dual) >= 0
    assert all(dot(r,x) <= h for r,h in zip(A,b))
    assert all(dot(col,dual) >= p for col,p in zip(zip(*A),c))
    assert dot(b,dual) == tab[m][0] == dot(c,x)
    return tab[m][0]


def optimum(q, a, b, shared):
    """Return worst-case datagrams for an optimal shared or contextual policy."""
    assert 0 <= q <= 1 and 0 <= b <= a <= F(2,3)
    # Eliminate the full subset via normalization, leaving six variables per
    # policy for bitmasks 001,...,110. Final variable is guaranteed savings
    # relative to always sending the full subset, a feasible zero-savings policy.
    variables = [(policy,mask) for policy in range(1 if shared else 2)
                 for mask in range(1,7)]
    weights = (1-q, q)
    A, rhs = [], []
    def constrain(values, last, bound):
        A.append(list(values)+[last])
        rhs.append(bound)
    def active(policy, context):
        return shared or policy == context
    for policy in range(1 if shared else 2):
        constrain((int(i == policy) for i,_ in variables), 0, 1)
    for context, group in product(range(2), range(3)):
        constrain((int(active(i,context) and not mask & (1<<group))
                   for i,mask in variables), 0, a)
    for assignment in product(range(3), repeat=2):
        misses, excess = [], []
        for i,mask in variables:
            rate, delta = 0, 0
            for context,group in enumerate(assignment):
                if active(i,context):
                    miss = int(not mask & (1<<group))
                    cost = 2+2*mask.bit_count()+2*miss
                    rate += weights[context]*miss
                    delta += weights[context]*(cost-(8+context))
            misses.append(rate)
            excess.append(delta)
        constrain(misses, 0, b)
        constrain(excess, 1, 0)
    return 8+q-simplex(A,rhs,[0]*len(variables)+[1])


def verify(d=12):
    if not __debug__:
        raise RuntimeError("Run without -O so checks are active")
    if d <= 0 or d % 3:
        raise ValueError("grid denominator must be a positive multiple of three")
    count, best = 0, (F(-1),None)
    for iq,ia in product(range(d+1),range(2*d//3+1)):
        for ib in range(ia+1):
            q,a,b = F(iq,d), F(ia,d), F(ib,d)
            adaptive = optimum(q,a,b,False)
            shared = optimum(q,a,b,True)
            assert adaptive == 8-4*b+max(0,q-3*b,q*(1-3*a)), (q,a,b,adaptive)
            assert shared == 8-4*b+q*max(0,1-3*b), (q,a,b,shared)
            gap = shared-adaptive
            assert gap == max(0,min(q*(1-3*b),3*b*(1-q),3*q*(a-b)))
            assert 0 <= gap <= F(1,4)
            if gap > best[0]:
                best = gap,tuple(map(str,(q,a,b)))
            count += 1
    print(f"{count} profiles, {2*count} exact LPs, all checks passed")
    print(f"Largest savings {best[0]} datagrams at (q, a, b) = {best[1]}")


if __name__ == "__main__":
    verify(*map(int,sys.argv[1:]))
