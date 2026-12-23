# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent checks of a finite, R-round rank assignment game.

Run python3 -B rounds.py > rounds-results.json. Requires SciPy, NumPy, suffix.py.
Rounds are zero-based internally. This checks the assignment game only.
"""
from functools import lru_cache
from itertools import product
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from suffix import solve

TOL = 1e-8


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def step(c, r):
    return c[:r] + (c[r]+1,) + c[r+1:]


def flow(h, rounds):
    """A unit of flow makes one round choice per rank, from h down to 1."""
    zero = (0,)*rounds
    index, states = {zero: 0}, [zero]
    loc, dst, sign, levels, costs = [], [], [], [], []
    for src, c in enumerate(states):
        i, cost = sum(c), 0
        for r in range(rounds):
            cost += c[r]
            # Moving r to r+1 when the latter is empty keeps the current
            # cost and can only reduce costs at ranks yet to be assigned.
            if r+1 < rounds and not c[r+1]:
                continue
            edge = len(costs)
            loc.append(src)
            dst.append(edge)
            sign.append(1.)
            if i+1 < h:
                d = step(c, r)
                if d not in index:
                    index[d] = len(states)
                    states.append(d)
                loc.append(index[d])
                dst.append(edge)
                sign.append(-1.)
            levels.append(i)
            costs.append(cost)
    m = len(costs)
    # Last variable t is the maximum of the h expected row costs.
    eq = coo_matrix((sign, (loc, dst)), shape=(len(states), m+1)).tocsr()
    rhs = np.zeros(len(states))
    rhs[0] = 1.
    ub = coo_matrix((costs+[-1.]*h, (levels+list(range(h)),
                    list(range(m))+[m]*h)), shape=(h, m+1)).tocsr()
    result = linprog(np.r_[np.zeros(m), 1.], A_ub=ub, b_ub=np.zeros(h),
                     A_eq=eq, b_eq=rhs, bounds=[(0, None)]*m+[(None, None)],
                     method='highs')
    check(result.success, "state LP")
    x, t = result.x, result.fun
    check(min(x[:-1]) >= -TOL and max(abs(eq@x-rhs)) <= TOL and
          max(ub@x) <= TOL, "primal residual")
    prices = -result.ineqlin.marginals
    check(min(prices) >= -TOL and abs(sum(prices)-1) <= TOL, "dual prices")

    # Independently lower-bound all assignments, without any state pruning.
    # prices[i] weights the loss of rank h-i. Discard tiny negative noise.
    prices = np.maximum(prices, 0.)
    prices /= prices.sum()

    @lru_cache(None)
    def dual(c):
        i = sum(c)
        if i == h:
            return 0.
        return min(prices[i]*sum(c[:r+1])+dual(step(c, r)) for r in range(rounds))

    lower = dual(zero)
    dual.cache_clear()
    check(abs(t-lower) <= TOL, "unrestricted dual lower bound")
    return float(t), len(states), m


def losses(row):
    return [sum(k <= r for k in row[j+1:]) for j, r in enumerate(row)]


def exhaustive(h, rounds):
    """Direct matrix-game LP with one variable per full assignment."""
    rows = np.array([losses(a) for a in product(range(rounds), repeat=h)])
    m = len(rows)
    opt = linprog(np.r_[np.zeros(m), 1.],
                  A_ub=np.column_stack([rows.T, -np.ones(h)]), b_ub=np.zeros(h),
                  A_eq=[np.r_[np.ones(m), 0.]], b_eq=[1.], method='highs')
    check(opt.success, "full assignment LP")
    return opt.fun


def balanced(h, groups):
    a, b = divmod(h, groups)
    return [a+int(j < b) for j in range(groups)]


def pairs(h, groups):
    return sum(n*(n-1)//2 for n in balanced(h, groups))


def blocks(h, starts):
    """Positions in starts begin a new contiguous block, cutting at zero."""
    row = [0]
    for i in range(1, h):
        row.append(row[-1]+int(i in starts))
    return row


def report():
    counts = dict(flow_and_dual=0, direct_assignment_lp=0, two_round_rational=0,
                  rotated_witness=0, paired_witness=0, boundary=0, one_round=0)
    values, largest = {}, [0, 0]
    for h in range(1, 11):
        line = []
        for r in range(1, h+1):
            t, states, edges = flow(h, r)
            counts['flow_and_dual'] += 1
            largest = [max(states, largest[0]), max(edges, largest[1])]
            line.append(round(t+0., 10))
            if r**h <= 4000:
                check(abs(exhaustive(h, r)-t) <= TOL, "direct enumeration")
                counts['direct_assignment_lp'] += 1
            if r == 1:
                check(abs(h-1-t) <= TOL, "one round")
                counts['one_round'] += 1
                continue
            if r == 2:
                check(abs(float(solve(h)[0])-t) <= TOL, "two rounds")
                counts['two_round_rational'] += 1
            lower = pairs(h, r)/(h-1)
            upper = pairs(h, r-1)/h
            check(lower-TOL <= t <= upper+TOL, "balanced bounds")
            if 2*r <= h:
                check(t+TOL >= lower+1/(h-1)**2, "strict lower bound")
            if h == 2*r:
                sizes = [[2]*r]
                for k in range(r-1):
                    core = [2]*k+[3]+[2]*(r-2-k)
                    sizes.extend([[1]+core, core+[1]])
                witness = [[i for i,n in enumerate(z) for _ in range(n)] for z in sizes]
                check(max(np.sum([losses(a) for a in witness], axis=0)) == r+1 and
                      (r+2)/(2*r+1)-TOL <= t <= (r+1)/(2*r-1)+TOL,
                      "boundary mixture and endpoint bound")
                counts['boundary'] += 1
            ends = np.cumsum(balanced(h, r-1))
            law = [blocks(h, {(s+i) % h for i in ends}) for s in range(h)]
            check(max(map(max, law)) < r and
                  max(np.mean([losses(a) for a in law], axis=0)) <= upper+TOL,
                  "rotated construction")
            counts['rotated_witness'] += 1
            d = h-r
            if 2*d <= h-1:
                # Offset d disjoint adjacent pairs on the h-1 possible starts.
                law = [blocks(h, set(range(1, h))-
                              {1+(s+2*i) % (h-1) for i in range(d)})
                       for s in range(h-1)]
                check(all(max(a) == r-1 for a in law) and
                      np.array_equal(np.sum([losses(a) for a in law], axis=0),
                                     [d]*(h-1)+[0]) and
                      abs(t-d/(h-1)) <= TOL, "paired construction")
                counts['paired_witness'] += 1
        values[str(h)] = line
    return dict(scope="Rank assignment game, H=1..10, entries in order R=1..H.",
                tolerance=TOL, direct_assignment_limit=4000, passed=counts,
                max_nonterminal_states=largest[0], max_flow_edges=largest[1],
                worst_expected_excess=values)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2))
