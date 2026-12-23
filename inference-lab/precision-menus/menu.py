# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Private menus for future tolerances. Exact witnesses in frontier.json.

The LP proposes candidate supports. All optimality claims are checked with
rational arithmetic. No inference, training, external services or disk writes.
"""
from fractions import Fraction as F
import json
from pathlib import Path

NAMES = "UCLF"
KEYS = ("usual", "coin", "loud", "fp16")
BASE = Path(__file__).resolve().parent


def check(ok, msg="consistency check"):
    if not ok:
        raise ArithmeticError(msg)


def name(mask):
    return "".join(c for j,c in enumerate(NAMES) if mask & (1<<j))


def margins():
    obj = json.loads((BASE/"histogram.json").read_text())
    out = []
    for item in obj["histograms"]:
        curves = []
        for method in KEYS:
            hist = item["counts"][method]
            check(sum(n for _,n in hist) == 52)
            curves.append([sum(n for b,n in hist if b>t) for t in range(241)])
        out.append(list(zip(*curves)))
    check(len(out)==5)
    return out


def eligible(rows, m, slack):
    """Each inclusive cutoff interval stores a mask of all qualifying variants."""
    groups = []
    for threshold, row in enumerate(rows):
        best = min(row[:m])
        mask = sum(1<<j for j in range(m) if row[j] <= best+slack)
        if groups and groups[-1][-1] == mask:
            groups[-1][1] = threshold
        else:
            groups.append([threshold, threshold, mask])
    return groups


def instance(data, m, slack):
    domains = [eligible(rows,m,slack) for rows in data]
    feasible = [tuple(x for x in range(1,1<<m) if all(x & a for _,_,a in groups))
                for groups in domains]
    return domains, feasible


def reduce_problem(m, feasible):
    """Sets for overlap constraints, then those for cost tails."""
    costs = [min(map(int.bit_count,row)) for row in feasible]
    tails = [tuple(x for x in row if x.bit_count()<=k)
             for row,c in zip(feasible,costs) for k in range(c,m)]
    return sum(costs), feasible + tails


def primal(families, n, q, eps):
    check(all(w>=0 for w in q.values()) and sum(q.values())==1, "probability law")
    values = [1-eps-sum(q.get(x,0) for x in row) for row in families]
    check(all(v<=0 for v in values[:n]), "infeasible simulator")
    return sum(max(F(0),v) for v in values[n:])


def dual(m, families, n, prices):
    check(len(prices)==len(families) and all(y>=0 for y in prices)
          and all(y<=1 for y in prices[n:]), "invalid prices")
    peak = max(sum(y for y,row in zip(prices,families) if x in row)
               for x in range(1,1<<m))
    return sum(prices)-peak, -sum(prices)


def solve(m, families, n, eps):
    from scipy.optimize import linprog
    import numpy as np
    count = (1<<m)-1
    h = len(families)-n
    mat = np.zeros((n+h,count+h))
    for j, row in enumerate(families):
        mat[j,np.asarray(row)-1] = -1.
        if j>=n:
            mat[j,count+j-n] = -1.
    opt = linprog([0]*count+[1]*h, A_ub=mat, b_ub=[float(eps-1)]*(n+h),
                  A_eq=[[1]*count+[0]*h], b_eq=[1], method="highs")
    check(opt.success, "linear program")
    def rat(v):
        return F(float(v)).limit_denominator(100000)
    q = {x+1:rat(v) for x,v in enumerate(opt.x[:count]) if rat(v)}
    prices = [rat(-v) for v in opt.ineqlin.marginals]
    a,b = dual(m,families,n,prices)
    value = primal(families,n,q,eps)
    check(value == a+b*eps, "rational optimality")
    return value,q,prices,(a,b)


def frontier(m, feasible):
    base, families = reduce_problem(m, feasible)
    n = len(feasible)
    points, segments = {}, []
    def add(t):
        points[t]=solve(m,families,n,t)
    def split(s,t):
        v,_,ys,(a,b)=points[s]
        w,_,yt,(c,d)=points[t]
        if a+b*t == w or c+d*s == v:
            prices = ys if a+b*t == w else yt
            j,k = dual(m,families,n,prices)
            segments.append({"from":str(s), "to":str(t),
                             "mean_intercept":str((base+j)/n), "mean_slope":str(k/n),
                             "prices":[str(y) for y in prices]})
            return
        u = (c-a)/(b-d)
        check(s<u<t, "dual line crossing")
        add(u)
        split(s,u)
        split(u,t)
    add(F(0))
    add(F(1))
    split(F(0),F(1))
    # Keep just the true corners and the two endpoints.
    merged = []
    for z in segments:
        if merged and merged[-1]["mean_slope"]==z["mean_slope"]:
            check(merged[-1]["mean_intercept"]==z["mean_intercept"])
            merged[-1]["to"]=z["to"]
        else:
            merged.append(z.copy())
    ends = sorted({F(z[k]) for z in merged for k in ("from","to")})
    witnesses = {str(t):{name(x):str(w) for x,w in points[t][1].items()} for t in ends}
    return {"segments":merged,"simulators":witnesses}


def report():
    data = margins()
    records = []
    for m in (3,4):
        for slack in range(53):
            domains,f = instance(data,m,slack)
            minimal = [[name(x) for x in row if not any(y!=x and (x&y)==y for y in row)]
                       for row in f]
            # All larger slacks have the same unit optimum once a common singleton works.
            exact = frontier(m,f)
            groups = [[[u,v,name(a)] for u,v,a in group] for group in domains]
            records.append(dict(methods=NAMES[:m],extra_passages=slack,
                                qualifying_ranges=groups,minimal_menus=minimal,**exact))
            if any(all((1<<j) in row for row in f) for j in range(m)):
                break
    return {"objective":"Mean number of resident variants over five equally weighted adapters",
            "codes":dict(zip(NAMES,KEYS)),
            "qualifying_ranges":"[first, last, method letters], inclusive mismatches per 240 positions",
            "records":records}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
