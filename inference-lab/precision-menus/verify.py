# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Verify the published witnesses with rational arithmetic and the standard library.
Use --lp to also compare with a direct joint linear program (NumPy, SciPy).
"""
from collections import Counter
from fractions import Fraction as F
import argparse
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
METHODS = {"U":"usual","C":"coin","L":"loud","F":"fp16"}


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def tables(raw, m, delta):
    """Use cumulative counts and direct per-threshold regret, no solver imports."""
    names = list(METHODS)[:m]
    eligible = {}
    for a in range(1,1<<m):
        key = "".join(s for i,s in enumerate(names) if a & (1<<i))
        eligible[key] = [i for i,s in enumerate(names) if s in key]
    feasible = []
    for idx,item in enumerate(raw["histograms"]):
        failures = []
        for s in names:
            hist = item["counts"][METHODS[s]]
            vals = dict(hist)
            check(len(vals)==len(hist) and sum(vals.values())==52, "input counts")
            acc = 52
            row = []
            for threshold in range(241):
                acc -= vals.get(threshold,0)
                row.append(acc)
            check(acc == 0, "input bounds")
            failures.append(row)
        feasible.append([key for key,I in eligible.items()
                         if all(min(z[i] for i in I)<=min(z)+delta for z in zip(*failures))])
        winners = ["".join(s for i,s in enumerate(names) if z[i]<=min(z)+delta)
                   for z in zip(*failures)]
        yield idx, winners
    yield list(eligible), feasible


def direct(menus, rows, eps):
    """Use uneliminated conditional probabilities, simulator, absolute errors."""
    import numpy as np
    from scipy.optimize import linprog
    n,s = len(rows),len(menus)
    w = (1+2*n)*s
    costs = np.zeros(w)
    eq = np.zeros((n+1,w))
    eq[0,:s] = 1
    ub,cap = [],[]
    bounds = [(0,1)]*w
    for i,allowed in enumerate(rows):
        loc = (i+1)*s
        off = loc+n*s
        eq[i+1,loc:loc+s] = 1
        line = np.zeros(w)
        line[off:off+s] = 1
        ub.append(line)
        cap.append(float(2*eps))
        for j,key in enumerate(menus):
            costs[loc+j] = len(key)/n
            if key not in allowed:
                bounds[loc+j] = (0,0)
            for sign in (-1,1):
                line = np.zeros(w)
                line[loc+j],line[j],line[off+j] = sign,-sign,-1
                ub.append(line)
                cap.append(0)
    res = linprog(costs,A_eq=eq,b_eq=np.ones(n+1),A_ub=ub,b_ub=cap,bounds=bounds,method="highs")
    check(res.success,"joint LP")
    return res.fun


def validate(record, raw, lp, counts):
    m = len(record["methods"])
    it = tables(raw,m,record["extra_passages"])
    for ranges in record["qualifying_ranges"]:
        idx,winners = next(it)
        expanded = [(t,choices) for a,b,choices in ranges for t in range(a,b+1)]
        check(expanded==list(enumerate(winners)), "eligibility intervals")
        counts["adapter_cutoffs"] += len(winners)
    menus, rows = next(it)
    n = len(rows)
    cheap = [min(row,key=len) for row in rows]
    check(record["minimal_menus"]==[[x for x in row if not any(set(y)<set(x) for y in row)] for row in rows],
          "minimal menus")
    # Nonnegative prices on feasible overlap, unit-capped prices on each size threshold.
    families = rows+[[x for x in row if len(x)<=j] for row,y in zip(rows,cheap)
                     for j in range(len(y),m)]
    prev = F(0)
    tested = set()
    for s in record["segments"]:
        lo,hi = F(s["from"]),F(s["to"])
        check(lo==prev and lo<hi<=1,"partition")
        prev = hi
        y = list(map(F,s["prices"]))
        check(len(y)==len(families) and min(y)>=0 and all(v<=1 for v in y[n:]), "dual caps")
        bound = max(sum(v for S,v in zip(families,y) if x in S) for x in menus)
        a,b = F(s["mean_intercept"]), F(s["mean_slope"])
        check(n*a==sum(map(len,cheap))+sum(y)-bound and n*b==-sum(y),"dual equality")
        counts["affine_segments"] += 1
        for e in (lo,hi):
            q = {x:F(v) for x,v in record["simulators"][str(e)].items()}
            check(set(q)<=set(menus) and min(q.values())>=0 and sum(q.values())==1, "simulator")
            total = F(0)
            for row,small in zip(rows,cheap):
                p = {x:F(0) for x in menus}
                need = 1-e
                for x in sorted(row,key=len):
                    p[x] = min(q.get(x,0),need)
                    need -= p[x]
                p[small] += e
                check(need==0 and sum(p.values())==1 and min(p.values())>=0,"row")
                check(sum(abs(p[x]-q.get(x,0)) for x in menus)<=2*e,"TV")
                total += sum(len(x)*v for x,v in p.items())
                counts["conditional_rows"] += 1
            check(total==n*(a+b*e),"primal-dual equality")
        for e in (lo,(lo+hi)/2,hi):
            if lp and e not in tested:
                check(abs(direct(menus,rows,e)-float(a+b*e))<1e-8, "direct comparison")
                tested.add(e)
                counts["direct_lp"] += 1
    check(prev==1, "coverage")
    return any(all(x in row for row in rows) for x in record["methods"])


def verify(lp):
    records = json.loads((BASE/"frontier.json").read_text())["records"]
    raw = json.loads((BASE/"histogram.json").read_text())
    counts = Counter()
    for codes in ("UCL","UCLF"):
        selected = [r for r in records if r["methods"]==codes]
        check(selected and [r["extra_passages"] for r in selected]==list(range(len(selected))), "slack sequence")
        for j,r in enumerate(selected):
            check(validate(r,raw,lp,counts)==(j==len(selected)-1), "first common singleton")
            counts["settings"] += 1
    check(counts["settings"]==len(records),"records")
    return dict(counts)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lp",action="store_true",help="Check direct LP values with NumPy and SciPy.")
    print(json.dumps(verify(parser.parse_args().lp),indent=2))
