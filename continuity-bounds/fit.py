# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Generate candidate rosters and integer price certificates, then check without SciPy."""
from pathlib import Path
from collections import Counter, defaultdict
import argparse
import json
import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from certificate import verify, shortest, require
from energy import read, cohorts, transitions, DATA_SHA, SOURCE


def pack(tables, targets=None):
    # One flow per positive score. Unused capacity is completed as score-zero paths.
    edges = [(j,a,b,n) for j,row in enumerate(tables) for a,b,n in row]
    levels = sorted(set(max(0,min(a,b)) for j,a,b,n in edges)-{0})
    if targets is not None:
        levels = [19, 20]
    entries, constraints, vars_, obj = [], {}, [], []
    for t in levels:
        for index,(j,a,b,n) in enumerate(edges):
            if min(a,b) < t:
                continue
            col = len(vars_)
            vars_.append((t,index))
            obj.append(-(t if targets is None else t-18) if j==0 else 0)
            entries.append((index,col,1))
            if targets and j == 0:
                for cutoff in levels:
                    if t >= cutoff:
                        row = constraints.setdefault(cutoff,len(edges)+len(constraints))
                        entries.append((row,col,1))
            for layer,val,sign in [(j,a,1),(j+1,b,-1)]:
                if 0 < layer < len(tables):
                    row = constraints.setdefault((t,layer,val),len(edges)+len(constraints))
                    entries.append((row,col,sign))
    f,r,v = zip(*entries)
    M = coo_matrix((v,(f,r)),shape=(len(edges)+len(constraints),len(obj))).tocsr()
    options = dict(A_ub=M[:len(edges)], b_ub=[x[3] for x in edges], A_eq=M[len(edges):],
                   b_eq=np.zeros(len(constraints)), method="highs")
    if targets:
        for cutoff, total in zip(levels,targets,strict=True):
            options["b_eq"][constraints[cutoff]-len(edges)] = total
    lp = linprog(obj, **options)
    require(lp.success, "Flow LP")
    primal = lp
    if max(abs(lp.x-np.rint(lp.x)))>1e-6:
        primal = linprog(obj, integrality=1, **options)
        require(primal.success, "Integer assignment")
    bins = defaultdict(Counter)
    bins[0].update({(j,a,b):n for j,a,b,n in edges})
    for v,(t,k) in zip(primal.x, vars_,strict=True):
        if round(v):
            e = edges[k][:3]
            bins[t][e] += round(v)
            bins[0][e] -= round(v)
    roster = []
    for t,counts in sorted(bins.items()):
        require(min(counts.values())>=0, "Negative capacity")
        tail = defaultdict(list)
        for (j,a,b),q in sorted(counts.items()):
            tail[j,a].extend([b]*q)
        for j,a in sorted(tail):
            if not j:
                while tail[j,a]:
                    path = [a]
                    for u in range(len(tables)):
                        path.append(tail[u,path[-1]].pop())
                    roster.append(path)
        require(not any(tail.values()), "Unmatched flow")
    if targets:
        return sorted(roster)
    scale=100000
    fees = iter([max(0,round(-v*scale)) for v in lp.ineqlin.marginals])
    prices = [[next(fees) for _ in row] for row in tables]
    # If rounded dual prices undershoot, a uniform first-layer increase restores validity.
    deficit = 0
    for t in levels:
        cost = shortest(tables,prices,t)
        if cost is not None:
            deficit = max(deficit,(t if targets is None else t-18)*scale-cost)
    prices[0] = [x+deficit for x in prices[0]]
    cert = dict(tables=tables,scale=scale,prices=prices,paths=sorted(roster))
    if targets is not None:
        return cert
    out = verify(cert)
    return cert,out


def run(source,out,all_starts=False):
    source_rows=read(source)
    results=[]
    for step in [5,2,1,10]:
        for first in range(7 if all_starts else 1):
            windows, skipped = cohorts(source_rows,step,first)
            cert, stats = pack(transitions(windows))
            measured=sum(map(min,windows))
            stats.update(step=step,weekday=first,excluded=skipped,observed=measured)
            print(first,step,{k:v for k,v in stats.items() if k!="ranges"},flush=True)
            if first==0:
                (out/f"certificate-{step}.json").write_text(json.dumps(cert,separators=(",",":"))+"\n")
            results.append(stats)
    data=dict(source=SOURCE,sha256=DATA_SHA,scipy=scipy.__version__,results=results)
    (out/"weekly.json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("source",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--all-starts",action="store_true")
    opts=p.parse_args()
    run(opts.source,opts.out,opts.all_starts)
