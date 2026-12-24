# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent dense window LP for each modeled case (requires numpy, scipy)."""
import csv
from math import ceil
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from decimal import Decimal

here=Path(__file__).parent
raw=list(csv.reader(open(here/'data'/'chen-monthly.csv')))[1:]
series=np.array([[int(10*Decimal(x)) for x in row[1:]] for row in raw],dtype=np.int64).T
assert series.shape==(11,31)
rows=list(csv.DictReader(open(here/'results.csv')))
assert len(rows)==198

def solve(d,sc):
    # Different formulation: one capacity variable and per-slot route A units.
    # Minimize real common capacity. Integer fixed-capacity feasibility is the
    # separate theorem; ceil of continuous optimum should therefore agree.
    n=len(d)
    rhs=[]
    mat=[]
    for a in range(n):
        for b in range(a+1,n+1):
            all_a=min(int(np.sum(s[e,a:b-1])) for s in sc for e in (0,1))
            all_b=min(int(np.sum(s[e,a:b-1])) for s in sc for e in (2,3))
            z=[-1]+[int(a<=t<b) for t in range(n)]
            mat.append(z);rhs.append(all_a)
            mat.append([z[0]]+[-v for v in z[1:]]);rhs.append(all_b-sum(d[a:b]))
    c=np.zeros(n+1); c[0]=1
    p=linprog(c,A_ub=mat,b_ub=rhs,bounds=[(0,None)]+[(0,x) for x in d],method='highs')
    assert p.success
    # Recompute residuals; tolerance is for floating diagnostics only.
    assert np.max(np.asarray(mat)@p.x-np.asarray(rhs))<=1e-6
    return ceil(p.fun-1e-7)

for q,row in enumerate(rows):
    r,p,pct,burst=map(int,(row['start'],row['pairing'],row['load_percent'],row['burst']))
    ordered=[[0,1,2,3],[0,2,1,3],[0,3,1,2]][p]
    a=series[[(r+i)%11 for i in ordered]]
    sc=[np.roll(a,-s,axis=1) for s in range(3)]
    load=(min(np.sum(a[0]),np.sum(a[1]))+min(np.sum(a[2]),np.sum(a[3])))*pct//3100
    demand=[int(load if not burst else (2*load if j%2==0 else 0)) for j in range(32)]
    assert solve(demand,sc)==int(row['common_plan'])
    lo=np.min(sc,axis=0)
    assert solve(demand,[lo])==int(row['pointwise_min'])
    assert max(solve(demand,[s]) for s in sc)==int(row['scenario_preplanned_max'])
print('Dense LP agreement for 198 robust common, 198 pointwise and 198 scenario-specific maxima (594 scenario LPs).')
