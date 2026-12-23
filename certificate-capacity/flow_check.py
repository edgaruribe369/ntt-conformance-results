# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent continuous lower bound using explicit production and deployment flows."""
import json,math
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def solve(k,H=120,lag=6,lost=24,m=3,n=5000000,r=75000):
    # Independent variables for each scenario, except that production is shared before notice.
    ids={'rate':0}
    def idx(*key):
        return ids.setdefault(key,len(ids))
    R=[];C=[];V=[];bounds=[]
    def row(entries,b):
        for i,v in entries:
            R.append(len(bounds));C.append(i);V.append(v)
        bounds.append(b)
    for w in range(m):
        def issue(g,t):
            return idx('issue',w if t>k else -1,g,t)
        def install(g,t):
            return idx('install',w,g,t)
        for t in range(1,H+1):
            row([(issue(g,t),1) for g in range(m)]+[(0,-60)],0)
        for g in range(m):
            row([(issue(g,t),1) for t in range(1,H+1)],n)
            row([(install(g,t),-1) for t in range(1,H+1)],-n)
            for t in range(1,H+1):
                row([(install(g,t),1)],0 if w==g and t>H-lost else r)
                row([(install(g,i),1) for i in range(1,t+1)]+
                    [(issue(g,i),-1) for i in range(1,t-lag+1)],0)
    a=coo_matrix((V,(R,C)),shape=(len(bounds),len(ids))).tocsr()
    res=linprog([1]+[0]*(len(ids)-1),A_ub=a,b_ub=bounds,method='highs')
    if not res.success:
        raise ValueError(res.message)
    return res.fun

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('results.json').read_text())
    rows=[]
    for k in [0,48,56,57,60,64,65,72,84,90,96,120]:
        v=solve(k)
        target=data['minimum_by_notice_hour'][k]
        if math.ceil(v-1e-7)!=target:
            raise ValueError((k,v,target))
        rows.append([k,round(v,6),target])
    print(json.dumps(rows))
