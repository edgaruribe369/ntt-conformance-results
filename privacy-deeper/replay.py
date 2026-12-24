# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Replay source certificate-root membership and explicitly modeled rosters/costs."""
import json,random,statistics
from functools import reduce
from operator import or_
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from planner import *
from test import pair_bound

def datasets():
    data=json.loads(Path("data/release-membership.json").read_text()); groups={}
    for group in ("node","python"):
        rows=[r for r in data["rows"] if r["source"]==group or group=="python" and r["source"] in ("certifi","pip")]
        for r in rows:assert int(r["mask"],16).bit_count()==r["count"]
        profiles=sorted({int(r["mask"],16) for r in rows});n=len(profiles);allmask=(1<<n)-1
        masks=[sum((row>>j&1)<<i for i,row in enumerate(profiles)) for j in range(len(data["fingerprints"]))]
        pool=sorted({m for m in masks if 0<m<allmask})
        groups[group]=(n,pool,dict(release_rows=len(rows),profiles=n,root_fingerprints=len(masks),
                                  distinct_nonuniversal=len(pool),universal=masks.count(allmask)))
    return groups

def replay():
    groups=datasets();R=random.Random(604672);rows=[]
    for group,(n,pool,meta) in groups.items():
        for h in (4,8):
            for rep in range(4):
                rosters=[];draws=0
                for t in range(h):
                    while True:
                        m=R.sample(pool,4);draws+=1
                        if reduce(or_,m)==(1<<n)-1:break
                    rosters.append([(m,R.randrange(1,4)) for m in m])
                s=prune(rosters);bmax=sum(max(c for _,c in z) for z in s)
                for kind,b in (("limited",2*h),("full",bmax)):
                    joint=full_cover(n,s,b,4)
                    scores=[flow(n,s,windows(h,w),b,4) for w in (1,2,3)]
                    es=[joint["exact"]]+[x["exact"] for x in scores]
                    q=[float(F(x["exact"])) if x["exact"] is not None else x["score"] for x in [joint]+scores]
                    assert q[0]<=q[3]+1e-8 and q[3]<=q[2]+1e-8 and q[2]<=q[1]+1e-8
                    rows.append(dict(group=group,h=h,rep=rep,budget_kind=kind,budget=b,
                                     original_rosters=rosters,pruned_rosters=s,roster_draws=draws,
                                     cartesian=4**h,pruned_cartesian=int(np.prod(list(map(len,s)))),
                                     joint=joint,scope_results=scores))
    sym=[]
    for h in (4,8,16,32,64,100):
        for e in (1,2,4,10):
            a=exchangeable(h,2,e);bound,k=pair_bound(h,e)
            sym.append(dict(h=h,e=e,path=str(F(e,e+3)),all_pairs=a,bound=str(bound),minimizer=k))
    summary=[]
    by=defaultdict(list)
    for row in rows:by[row["group"],row["budget_kind"]].append(row)
    for (group,kind),z in by.items():
        vals=[[float(F(x["exact"])) if x["exact"] is not None else x["score"] for x in [r["joint"]]+r["scope_results"]] for r in z]
        vmax=[max(r["scope_results"][j]["vars"] for r in z) for j in range(3)]
        summary.append(dict(group=group,budget_kind=kind,rows=len(z),medians=[statistics.median(v[j] for v in vals) for j in range(4)],
                            strict_width1=sum(v[1]>v[0]+1e-8 for v in vals),strict_width2=sum(v[2]>v[0]+1e-8 for v in vals),
                            strict_width3=sum(v[3]>v[0]+1e-8 for v in vals),positive_joint=sum(v[0]>0 for v in vals),peak_vars=vmax,
                            exact_scopes=sum(r["exact"] is not None for a in z for r in a["scope_results"])))
    print(json.dumps(dict(seed=604672,dataset={k:v[2] for k,v in groups.items()},rows=rows,summary=summary,symmetric=sym),indent=2))
if __name__=="__main__":replay()
