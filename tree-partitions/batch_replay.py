# SPDX-License-Identifier: MIT
"""Batched cap-three replay, eight measured profiles per tree.
Usage: python -B batch_replay.py EXECUTABLE [tree-views-path]
"""
import csv,json,sys,subprocess
from pathlib import Path
from planner import route,plan
ROOT=Path(sys.argv[2]) if len(sys.argv)>2 else Path("../tree-views")
s={(int(a),int(u),int(v)):int(t) for a,u,v,h,c,t in list(csv.reader(open(ROOT/"sizes.csv")))[1:]}
prior={(m,int(r),int(t),int(k),int(p)):(int(b),int(q),int(c) if c else None)
       for m,r,t,k,p,b,q,c in list(csv.reader(open(ROOT/"runs.csv")))[1:]}
cases=[];tags=[]
profiles=[(kem,p) for kem in [768,1024] for p in [512,4096,16384,63000]]
for src in sorted((ROOT/"data").glob("*.json")):
    net=json.loads(src.read_text())
    for root in net["nodes"]:
        child,w,ends=route(net,root)
        # Preserve the same child order used in the reference Python solver.
        q=[root];parent={root:-1}
        for v in q:
            for u in child[v]:
                parent[u]=q.index(v);q.append(u)
        case=[f"{len(q)} 0"]+[f"{parent[v]} {w.get(v,0)} {int(v in ends)}" for v in q]
        sizes=[]
        for kem,p in profiles:
            F=[s[p,j,0] if kem==768 else s[p,0,j] for j in range(1,4)]
            case.append(" ".join(map(str,F)));sizes.append(F)
        cases.append("\n".join(case))
        tags.append((src.stem,root,len(ends),child,w,ends,sizes))
result=subprocess.check_output([sys.argv[1]],input=str(len(cases))+"\n"+"\n".join(cases)+"\n",text=True)
rows=[list(map(int,l.split())) for l in result.splitlines()]
assert len(rows)==len(cases)==322
print("map,root,tie,kem,payload,n,solo,pair,savings3,peak,operations")
for (m,r,n,child,w,ends,sizes),line in zip(tags,rows):
    peak,ops=line[-2:];assert len(line)==10
    for (kem,p),F,ans in zip(profiles,sizes,line):
        solo,pair,cap4=prior[m,r,0,kem,p]
        # Compare the separate pair-planner on every row.
        assert plan(child,w,ends,r,[0]+F,2)[0]==pair
        assert ans>=pair and (cap4 is None or ans<=cap4)
        print(m,r,0,kem,p,n,solo,pair,ans,peak,ops,sep=",")
