# SPDX-License-Identifier: MIT
"""Replay exact cap-three planner against exact previous cap-two results.

Original topology/measurement artifacts read from previous public tree-views.
No network calls; write outputs in current directory only.
"""
from planner import plan, route
import csv,json,sys,time
from pathlib import Path
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path("../tree-views")
s={(int(a),int(u),int(v)):int(t) for a,u,v,h,c,t in list(csv.reader(open(ROOT/"sizes.csv")))[1:]}
prior={(m,int(r),int(t),int(k),int(p)):(int(b),int(q),int(c) if c else None)
       for m,r,t,k,p,b,q,c in list(csv.reader(open(ROOT/"runs.csv")))[1:]}
print("map,root,tie,kem,payload,n,solo,pair,savings3,peak,operations",flush=True)
for src in sorted((ROOT/"data").glob("*.json")):
    net=json.loads(src.read_text())
    for root in net["nodes"]:
        child,w,ends=route(net,root)
        for kem in [768,1024]:
            for payload in [512,4096,16384,63000]:
                F=[0]+[s[(payload,j,0) if kem==768 else (payload,0,j)] for j in range(1,4)]
                solo,pair,cap4=prior[(src.stem,root,0,kem,payload)]
                ans,peak,ops=plan(child,w,ends,root,F,3)
                assert plan(child,w,ends,root,F,2)[0]==pair
                assert ans>=pair and (cap4 is None or ans<=cap4)
                print(src.stem,root,0,kem,payload,len(ends),solo,pair,ans,peak,ops,sep=",",flush=True)
