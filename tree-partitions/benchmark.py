# SPDX-License-Identifier: MIT
"""Wall-clock comparison of eight separate Python solves and one C++ batch."""
import csv,json,sys,subprocess,time,statistics,platform
from pathlib import Path
from planner import route,plan
ROOT=Path(sys.argv[2]) if len(sys.argv)>2 else Path("../tree-views")
data={(int(a),int(u),int(v)):int(t) for a,u,v,h,c,t in list(csv.reader(open(ROOT/"sizes.csv")))[1:]}
profiles=[(k,p) for k in [768,1024] for p in [512,4096,16384,63000]]
sizes=[[data[p,j,0] if k==768 else data[p,0,j] for j in range(1,4)] for k,p in profiles]
# Fixed roots of differently sized maps, plus one high-state example
rows=list(csv.DictReader(open("replay.csv")))
worst=max(rows,key=lambda x:int(x["operations"]))
cases=[("Abilene",0),("Geant2012",0),("Esnet",0),(worst["map"],int(worst["root"]))]
for m,r in dict.fromkeys(cases):
    net=json.loads((ROOT/"data"/(m+".json")).read_text())
    child,w,ends=route(net,r)
    q=[r];parent={r:-1}
    for v in q:
        for u in child[v]:parent[u]=q.index(v);q.append(u)
    inp="1\n"+"\n".join([f"{len(q)} 0"]+[f"{parent[v]} {w.get(v,0)} {int(v in ends)}" for v in q]
                           +[" ".join(map(str,f)) for f in sizes])+"\n"
    pyruns=[];cppruns=[]
    for _ in range(3):
        t=time.perf_counter()
        py=[plan(child,w,ends,r,[0]+f,3)[0] for f in sizes]
        pyruns.append(time.perf_counter()-t)
        t=time.perf_counter()
        cpp=list(map(int,subprocess.check_output([sys.argv[1]],input=inp,text=True).split()))[:8]
        cppruns.append(time.perf_counter()-t)
        assert py==cpp
    print(m,r,len(ends),f"python_s={statistics.median(pyruns):.6f}",
          f"cpp_s={statistics.median(cppruns):.6f}",
          f"ratio={statistics.median(pyruns)/statistics.median(cppruns):.2f}",flush=True)
