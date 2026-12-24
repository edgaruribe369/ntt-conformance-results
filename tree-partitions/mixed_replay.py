# SPDX-License-Identifier: MIT
"""Small controlled heterogeneous composition replay, not operator policy data."""
import csv,json,sys
from pathlib import Path
from planner import route,plan
from mixed import plan as exact,oracle
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path("../tree-views")
size={(int(p),int(u),int(v)):int(f) for p,u,v,h,a,f in list(csv.reader(open(ROOT/"sizes.csv")))[1:]}
print("map,root,payload,split_type_savings,mixed_savings,mixed_groups,verified")
for src in sorted((ROOT/"data").glob("*.json")):
    net=json.loads(src.read_text());r=net["nodes"][0]
    ch,w,en=route(net,r)
    # Eight endpoints, chosen by increasing map identifier (excluding root).
    typ={v:i%2 for i,v in enumerate(sorted(en)[:8])}
    for p in (4096,63000):
        F={(u,v):size[p,u,v] for u in range(4) for v in range(4-u) if u+v}
        val,groups=exact(ch,w,typ,r,F);opt,check=oracle(ch,w,typ,r,F)
        split=sum(plan(ch,w,{i for i in typ if typ[i]==t},r,[0]+[F[k,0] if t==0 else F[0,k] for k in (1,2,3)])[0]
                  for t in (0,1))
        assert val==opt==check(groups) and val>=split
        mixed=sum(len({typ[i] for i in g})>1 for g in groups)
        print(src.stem,r,p,split,val,mixed,True,sep=",",flush=True)
