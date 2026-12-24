# SPDX-License-Identifier: MIT
"""Independent MILP on all feasible pair/triple columns for selected roots."""
import csv,json,sys
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

def solve(child,root,weight,F,types=None):
    # Independent explicit path-set accounting and sparse set packing.
    paths=[]
    q=[(root,frozenset())]
    while q:
        v,p=q.pop()
        if isinstance(v,tuple):
            paths.append(p)
        for w in child[v]:q.append((w,p|{w}))
    gain=[];row=[];col=[]
    c1=[sum(weight[w] for w in p)*F[1] for p in paths]
    for k in (2,3):
        for g in combinations(range(len(paths)),k):
            d=sum(c1[i] for i in g)-F[k]*sum(weight[w] for w in frozenset.union(*(paths[i] for i in g)))
            if d>0:
                row.extend(g);col.extend([len(gain)]*k);gain.append(d)
    if not gain:return 0,0,0,0
    a=csc_matrix((np.ones(len(row)),(row,col)),shape=(len(paths),len(gain)))
    r=milp(-np.array(gain,dtype=float),integrality=np.ones(len(gain)),
           constraints=LinearConstraint(a,lb=0,ub=1),bounds=Bounds(0,1),
           options={'mip_rel_gap':0.,'time_limit':5.})
    if r.status not in (0,1):raise RuntimeError(r.message)
    if r.x is None:return r.status,0,None,len(gain)
    assert np.max(abs(r.x-np.rint(r.x)))<1e-6
    chosen=np.rint(r.x).astype(int)
    assert np.max(a@chosen)<=1
    val=int(np.array(gain,dtype=np.int64)@chosen)
    assert abs(val+r.fun)<1e-4
    upper = None if r.mip_dual_bound is None else round(-r.mip_dual_bound+1e-5,6)
    if r.status==0:assert abs(val+r.mip_dual_bound)<1e-4
    return r.status,val,upper,len(gain)

def route(net,root):
    # Independent shortest path tree by BFS on sorted adjacency.
    graph={v:[] for v in net["nodes"]}
    for a,b in net["edges"]:graph[a].append(b);graph[b].append(a)
    q=[root];prev={root:None};child={v:[] for v in graph}
    for v in q:
        for u in sorted(graph[v]):
            if u not in prev:
                prev[u]=v;child[v].append(u);q.append(u)
    for u in q[1:]:child[u].append(("end",u));child["end",u]=[]
    return child,{u:1 for u in child if u!=root}

def main():
    rootpath=Path(sys.argv[1]) if len(sys.argv)>1 else Path("../tree-views")
    s={(int(a),int(u),int(v)):int(t) for a,u,v,h,c,t in list(csv.reader(open(rootpath/"sizes.csv")))[1:]}
    measured={(i,j,k,l):(int(a),int(p),int(o)) for i,j,t,k,l,n,a,p,o,peak,ops in list(csv.reader(open("replay.csv")))[1:]}
    print("map,root,kem,payload,exact_dp,milp_status,lower,upper,milp_positive_columns",flush=True)
    cnt=0
    for src in sorted((rootpath/"data").glob("*.json")):
        net=json.loads(src.read_text())
        root=net["nodes"][0]
        child,w=route(net,root)
        for kem in [768,1024]:
            for load in [4096,63000]:
                F=[0]+[s[load,j,0] if kem==768 else s[load,0,j] for j in range(1,4)]
                status,lo,hi,cols=solve(child,root,w,F)
                if (src.stem,str(root),str(kem),str(load)) in measured:
                    actual=measured[src.stem,str(root),str(kem),str(load)][2]
                    assert lo<=actual and (hi is None or actual<=hi+1e-4)
                    if status==0:assert actual==lo
                else:
                    raise RuntimeError("Missing replay row, wait until completed")
                print(src.stem,root,kem,load,actual,status,lo,hi,cols,sep=",",flush=True);cnt+=1
    assert cnt==36
if __name__=="__main__":main()
