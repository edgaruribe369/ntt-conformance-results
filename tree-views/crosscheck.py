# SPDX-License-Identifier: MIT
"""Optional independent optimization check. Pass the pinned GraphML directory.
Default sample covers 4 KiB and the first root. Add --wide to sample the
first, middle and last root across payloads and all stored cap-four results.
"""
import sys
import csv, json, hashlib
from pathlib import Path
from itertools import product, combinations
from xml.dom.minidom import parseString
from scipy.sparse.csgraph import shortest_path
from scipy.optimize import milp, LinearConstraint, Bounds
import numpy as np
p=Path(__file__).resolve().parent
wide='--wide' in sys.argv[2:]
rows=list(csv.reader((p/'runs.csv').open()))[1:]
tests={(name,int(root),int(rev),int(kem),int(n)):(int(a),int(b),c) for name,root,rev,kem,n,a,b,c in rows}
assert len(tests)==len(rows)
size={(int(n),int(u),int(v)):int(total) for n,u,v,h,a,total in list(csv.reader((p/'sizes.csv').open()))[1:]}
lengths={n for n,u,v in size}
c1=c2=c4=0
def solve(paths,F,k):
    cols=[]
    scores=[]
    for l in range(2,k+1):
        for g in combinations(range(len(paths)),l):
            score=F[0]*sum(len(paths[i]) for i in g)-F[l-1]*len(set.union(*(paths[i] for i in g)))
            if score>0:
                scores.append(score)
                cols.append(g)
    if not scores: return 0
    a=np.zeros((len(paths),len(scores)))
    for j,g in enumerate(cols):
        a[list(g),j]=1
    opt=milp(-np.array(scores),integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(a,0,1),options={'mip_rel_gap':0})
    assert opt.success and abs(opt.fun-round(opt.fun))<1e-4
    return round(-opt.fun)

for source in sorted((p/'data').glob('*.json')):
    m=Path(sys.argv[1])/(source.stem+'.graphml')
    name=m.stem
    graph=parseString(m.read_bytes())
    nodes=sorted(int(n.getAttribute('id')) for n in graph.getElementsByTagNameNS('*','node'))
    edges=[(int(e.getAttribute('source')),int(e.getAttribute('target'))) for e in graph.getElementsByTagNameNS('*','edge')]
    clean=sorted({tuple(sorted((i,j))) for i,j in edges if i!=j})
    print(name,len(nodes),len(edges),len(clean),graph.getElementsByTagNameNS('*','graph')[0].getAttribute('edgedefault'),flush=True)
    assert dict(nodes=nodes,edges=list(map(list,clean)),source_sha256=hashlib.sha256(m.read_bytes()).hexdigest())==json.loads((p/'data'/(name+'.json')).read_text())
    adj=np.zeros((len(nodes),len(nodes)))
    for i,j in edges:
        adj[nodes.index(i),nodes.index(j)]=1
        adj[nodes.index(j),nodes.index(i)]=1
    dist=shortest_path(adj,directed=False,unweighted=True)
    assert np.isfinite(dist).all()
    for r,rev in product(range(len(nodes)),(0,1)):
        paths=[]
        for target in range(len(nodes)):
            if target==r:continue
            at=r
            path={('last',target)}
            while at!=target:
                nxt=(max if rev else min)(t for t in np.flatnonzero(adj[at]) if dist[t,target]==dist[at,target]-1)
                path.add((at,nxt))
                at=nxt
            paths.append(path)
        for kem,n in product((768,1024),lengths):
            a,b,c=tests.pop((name,nodes[r],rev,kem,n))
            F=[size[n,k,0] if kem==768 else size[n,0,k] for k in range(1,5)]
            assert a==F[0]*(int(dist[r].sum())+len(nodes)-1)
            c1+=1
            sample=(r in {0,len(nodes)//2,len(nodes)-1} or c) if wide else r==0 and n==4096
            if sample:
                assert solve(paths,F,2)==b
                c2+=1
            assert bool(c)==bool(len(nodes)<=13 and rev==0)
            if c and sample:
                assert solve(paths,F,4)==int(c)
                c4+=1
    print('cumulative', c1,c2,c4,flush=True)
assert tests=={}
