# SPDX-License-Identifier: MIT
"""Materialize and verify a compact optimality certificate for one replay."""
from study import workload
from plan import plan,edges_for,shortest,replay,Edge
from collections import defaultdict,deque
import argparse,json

def case():
    b=workload(9,False); W=5; h=22; B=2**(h+1); K=16
    t=list(range(b[-1][0]+W+1))
    return b,t,W,K,B,h

def generate():
    b,t,W,K,B,h=case()
    E=edges_for(b,t,W,K,B,None,h); y,cyc=shortest(len(t),E)
    assert y is not None
    alloc=[z for i,z in enumerate(t) if y[i+1]>y[i]]
    adj=defaultdict(list)
    for e in E:
        if y[e.dst]-y[e.src]==e.bound: adj[e.src].append(e)
    # Find an n -> 0 path of tight differences to certify min total.
    n=len(t); q=deque([n]); prev={n:None}
    while q and 0 not in prev:
        u=q.popleft()
        for e in adj[u]:
            if e.dst not in prev:
                prev[e.dst]=e;q.append(e.dst)
    v=0;path=[]
    while v!=n:
        e=prev[v];path.append(e);v=e.src
    path.reverse()
    _,cycle=plan(b,t,W,K-1,B,None,h)
    assert cycle is not None
    return dict(allocation_times=alloc,states=y,min_count_path=path,lower_cap_cycle=cycle)

def verify(data):
    b,t,W,K,B,h=case()
    E=set(edges_for(b,t,W,K,B,None,h)); low=set(edges_for(b,t,W,K-1,B,None,h))
    path=[Edge(*e) for e in data['min_count_path']]
    cycle=[Edge(*e) for e in data['lower_cap_cycle']]
    alloc=data['allocation_times']; y=data['states']; n=len(t)
    assert len(y)==n+1 and y[0]==0
    assert all(z in (0,1) for z in (y[i+1]-y[i] for i in range(n)))
    assert alloc==[z for i,z in enumerate(t) if y[i+1]>y[i]]
    assert all(y[e.dst]-y[e.src]<=e.bound for e in E)
    assert replay(b,alloc,W,K,B,None,h)[0]
    assert all(e in E for e in path)
    assert path[0].src==n and path[-1].dst==0
    assert all(e.dst==f.src for e,f in zip(path,path[1:]))
    assert sum(e.bound for e in path)==-len(alloc)
    assert all(e in low for e in cycle)
    assert all(e.dst==f.src for e,f in zip(cycle,cycle[1:]+cycle[:1]))
    assert sum(e.bound for e in cycle)<0
    print("certificate: K=16 feasible, K=15 infeasible, 240 minimum allocations verified",
          "path edges",len(path),"cycle edges",len(cycle))
    assert len(alloc)==240

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--generate',action='store_true');o=a.parse_args()
    if o.generate:
        with open('witness.json','w') as f: json.dump(generate(),f,separators=(',',':'))
    with open('witness.json') as f: verify(json.load(f))
