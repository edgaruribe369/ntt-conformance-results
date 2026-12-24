# SPDX-License-Identifier: MIT
"""Exact offline planner for interval requests at two proof-depth limits."""
from collections import defaultdict
from heapq import heappush, heappop

def counts(jobs,T):
    # Number of windows wholly contained in [a,b].
    tab=[[0]*T for _ in range(T)]
    for l,r,k in jobs:
        assert 0<=l<=r<T
        tab[l][r]+=1
    for l in reversed(range(T)):
        for r in range(T):
            if l+1<T: tab[l][r]+=tab[l+1][r]
    for l in range(T):
        for r in range(1,T): tab[l][r]+=tab[l][r-1]
    return tab

def feasible(jobs,c,b,a=1,explain=False):
    """a strict-depth cells per token; b flexible leaves per free cell."""
    c=[v*a for v in c]; T=len(c); assert a>=1 and b>=1 and all(k>=0 for k in c)
    L=counts([j for j in jobs if j[2]],T)
    S=counts([j for j in jobs if not j[2]],T)
    C=[0]
    for v in c:C.append(C[-1]+v)
    # x means number of capacity units available for strict jobs. Upper/lower
    # constraints on prefixes. Floyd/Bellman-Ford could also solve this graph.
    edges=[]
    for a in range(T):
        edges.extend([(a,a+1,c[a]),(a+1,a,0)])
        for z in range(a,T):
            low=L[a][z]
            high=C[z+1]-C[a]-(S[a][z]+b-1)//b
            if low>high:
                return [(a,z+1,high),(z+1,a,-low)] if explain else None
            if low>0:edges.append((z+1,a,-low))
            if high<C[z+1]-C[a]:edges.append((a,z+1,high))
    dist=[0]*(T+1);pred=[None]*(T+1)
    for _ in range(T+1):
        changed=False
        for u,v,w in edges:
            if dist[v]>dist[u]+w:
                dist[v]=dist[u]+w;changed=True;pred[v]=(u,v,w);last=v
        if not changed:
            x=[dist[i+1]-dist[i] for i in range(T)]
            assert all(0<=a<=v for a,v in zip(x,c))
            return None if explain else x
    if explain:
        for _ in range(T+1):last=pred[last][0]
        cycle=[];start=last
        while not cycle or last!=start:
            edge=pred[last];cycle.append(edge);last=edge[0]
        cycle.reverse()
        assert sum(e[2] for e in cycle)<0
        return cycle
    return None

def assign(jobs,c):
    T=len(c); queued=defaultdict(list)
    for i,(l,r,k) in enumerate(jobs):queued[l].append((r,i))
    heap=[];out=[None]*len(jobs)
    for t,n in enumerate(c):
        for item in queued[t]:heappush(heap,item)
        for _ in range(min(n,len(heap))):
            d,i=heappop(heap)
            if d<t: return None
            out[i]=t
        if heap and heap[0][0]<=t:return None
    return out if all(t is not None for t in out) else None

def plan(jobs,c,b,a=1):
    x=feasible(jobs,c,b,a)
    if x is None:return None
    groups=[[j for j in jobs if bool(j[2])==m] for m in (True,False)]
    strict=assign(groups[0],x);d=assign(groups[1],[(v*a-y)*b for v,y in zip(c,x)])
    assert strict is not None and d is not None
    batches=[[] for _ in c]
    for j,t in zip(groups[0],strict):batches[t].append([j])
    pending=defaultdict(list)
    for j,t in zip(groups[1],d):pending[t].append(j)
    for t,arr in pending.items():
        for i in range(0,len(arr),b):batches[t].append(arr[i:i+b])
    tokens=[[cells[i:i+a] for i in range(0,len(cells),a)] for cells in batches]
    assert all(len(g)<=cap for g,cap in zip(tokens,c))
    return tokens

def min_peak(jobs,T,b,a=1):
    lo=-1; hi=max(len(jobs),1)
    while hi-lo>1:
        m=(lo+hi)//2
        if feasible(jobs,[m]*T,b,a) is None:lo=m
        else:hi=m
    return hi
