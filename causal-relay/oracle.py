# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent physical recurrence, linear-program oracle and graph baseline."""
from collections import defaultdict, deque
from math import ceil


def brute(paths, messages, base, kinds, K):
    """Enumerate choices directly in the physical simulator, with memoization.

    At each observation partition, every compatible physical history must
    admit the same current split. Future partitions can choose independently.
    """
    from functools import lru_cache
    cap=tuple(b+K for b in base)
    T=len(paths[0])

    @lru_cache(None)
    def stage(t, source):
        if t==T:return True
        groups=defaultdict(list)
        for i,stock in source:
            st=paths[i][t]
            groups[st.demand,st.bounds(),messages[i][t]].append(
                (i,tuple(min(c,s+r) for c,s,r in zip(cap,stock,st.receipt))))
        for (d,(lo,hi),_),grp in groups.items():
            for x in range(lo,hi+1):
                debit=tuple(x if k=='A' else d-x if k=='B' else d for k in kinds)
                if any(any(s<z for s,z in zip(stock,debit)) for _,stock in grp):
                    continue
                rest=tuple((i,tuple(s-z for s,z in zip(stock,debit))) for i,stock in grp)
                if stage(t+1,rest):break
            else:return False
        return True
    return stage(0,tuple((i,cap) for i in range(len(paths))))


def lp_minimum(paths,messages,base,kinds):
    """Independent continuous-stock LP, duplicated physical state per scenario.

    An x variable is shared by identical observed prefixes. Inventory can
    discard freely. The graph's integral feasibility theorem implies that
    ceiling the continuous capacity optimum yields the integer optimum.
    """
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    L=len(base)
    T=len(paths[0])
    rows=[]; cols=[]; vals=[]; rhs=[]
    # column 0 is common reserve increment K. No discard transformations.
    bounds=[(0,None)]
    variables={}
    def var(b):
        col=len(bounds);bounds.append(b);return col
    def row(terms,b):
        i=len(rhs);rhs.append(b)
        for j,v in terms:
            rows.append(i);cols.append(j);vals.append(v)
    for path,obs in zip(paths,messages):
        history=()
        prev=[None]*L
        for st,msg in zip(path,obs):
            lo,hi=st.bounds()
            history+=((st.demand,lo,hi,msg),)
            if history not in variables:variables[history]=var((lo,hi))
            x=variables[history]
            nxt=[]
            for e,(b,k,g) in enumerate(zip(base,kinds,st.receipt)):
                s=var((0,None));nxt.append(s)
                c=1 if k=='A' else -1 if k=='B' else 0
                offset=0 if k=='A' else st.demand
                # post stock + debit <= full capacity
                row([(s,1),(x,c),(0,-1)],b-offset)
                # post stock + debit <= previous stock + receipt
                if prev[e] is not None:
                    row([(s,1),(x,c),(prev[e],-1)],g-offset)
                else:
                    row([(s,1),(x,c),(0,-1)],b+g-offset)
            prev=nxt
    c=np.zeros(len(bounds));c[0]=1
    mat=coo_matrix((np.array(vals,dtype=float),(rows,cols)),shape=(len(rhs),len(bounds))).tocsr()
    res=linprog(c,A_ub=mat,b_ub=np.array(rhs),bounds=bounds,method='highs')
    assert res.success,res.message
    return max(0,ceil(res.fun-1e-7)),float(res.fun)


def bellman_ford(graph,K,queue=True):
    """Generic whole-graph relaxation using exact integers (independent solver).

    The queue fast path uses a conservative work cap and falls back to
    full Bellman-Ford if the cap is hit or a path-depth alarm fires.
    """
    n=len(graph.names)
    w=[e.intercept+e.coefficient*K for e in graph.edges]
    edges=graph.edges
    scans=0
    depth=[0]*n
    distance=[0]*n
    if queue:
        adj=[[] for _ in range(n)]
        for i,e in enumerate(edges):adj[e.src].append(i)
        q=deque(range(n))
        queued=[True]*n
        alarm=False
        while q and scans<n*len(edges):
            u=q.popleft();queued[u]=False
            for i in adj[u]:
                scans+=1
                e=edges[i];v=e.dst
                if distance[u]+w[i]<distance[v]:
                    distance[v]=distance[u]+w[i]
                    depth[v]=depth[u]+1
                    if depth[v]>=n:
                        alarm=True
                        break
                    if not queued[v]:
                        if q and distance[v]<distance[q[0]]:q.appendleft(v)
                        else:q.append(v)
                        queued[v]=True
            if alarm:break
        if not q and not alarm:
            assert all(distance[e.dst]<=distance[e.src]+w[i] for i,e in enumerate(edges))
            return True,scans
    distance=[0]*n
    for _ in range(n):
        changed=False
        for i,e in enumerate(edges):
            scans+=1
            if distance[e.src]+w[i]<distance[e.dst]:
                distance[e.dst]=distance[e.src]+w[i];changed=True
        if not changed:return True,scans
    return False,scans
