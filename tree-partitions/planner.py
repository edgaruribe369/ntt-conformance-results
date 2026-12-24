# SPDX-License-Identifier: MIT
"""Exact homogeneous CMS group savings for cap <= 3 on a fixed rooted tree."""
from itertools import combinations
from functools import cache

def route(net,root,reverse=False):
    graph={v:set() for v in net["nodes"]}
    for a,b in net["edges"]:
        graph[a].add(b);graph[b].add(a)
    child={v:[] for v in graph}
    q=[root]; seen={root}
    for v in q:
        for w in sorted(graph[v],reverse=reverse):
            if w not in seen:
                seen.add(w);q.append(w);child[v].append(w)
    assert len(q)==len(graph)
    # one endpoint at each non-root graph node, on unit access twig
    for v in q[1:]:
        child[v].append(("u",v))
        child[("u",v)]=[]
    return child, {v:1 for v in child if v!=root}, {("u",v) for v in q[1:]}

def plan(child,weight,endpoints,root,F,cap=3):
    """Maximum savings, relative to separate views at each endpoint.

    F[k] > 0 exact size per group of size k; one endpoint at each marked leaf.
    Domains can be planned independently by passing the subset of endpoints
    permitted to disclose their key identifiers to each other.
    The root is never an endpoint. Integer nonnegative edge weights.
    """
    assert cap in [2,3] and len(F)>cap and all(x>0 for x in F[1:cap+1])
    assert all(F[k]>=F[k-1] for k in range(2,cap+1))
    assert root not in endpoints and not any(child[v] for v in endpoints)
    n={}
    def count(v):
        n[v]=int(v in endpoints)+sum(count(w) for w in child[v]);return n[v]
    count(root)
    zero=(0,0,0)
    gain2=2*F[1]-F[2];gain3=3*F[1]-F[3] if cap==3 else 0
    e2=F[1]-F[2];e3=F[1]-F[3] if cap==3 else 0
    ee3=2*F[1]-F[3] if cap==3 else 0
    peak=ops=0
    def add(t,x,value):
        if value>t.get(x,-float("inf")):t[x]=value
    def close(t,d,rem):
        # Closure with pair, 1+1 -> 2 in a triple, and 1+2 -> full triple.
        # Every move decreases number of fragments by at least one.
        nonlocal peak,ops
        by_count={}
        for x,val in t.items():by_count.setdefault(sum(x),{})[x]=val
        result={}
        for c in range(max(by_count,default=0),-1,-1):
            for (i,j,k),val in by_count.pop(c,{}).items():
                ops+=1
                if i+2*j+k<=rem:add(result,(i,j,k),val)
                if i>=2:add(by_count.setdefault(c-2,{}),(i-2,j,k),val+d*gain2)
                if j>=2:add(by_count.setdefault(c-1,{}),(i,j-2,k+1),val)
                if j and k:add(by_count.setdefault(c-2,{}),(i,j-1,k-1),val+d*gain3)
        peak=max(peak,len(result))
        return result
    def visit(v,d,N):
        nonlocal peak,ops
        t={zero:0}; processed=0
        if v in endpoints:
            t[(1,0,0)]=0
            if cap==3:t[(0,1,0)]=0
            processed=1
        for w in child[v]:
            if not n[w]:continue
            h=visit(w,d+weight[w],N)
            q={}
            for (a,b,c),val in t.items():
                for (x,y,z),val2 in h.items():
                    add(q,(a+x,b+y,c+z),val+val2);ops+=1
            processed+=n[w]
            t=close(q,d,N-processed)
        # charge pending group fragments on the incoming edge
        return {(i,j,k):val+(i*e2+j*e3+k*ee3)*weight[v]
                for (i,j,k),val in t.items() if i+2*j+k<=N-n[v]}
    best=0
    for w in child[root]:
        if n[w]:
            best+=visit(w,weight[w],n[w])[zero]
    return best,peak,ops

def oracle(child,weight,endpoints,root,F,cap):
    """Independent explicit partition recurrence on weighted path edge sets."""
    paths=[]
    def walk(v,p):
        if v in endpoints:paths.append(p)
        for w in child[v]:walk(w,p|{w})
    walk(root,set())
    n=len(paths); lenp=[sum(weight[w] for w in p) for p in paths]
    gains=[[] for _ in paths]
    for k in range(2,cap+1):
        for g in combinations(range(n),k):
            L=sum(weight[w] for w in set.union(*(paths[i] for i in g)))
            gain=sum(F[1]*lenp[i] for i in g)-F[k]*L
            if gain>0:gains[g[0]].append((sum(1<<i for i in g),gain))
    @cache
    def go(m):
        if not m:return 0
        i=(m&-m).bit_length()-1
        return max([go(m^(1<<i))]+[v+go(m^mask) for mask,v in gains[i] if mask&m==mask])
    x=go((1<<n)-1);go.cache_clear();return x

if __name__=="__main__":
    from random import Random
    r=Random(4482)
    for _ in range(200):
        child={i:[] for i in range(10)}
        for i in range(1,10):child[r.randrange(i)].append(i)
        endpoints={i for i in range(1,10) if not child[i]}
        weight={i:r.randint(0,8) for i in range(1,10)}
        A=r.randint(5,100);h=r.randint(1,30)
        F=[0,A+h,A+2*h+r.randint(0,3),A+3*h+3+r.randint(0,3)]
        for cap in [2,3]:
            x=plan(child,weight,endpoints,0,F,cap)[0]; y=oracle(child,weight,endpoints,0,F,cap)
            assert x==y,(child,weight,F,x,y)
    print("400 preliminary checks passed")
