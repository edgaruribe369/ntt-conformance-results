# SPDX-License-Identifier: MIT
"""Reference type-count planner, with a witness for small instances.

Positive exact group costs may depend on a fixed vector of recipient types.
The permissible compositions are the keys of F, including singleton types.
This implementation does not rely on monotone sizes or splitting at the root.
"""
from itertools import combinations, product
from functools import cache

def plan(child,weight,types,root,F):
    K=len(next(iter(F)))
    z=(0,)*K
    es=[tuple(int(i==j) for j in range(K)) for i in range(K)]
    assert all(e in F for e in es)
    assert all(len(t)==K and sum(t)>=1 and F[t]>0 for t in F)
    assert all(v!=root and not child[v] for v in types)
    slots=[(t,p) for t in F for p in product(*(range(x+1) for x in t)) if p!=z and p!=t]
    ix={v:i for i,v in enumerate(slots)}
    zero=tuple(() for _ in slots)
    # A state carries concrete fragments as witnesses. Only their counts
    # are memoization keys, since endpoints of one type are interchangeable
    # in future transitions; already accounted internal costs are immutable.
    def key(frags):return tuple(map(len,frags))
    def best(table,frags,val,closed):
        k=key(frags)
        if k not in table or val>table[k][0]:table[k]=(val,frags,closed)
    def addv(a,b):return tuple(x+y for x,y in zip(a,b))
    def subv(a,b):return tuple(x-y for x,y in zip(a,b))
    def leq(a,b):return all(x<=y for x,y in zip(a,b))
    def local(v):
        p=es[types[v]]
        table={}
        best(table,zero,0,((v,),))
        for i,(t,q) in enumerate(slots):
            if q==p:
                a=list(zero);a[i]=((v,),)
                best(table,tuple(a),0,())
        return table,p
    def closure(table,d,remaining):
        layers={}
        for k,obj in table.items():layers.setdefault(sum(k),{})[k]=obj
        ans={}
        for l in range(max(layers,default=0),-1,-1):
            for x,(val,f,c) in layers.pop(l,{}).items():
                need=tuple(sum(x[i]*(t[j]-p[j]) for i,(t,p) in enumerate(slots))
                           for j in range(K))
                if leq(need,remaining):best(ans,f,val,c)
                for i,(t,p) in enumerate(slots):
                    if not f[i]:continue
                    for j in range(i,len(slots)):
                        q,r=slots[j]
                        if q!=t or len(f[j])<(2 if i==j else 1):continue
                        newp=addv(p,r)
                        if not leq(newp,t):continue
                        g=list(map(list,f))
                        members=tuple(g[i].pop())+tuple(g[j].pop())
                        closed=c;value=val
                        if newp==t:
                            closed=closed+(members,)
                            value+=d*(sum(t[a]*F[es[a]] for a in range(K))-F[t])
                            l2=l-2
                        else:
                            g[ix[t,newp]].append(members)
                            l2=l-1
                        best(layers.setdefault(l2,{}),tuple(map(tuple,g)),value,closed)
        return ans
    N=tuple(sum(t==j for t in types.values()) for j in range(K))
    def rec(v,d):
        table,used=local(v) if v in types else ({key(zero):(0,zero,())},z)
        for w in child[v]:
            rt,ru=rec(w,d+weight[w])
            used=addv(used,ru)
            joint={}
            for x,f,c in table.values():
                for y,g,h in rt.values():
                    best(joint,tuple(a+b for a,b in zip(f,g)),x+y,c+h)
            table=closure(joint,d,subv(N,used))
        ww=weight.get(v,0)
        rem=subv(N,used)
        out={}
        for k,(val,f,c) in table.items():
            need=tuple(sum(k[i]*(t[j]-p[j]) for i,(t,p) in enumerate(slots))
                       for j in range(K))
            if not leq(need,rem):continue
            edge=sum(k[i]*(sum(p[a]*F[es[a]] for a in range(K))-F[t])
                     for i,(t,p) in enumerate(slots))
            best(out,f,val+edge*ww,c)
        return out,used
    result=rec(root,0)[0][key(zero)]
    return result[0],result[2]

def oracle(child,weight,types,root,F):
    K=len(next(iter(F)))
    es=[tuple(int(i==j) for j in range(K)) for i in range(K)]
    paths={}
    def visit(v,p):
        if v in types:paths[v]=p
        for w in child[v]:visit(w,p|{w})
    visit(root,set())
    def value(g):
        t=tuple(sum(types[v]==j for v in g) for j in range(K))
        if t not in F:return None
        return (sum(F[es[types[v]]]*sum(weight[w] for w in paths[v]) for v in g)
                -F[t]*sum(weight[w] for w in set.union(*(paths[v] for v in g))))
    def witness(groups):
        assert len([v for g in groups for v in g])==len(types)
        assert {v for g in groups for v in g}==set(types)
        return sum(value(g) for g in groups)
    @cache
    def solve(left):
        if not left:return 0
        return max(v+solve(tuple(i for i in left if i not in g))
            for k in range(1,min(len(left),max(map(sum,F)))+1)
            for rest in combinations(left[1:],k-1)
            for g in [(left[0],)+rest]
            for v in [value(g)] if v is not None)
    opt=solve(tuple(types))
    solve.cache_clear()
    return opt,witness
