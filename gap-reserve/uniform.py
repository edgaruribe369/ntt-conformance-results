# SPDX-License-Identifier: MIT
"""Direct checks for k recharges and k+1 withdrawals. Python 3.10+, no dependencies.

The integer oracle plays every legal service choice against all recharge vectors.
The independent LP optimizes free real-valued capacities on a scenario tree. No
symmetry or common service fractions are assumed. Version 1 uses pure receipts
and their half-grid convex combinations as finite test cases.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


def compositions(total,n):
    if n==1:
        yield (total,)
    else:
        for x in range(total+1):
            for y in compositions(total-x,n-1):
                yield (x,)+y


def values(m,s,k):
    z=F(m-s,m)
    return 1+sum(z**ell for ell in range(1,k+1)),F(m*(k+1),m+k*s),(1-z**k)/s


def game(cap,q,receipts,k):
    """All integer trajectories. Return causal then anticipatory feasibility."""
    @lru_cache(None)
    def serve(stock):
        return [tuple(a-b for a,b in zip(stock,use)) for use in compositions(q,len(cap))
                if all(a>=b for a,b in zip(stock,use))]

    def advance(post,r):
        return tuple(min(c,a+b) for c,a,b in zip(cap,post,r))

    @lru_cache(None)
    def causal(stock,left):
        if not left:
            return sum(stock)>=q
        return any(all(causal(advance(post,r),left-1) for r in receipts)
                   for post in serve(stock))

    @lru_cache(None)
    def offline(stock,seq):
        if not seq:
            return sum(stock)>=q
        return any(offline(advance(post,seq[0]),seq[1:]) for post in serve(stock))

    result=(causal(cap,k),all(offline(cap,seq) for seq in product(receipts,repeat=k)))
    causal.cache_clear()
    offline.cache_clear()
    serve.cache_clear()
    return result


def integer_checks(stats):
    # q fragments per unit. Causal optimal total and pre-recharge headroom are integral in these units.
    settings=[(1,1,2,1),(2,1,0,2),(2,1,1,6),(2,1,2,4),(2,1,3,8),
              (2,2,2,2),(3,1,1,12),(3,2,1,6),(3,3,2,3),(4,2,2,8)]
    for m,s,k,q in settings:
        on,off,h=values(m,s,k)
        assert q%s==0 and (q*on).denominator==1 and (q*h).denominator==1
        receipts=[r for r in compositions(q,m) if max(r)==q//s and all(x in (0,q//s) for x in r)]
        found_on=found_off=False
        for total in range(int(q*on)+1):
            for cap in compositions(total,m):
                feasible,clairvoyant=game(cap,q,receipts,k)
                stats['integer splits']+=1
                assert not feasible or clairvoyant
                if total<q*on:
                    assert not feasible
                else:
                    assert feasible==(min(cap)>=q*h)
                    found_on|=feasible
                    stats['splits at causal minimum']+=1
                    if feasible and min(cap)!=max(cap):
                        stats['unequal causal optima']+=1
                if total<q*off:
                    assert not clairvoyant
                elif total==q*off:
                    assert clairvoyant==(k==0 or min(cap)==max(cap))
                    found_off|=clairvoyant
        assert found_on
        if (q*off/m).denominator==1:
            assert found_off
        stats['integer settings']+=1


def sparse_lp(cost,rows):
    """Max c*x, Ax<=b, x>=0, b>=0. Sparse rational dictionary, Bland's rule."""
    n=len(cost)
    basis=list(range(n,n+len(rows)))
    rhs=[F(b) for _,b in rows]+[F(0)]
    table=[{i:-F(x) for i,x in r.items() if x} for r,_ in rows]
    table.append({i:F(x) for i,x in enumerate(cost) if x})
    while True:
        col=min((i for i,x in table[-1].items() if x>0),default=None)
        if col is None:
            break
        _,label,pos=min((rhs[j]/-r[col],basis[j],j)
                        for j,r in enumerate(table[:-1]) if r.get(col,0)<0)
        pivot=table[pos]
        factor=-1/pivot.pop(col)
        pivot[label]=F(-1)
        pivot={j:factor*x for j,x in pivot.items()}
        table[pos]=pivot
        basis[pos]=col
        rhs[pos]*=factor
        for j,r in enumerate(table):
            x=r.pop(col,None)
            if x is None:
                continue
            rhs[j]+=x*rhs[pos]
            for i,y in pivot.items():
                z=r.get(i,0)+x*y
                if z:
                    r[i]=z
                else:
                    r.pop(i,None)
    # Check both sides of the original program with exact arithmetic.
    x=[F(0)]*n
    for i,j in enumerate(basis):
        if j<n:
            x[j]=rhs[i]
    y=[-table[-1].get(n+j,0) for j in range(len(rows))]
    assert min(x+y)>=0
    dual=[F(0)]*n
    for j,(r,b) in enumerate(rows):
        assert sum(v*x[i] for i,v in r.items())<=b
        for i,v in r.items():
            dual[i]+=y[j]*v
    assert all(a>=b for a,b in zip(dual,cost))
    assert sum(a*b for a,b in zip(x,cost))==rhs[-1]==sum(v*b for v,(_,b) in zip(y,rows))
    return rhs[-1],y


def scenario(m,s,k,subdiv,causal):
    """Dual of minimum total capacity LP. Stock p and consumption x obey
       sum_i x[v,i]>=1, x[v,i]+p[v,i]<=b[i], and at nonroot nodes
       x[v,i]+p[v,i]<=p[parent,i]+a[v,i]. All variables nonnegative.
       Permitting disposal does not change feasibility by monotonicity.
    """
    choices=[tuple(F(x,s*subdiv) for x in r) for r in compositions(s*subdiv,m) if max(r)<=subdiv]
    # Prefix nodes implement nonanticipation; disjoint paths grant full foresight.
    nodes={}
    for seq in product(choices,repeat=k):
        previous=None
        for t in range(k+1):
            node=seq[:t] if causal else (seq,t)
            nodes[node]=(previous,seq[t-1] if t else None)
            previous=node
    objective=[]
    def var(value):
        objective.append(value)
        return len(objective)-1
    caps=[{} for _ in range(m)]
    consume={}
    keep={}
    for node,(parent,receipt) in nodes.items():
        pi=var(1)
        for i in range(m):
            y=var(0)
            caps[i][y]=1
            consume[node,i]={pi:1,y:-1}
            keep[node,i]={y:-1}
            if parent is not None:
                z=var(-receipt[i])
                consume[node,i][z]=-1
                keep[node,i][z]=-1
                keep[parent,i][z]=1
    inequalities=[(r,1) for r in caps]+[(r,0) for r in (*consume.values(),*keep.values())]
    price,policy=sparse_lp(objective,inequalities)
    return price,policy[:m],len(choices)**k


def lp_checks(stats):
    for m,s,k in [(1,1,2),(2,1,0),(2,1,1),(2,1,2),(2,1,3),(2,2,2),
                  (3,1,1),(3,2,1),(3,3,1),(3,1,2),(3,2,2),(4,2,1)]:
        on,off,h=values(m,s,k)
        for subdiv in (1,2):
            for causal in (False,True):
                price,b,paths=scenario(m,s,k,subdiv,causal)
                assert price==(on if causal else off)
                if causal:
                    assert min(b)>=h
                elif k:
                    assert min(b)==max(b)
                stats['pure LPs' if subdiv==1 else 'half-grid LPs']+=1
                stats['paths across LPs']+=paths


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    stats=Counter()
    integer_checks(stats)
    print(dict(stats),flush=True)
    lp_checks(stats)
    print(dict(stats))
