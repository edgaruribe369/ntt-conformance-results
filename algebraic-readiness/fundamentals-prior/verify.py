# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact defensive gate/evidence polynomial and vertex-cover cut checks.
All inputs are synthetic; no networks or cryptographic implementations."""
from collections import deque
from itertools import product, combinations
from random import Random
import json


def closure(parents):
    n=len(parents)
    c=[set(p)|{i} for i,p in enumerate(parents)]
    for _ in range(n):
        c=[set().union(*(c[j] for j in row)) for row in c]
    return c


def reduced(rows,cl):
    return [frozenset(e for e in row if not (cl[e]-{e}) & row) for row in rows]


def ideals(parents):
    n=len(parents)
    for bits in product(range(2),repeat=n):
        if all(not bits[i] or all(bits[j] for j in p) for i,p in enumerate(parents)):
            yield frozenset(i for i,b in enumerate(bits) if b)


def objective(h,known,unknown,cost,penalty):
    if any(not h & row for row in known):
        return None
    return sum(cost[e] for e in h)+sum(d for d,row in zip(penalty,unknown) if not h & row)


def exhaustive(parents,known,unknown,cost,penalty):
    vals=[(val,h) for h in ideals(parents) if (val:=objective(h,known,unknown,cost,penalty)) is not None]
    return min(vals,key=lambda pair:pair[0]) if vals else (None,None)


def vertex_cover(rows):
    edges={tuple(sorted((a,b))) for row in rows for a,b in combinations(row,2)}
    original=edges.copy()
    s=set()
    while edges:
        counts={}
        for ab in edges:
            for v in ab: counts[v]=counts.get(v,0)+1
        v=max(counts,key=lambda v:(counts[v],-v))
        s.add(v)
        edges={ab for ab in edges if v not in ab}
    assert all(set(ab)&s for ab in original)
    return sorted(s)


def mincut(n,arcs):
    # Edmonds–Karp, exact integer capacities; this is independent of enumeration.
    cap=[{} for _ in range(n)]
    for a,b,c in arcs:
        cap[a][b]=cap[a].get(b,0)+c
        cap[b].setdefault(a,0)
    s,t=n-2,n-1
    flow=0
    while True:
        pred={s:None}; q=deque([s]);
        while q and t not in pred:
            a=q.popleft()
            for b,c in cap[a].items():
                if c>0 and b not in pred:
                    pred[b]=a;q.append(b)
        if t not in pred: return flow, frozenset(set(pred)-{s})
        b=t; delta=None
        while b!=s:
            a=pred[b];c=cap[a][b];delta=c if delta is None else min(delta,c);b=a
        flow+=delta;b=t
        while b!=s:
            a=pred[b]; cap[a][b]-=delta; cap[b][a]+=delta;b=a


def cut_cover(parents,known,unknown,cost,penalty):
    n=len(parents); cl=closure(parents)
    known=reduced(known,cl); unknown=reduced(unknown,cl)
    s=vertex_cover(known+unknown)
    best=(None,None); visited=solved=0
    M=1+sum(cost)+sum(penalty)
    for assignment in product(range(2),repeat=len(s)):
        visited+=1
        inc=set().union(*(cl[e] for e,b in zip(s,assignment) if b))
        zero={e for e,b in zip(s,assignment) if not b}
        exc={i for i,row in enumerate(cl) if row&zero}
        if inc&exc: continue
        weights=list(cost); constant=0; force=set(inc); impossible=False
        for row in known:
            if row&inc: continue
            possible=row-exc
            assert len(possible)<=1
            if not possible: impossible=True;break
            force|=possible
        if impossible: continue
        for row,d in zip(unknown,penalty):
            if row&inc: continue
            possible=row-exc
            assert len(possible)<=1
            constant+=d
            if possible: weights[next(iter(possible))]-=d
        arcs=[]
        for i,p in enumerate(parents):
            arcs.extend((i,j,M) for j in p)
        arcs.extend((n,i,M) for i in force)
        arcs.extend((i,n+1,M) for i in exc)
        for i,w in enumerate(weights):
            if w<0: arcs.append((n,i,-w)); constant+=w
            elif w>0: arcs.append((i,n+1,w))
        flow,h=mincut(n+2,arcs);solved+=1
        if flow>=M: continue
        val=constant+flow
        assert all(cl[e]<=h for e in h) and force<=h and not exc&h
        assert objective(h,known,unknown,cost,penalty)==val
        if best[0] is None or val<best[0]: best=(val,h)
    return best,len(s),visited,solved


def direct_eval(parents,known,unknown,x,z):
    total=0
    for h in ideals(parents):
        if any(not h&row for row in known): continue
        value=1
        for i in h: value*=x[i]
        for row,weight in zip(unknown,z):
            if not h&row: value*=weight
        total+=value
    return total


def scope_table(scope,fn):
    scope=tuple(sorted(set(scope)))
    return scope,{bits:fn(dict(zip(scope,bits))) for bits in product(range(2),repeat=len(scope))}


def eliminate(parents,known,unknown,x,z):
    """Numerical evaluation of the symbolic sum-product circuit construction."""
    n=len(parents);pool=[];width=0;entries=0
    for i in range(n):
        pool.append(scope_table([i],lambda a,i=i: x[i] if a[i] else 1))
        for p in parents[i]:
            pool.append(scope_table([i,p],lambda a,i=i,p=p: int(not a[i] or a[p])))
    for row in known:
        pool.append(scope_table(row,lambda a:int(any(a.values()))))
    for row,w in zip(unknown,z):
        pool.append(scope_table(row,lambda a,w=w: 1 if any(a.values()) else w))
    free=set(range(n))
    while free:
        def scope(v): return set().union(*(set(s) for s,_ in pool if v in s))
        i=min(free,key=lambda v:(len(scope(v)),v)); free.remove(i)
        union=scope(i);width=max(width,len(union)-1)
        bucket=[f for f in pool if i in f[0]]
        pool=[f for f in pool if i not in f[0]]
        def contract(assignment):
            value=0
            for bit in range(2):
                a=assignment|{i:bit}; prodval=1
                for s,t in bucket: prodval*=t[tuple(a[e] for e in s)]
                value+=prodval
            return value
        tab=scope_table(union-{i},contract);entries+=len(tab[1]);pool.append(tab)
    ans=1
    for s,t in pool: assert not s;ans*=t[()]
    return ans,width,entries


def supermod_check(parents,known,unknown,cost,penalty):
    # Check the theorem under its stated restriction: feasible known-failure
    # rows all reduce to a single minimum (empty is infeasible).
    cl=closure(parents);K=reduced(known,cl);U=reduced(unknown,cl)
    if not all(len(row)==1 for row in K):return None
    H0=set().union(*(cl[next(iter(row))] for row in K))
    multi=any(len(row)>=2 and not row&H0 and d>0 for row,d in zip(U,penalty))
    fs={h:objective(h,K,U,cost,penalty) for h in ideals(parents) if H0<=h}
    strict=0;num=0
    for a,b in combinations(fs,2):
        gap=fs[a|b]+fs[a&b]-fs[a]-fs[b]
        assert gap>=0
        strict+=int(gap>0);num+=1
    assert bool(strict)==multi
    return num,strict


def main():
    rng=Random(20261224);cut_checks=poly_checks=assignment_count=flow_count=0
    theorem_models=theorem_pairs=theorem_strict=0;maxcover=maxwidth=0
    for trial in range(400):
        n=rng.randrange(3,9)
        parents=[{j for j in range(i) if rng.random()<0.21} for i in range(n)]
        known=[frozenset(rng.sample(range(n),rng.randrange(1,min(4,n)+1))) for _ in range(rng.randrange(4))]
        unknown=[frozenset(rng.sample(range(n),rng.randrange(0,min(4,n)+1))) for _ in range(rng.randrange(1,7))]
        cost=[rng.randrange(10) for _ in range(n)];penalty=[rng.randrange(1,15) for _ in unknown]
        exp=exhaustive(parents,known,unknown,cost,penalty)
        got,cover,branches,flows=cut_cover(parents,known,unknown,cost,penalty)
        assert exp[0]==got[0];cut_checks+=1;maxcover=max(maxcover,cover);assignment_count+=branches;flow_count+=flows
        for _ in range(3):
            x=[rng.randrange(0,9) for _ in range(n)];z=[rng.randrange(0,5) for _ in unknown]
            val,width,_=eliminate(parents,known,unknown,x,z)
            assert val==direct_eval(parents,known,unknown,x,z)
            poly_checks+=1;maxwidth=max(maxwidth,width)
        checked=supermod_check(parents,known,unknown,cost,penalty)
        if checked is not None:
            theorem_models+=1;theorem_pairs+=checked[0];theorem_strict+=checked[1]
    # Synthetic width-controlled scaling: no enumeration of 120-event ideals.
    # A star of incomparable exit-precedence pairs has a one-vertex cover.
    n=120;parents=[set() for i in range(n)]
    known=[frozenset({0,1})];unknown=[frozenset({0,i}) for i in range(1,n)]
    cost=[301]+[3]*(n-1);penalty=[5]*(n-1)
    got,cov,vis,flow=cut_cover(parents,known,unknown,cost,penalty)
    assert got[0]==301 and got[1]=={0} and cov==1 and vis==2
    val,width,entries=eliminate(parents,known,unknown,[1]*n,[1]*len(unknown))
    assert val==3*2**(n-2)
    print(json.dumps({"seed":20261224,"random_models":400,"exact_cut_vs_exhaustive":cut_checks,
        "vertex_cover_assignments":assignment_count,"max_cover":maxcover,"mincut_calls":flow_count,
        "polynomial_evaluations_vs_exhaustive":poly_checks,"max_induced_width":maxwidth,
        "supermodularity_models":theorem_models,"ideal_pair_comparisons":theorem_pairs,"strict_supermodularity_pairs":theorem_strict,
        "synthetic_star_120":{"branch_count":vis,"vertex_cover":cov,"total_cost":got[0],"mincut_calls":flow,
        "elimination_width":width,"table_entries":entries,"feasible_gate_count":str(val)},
        "scope":"synthetic model; no deployed systems or cryptography tested"},indent=2))

if __name__=="__main__": main()
