# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Deterministic certification suite. python -B test.py"""
from itertools import product
from random import Random
from envelope import Step,observe,compile,solve,prepare,query,minimum,check_policy
from oracles_new import brute,lp
from reference import causal as old,oracle

def compare(paths,messages,kinds,cap,start,floor=None):
    p=compile(paths,messages,kinds)
    res=solve(p,cap,start,recover=True,floor=floor)
    expected=brute(paths,messages,cap,kinds,start,floor)
    assert res.feasible==expected,(paths,messages,kinds,cap,start,res)
    if res.feasible:
        assert check_policy(paths,messages,kinds,cap,start,p,res.policy,floor)
    return res.feasible

def elementary():
    # Same own-history sums, no common split: cross-history pair matters.
    paths=[[Step(2,(2,0))],[Step(2,(0,2))]]
    p=compile(paths,observe(paths,1),'AB')
    r=solve(p,[2,2],[0,0],retain=True)
    assert not r.feasible and r.failure==('initial-pair',0,0,1,2,0),r.failure
    assert solve(compile(paths,observe(paths),'AB'),[2,2],[0,0]).feasible
    # Fixed initial no receipt: larger storage alone cannot make key material.
    paths=[[Step(3,(0,0)),Step(1,(0,0))]]
    p=compile(paths,observe(paths),'AB')
    assert minimum(p,[2,2],[1,1],False)[0] is None
    assert minimum(p,[2,2],[1,1],True)[0]==1
    # Split bounds and common links.
    paths=[[Step(2,(0,0,1),1,1)]]
    msg=observe(paths)
    assert compare(paths,msg,'ABC',[2,2,2],[1,1,1])
    assert not compare(paths,msg,'ABC',[2,2,2],[1,1,0])
    # Empty partitions: all debit on B when A absent, etc.
    assert compare([[Step(5,(0,),5,5)]],[[None]],'B',[0],[0])
    assert compare([[Step(5,(0,),0,0)]],[[None]],'A',[0],[0])
    assert not compare([[Step(5,(0,),1,4)]],[[None]],'C',[4],[4])
    # Reusing a physical initial-stock envelope never uses current scenario data.
    p=compile([[Step(2,(0,0))]],[[None]],'AB')
    q=prepare(p,[3,3])
    assert q.tables[0].single==[0,0] and q.tables[0].pair==[[2]]
    for initial in product(range(4),repeat=2):
        assert query(q,initial).feasible==(sum(initial)>=2)
    print("cross-history, partial stock, bounds, shared, empty-route and reuse controls passed")

def main():
    elementary()
    checks=0;feasible=0
    for rr in product(range(2),repeat=4):
        for d0,d1 in product(range(3),repeat=2):
            paths=[[Step(d0,(0,0)),Step(d1,rr[:2])],
                   [Step(d0,(0,0)),Step(d1,rr[2:])]]
            for delay in range(2):
                msg=observe(paths,delay)
                for cap in product(range(3),repeat=2):
                    for s0 in product(*(range(v+1) for v in cap)):
                        feasible+=compare(paths,msg,'AB',cap,s0);checks+=1
    print("exhaustive partial/full stock cases:",checks,"feasible:",feasible)
    rng=Random(382191);n=0;full=0;lp_count=0;minimum_cases=0
    for j in range(650):
        T=rng.randrange(1,5);S=rng.randrange(1,5);L=rng.randrange(2,6)
        kinds=''.join(rng.choice('ABC') for _ in range(L))
        base=[rng.randrange(5) for _ in kinds]
        initial=[rng.randrange(v+1) for v in base]
        paths=[]
        for _ in range(S):
            path=[]
            for t in range(T):
                d=rng.randrange(4);l=rng.randrange(d+1);u=rng.randrange(l,d+1)
                path.append(Step(d,tuple(rng.randrange(4) for _ in kinds),l,u))
            paths.append(path)
        for i in range(1,S):
            k=rng.randrange(T);paths[i][:k]=paths[0][:k]
        msgs=observe(paths,rng.randrange(T+1),rng.randrange(1,4))
        p=compile(paths,msgs,kinds)
        for grow in (False,True):
            K,res=minimum(p,base,initial,grow,True);minimum_cases+=1
            hi=p.demand_bound if grow else max((0,*(a+b-c for a,b,c in zip(initial,p.receipt_bound,base))))
            feasible_K=[]
            for k in range(hi+1):
                cap=[v+k for v in base]
                start=[s+k if grow else s for s in initial]
                ans=compare(paths,msgs,kinds,cap,start);n+=1
                if ans:feasible_K.append(k)
            assert K==(min(feasible_K) if feasible_K else None)
            if K is not None:
                assert check_policy(paths,msgs,kinds,[v+K for v in base],[s+K if grow else s for s in initial],p,res.policy)
            if j<100:
                a,b=lp(paths,msgs,base,kinds,initial,grow)
                assert a==K,(j,K,a,b)
                lp_count+=1
        floor=[rng.randrange(3) for _ in kinds]
        # Exact integer optimum with protected post-service floors.
        if j<150:
            for grow in (True,False):
                K,res=minimum(p,base,initial,grow,True,floor)
                hi=p.demand_bound+max(floor) if grow else max((0,*(a+b-c for a,b,c in zip(initial,p.receipt_bound,base))))
                valid=[]
                for k in range(hi+1):
                    cap=[b+k for b in base];inv=[s+k if grow else s for s in initial]
                    if compare(paths,msgs,kinds,cap,inv,floor):valid.append(k)
                assert K==(min(valid) if valid else None)
                if K is not None:
                    assert check_policy(paths,msgs,kinds,[b+K for b in base],[s+K if grow else s for s in initial],p,res.policy,floor)
                if j<50:assert lp(paths,msgs,base,kinds,initial,grow,floor=floor)[0]==K
        graph=old.build(paths,msgs,base,kinds)
        for K in range(min(5,graph.demand_bound+1)):
            want=old.solve(graph,K).policy is not None
            cap=[v+K for v in base]
            got=solve(p,cap,recover=True)
            assert got.feasible==want==oracle.bellman_ford(graph,K)[0]
            if got.feasible:assert check_policy(paths,msgs,kinds,cap,cap,p,got.policy)
            full+=1
    print("seeded exact capacity decisions:",n,"minimum modes:",minimum_cases)
    print("original graph + independent generic solver comparisons:",full)
    print("continuous physical LP minimum controls:",lp_count)
    print("protected-floor exact minimum cases:",300,"additional LP minima:",100)

if __name__=="__main__":main()
