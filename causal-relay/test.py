# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Deterministic exact tests, independent physical and graph oracles."""
from itertools import product
from random import Random
from causal import Step,observe,build,solve,minimum,simulate,verify_negative
from oracle import brute,bellman_ford,lp_minimum


def check(paths,base,kinds,msg,K):
    g=build(paths,msg,base,kinds)
    result=solve(g,K)
    expected=brute(paths,msg,base,kinds,K)
    assert (result.policy is not None)==expected
    assert bellman_ford(g,K)[0]==expected
    if expected:
        assert simulate(paths,g,base,kinds,K,result.policy)
    else:
        verify_negative(g,K,result.proof)
    assert result.max_front<=2*max(g.block_sizes)+1
    return expected


def separation():
    # One of the two routes replenishes d units per slot, the other none.
    # Observation first distinguishes routes after 'delay+1' initial slots.
    for T,d in product(range(2,19),range(1,12)):
        paths=[
            [Step(d,(0,0))]+[Step(d,r)]*(T-1)
            for r in [(d,0),(0,d)]
        ]
        for delay in range(T):
            msg=observe(paths,delay)
            g=build(paths,msg,[0,0],'AB')
            K,p,proof,*_=minimum(g)
            count=delay+1
            expected=(d-(d//2)//T) if count==1 else (count*d+1)//2
            assert K==expected,(T,d,delay,K,expected)
            assert simulate(paths,g,[0,0],'AB',K,p)
            if K:verify_negative(g,K-1,proof)
        hidden=observe(paths,0,clairvoyant=True)
        g=build(paths,hidden,[0,0],'AB')
        expected=(T*d+T)//(T+1)
        assert minimum(g)[0]==expected
    # First-slot causal decision must keep both options open when next demand doubles.
    for d in range(1,49):
        paths=[[Step(d,(0,0)),Step(2*d,r)] for r in [(d,0),(0,d)]]
        a=minimum(build(paths,observe(paths),[0,0],'AB'))[0]
        h=minimum(build(paths,observe(paths,clairvoyant=True),[0,0],'AB'))[0]
        # Integer formula: K>=d and 2K>=2d+ceil(d/2)
        assert a==(2*d+(d+1)//2+1)//2 and h==d
    return 11*sum(range(2,19))+17*11+48


def main():
    n=0;good=0
    # Exhaust all ordered binary receipt alternatives for two slots after
    # a common opening, and vary demands before and after revelation.
    for rates in product(range(2),repeat=4):
        for d0,d1 in product(range(3),repeat=2):
            paths=[[Step(d0,(0,0)),Step(d1,rates[:2])],
                   [Step(d0,(0,0)),Step(d1,rates[2:])]]
            for delay,K in product(range(2),range(4)):
                good+=check(paths,[0,0],'AB',observe(paths,delay),K)
                n+=1
    print("exhaustive two-scenario capacities:",n)
    rng=Random(145992)
    sizes=0
    for i in range(650):
        T=rng.randrange(1,5); S=rng.randrange(1,5); L=rng.randrange(2,6)
        kinds='AB'+''.join(rng.choice('ABC') for _ in range(L-2))
        base=[rng.randrange(4) for _ in range(L)]
        paths=[]
        for _ in range(S):
            path=[]
            for t in range(T):
                d=rng.randrange(4)
                l=rng.randrange(d+1);u=rng.randrange(l,d+1)
                r=tuple(rng.randrange(4) for _ in range(L))
                path.append(Step(d,r,l,u))
            paths.append(path)
        # Some paths have a common prefix so decisions genuinely interact.
        if S>=2 and T>=2:
            for j in range(1,S):
                k=rng.randrange(T)
                paths[j][:k]=paths[0][:k]
        msg=observe(paths,rng.randrange(T+1),rng.randrange(1,4))
        g=build(paths,msg,base,kinds)
        K,p,proof,*_=minimum(g)
        assert simulate(paths,g,base,kinds,K,p)
        if K:verify_negative(g,K-1,proof)
        assert brute(paths,msg,base,kinds,K)
        if K:assert not brute(paths,msg,base,kinds,K-1)
        if i<120:
            assert lp_minimum(paths,msg,base,kinds)[0]==K
        for capacity in range(g.demand_bound+1):
            good+=check(paths,base,kinds,msg,capacity)
            n+=1
        sizes+=1
    print("total exact capacity checks:",n,"feasible:",good,"infeasible:",n-good)
    print("seeded multi-stage cases:",sizes,"dense-stock LP controls:",120)
    nsep=separation()
    print("analytic delay/hindsight controls:",int(nsep))
    # Tampered derivation must fail.
    paths=[[Step(3,(0,0))]]
    g=build(paths,observe(paths),[0,0],'AB')
    k,p,proof,*_=minimum(g)
    assert k==2
    try:
        verify_negative(g,k,proof)
    except ValueError:pass
    else:raise AssertionError("nonnegative witness accepted")
    print("negative-proof tamper control passed")


if __name__=='__main__':
    main()
