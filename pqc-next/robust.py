# SPDX-License-Identifier: MIT
"""Common precommitted allocation calendar for finite modeled traces."""
from plan import shortest,edges_for,replay,depth
from study import workload
from itertools import combinations
from random import Random

def solve(scenarios,t,W,K,B,h):
    E=list(set(e for b in scenarios for e in edges_for(b,t,W,K,B,None,h)))
    # Deterministic sort by source descending, then destination and bound.
    E.sort(key=lambda e:(-e.src,e.dst,e.bound,e.label))
    y,cyc=shortest(len(t),E)
    if y is None:return None,cyc
    return [z for j,z in enumerate(t) if y[j+1]>y[j]],None

def mincap(scenarios,t,W,B,h):
    lo=-1;hi=len(t)
    p,_=solve(scenarios,t,W,hi,B,h)
    if p is None:return None,None
    while hi-lo>1:
        k=(lo+hi)//2
        q,_=solve(scenarios,t,W,k,B,h)
        if q is None:lo=k
        else:hi=k;p=q
    return hi,p

def tests():
    from depth_tests import valid
    rng=Random(422)
    num=0
    for _ in range(300):
        t=list(range(8));ages=sorted(rng.sample(range(5),rng.randrange(1,5)))
        scenarios=[[(a,rng.randrange(1,6),a+rng.randrange(1,7)) for a in ages] for i in range(2)]
        T=t[ages[0]:];W,K,h=rng.randrange(4),rng.randrange(1,5),rng.randrange(4)
        p,c=solve(scenarios,T,W,K,10**9,h)
        z=None
        for k in range(len(T)+1):
            z=next((S for S in combinations(T,k)
                    if all(valid(b,S,W,K,h,None) for b in scenarios)),None)
            if z is not None:break
        assert (p is None)==(z is None)
        if p is not None:
            assert len(p)==len(z) and all(valid(b,p,W,K,h,None) for b in scenarios)
            num+=1
        else: assert sum(e.bound for e in c)<0
    print("shared-calendar exhaustive subset tests",300,"feasible",num)
    assert depth(1,9)==3 and depth(8,16)==2
    # Larger prefix count can reduce depth of unchanged batch count.
    print("Alignment control",depth(1,9),depth(8,16))

if __name__=='__main__':
    tests()
    import sys
    if '--small' not in sys.argv:
        sc=[workload(k,False) for k in (8,9,10)]
        W=5;h=22;B=2**(h+1);t=list(range(sc[0][-1][0]+W+1))
        K,p=mincap(sc,t,W,B,h); assert p is not None
        _,cycle=solve(sc,t,W,K-1,B,h)
        assert sum(e.bound for e in cycle)<0
        print("common cap",K,"allocations",len(p),"lower cycle weight",sum(e.bound for e in cycle),
              "capacity edges",sum(e.label=='active state' for e in cycle),flush=True)
        for s in sc:
            ok,x=replay(s,p,W,K,B,None,h);assert ok
            print(x,flush=True)
