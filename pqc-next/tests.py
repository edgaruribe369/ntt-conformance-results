# SPDX-License-Identifier: MIT
from itertools import combinations
from random import Random
from plan import plan,replay,min_wait,edges_for

rng=Random(20261224)

def independent_ok(b,t,W,K,B,L):
    """Independent oracle: maps each issue bucket to first allocation and counts
    selected intervals directly at all allocation/expiry event times."""
    ends=[]
    for a,c,e in b:
        q=next((i for i,z in enumerate(t) if z>=a),None)
        if q is None or t[q]-a>W: return False
        ends.append(q)
    loads=[sum(c for (a,c,e),q in zip(b,ends) if q==j) for j in range(len(t))]
    if any(not 1<=p<=B for p in loads): return False
    expir=[max(e for a,c,e in b if a<=z) if L is None else z+L for z in t]
    return all(sum(a<=z<e for a,e in zip(t,expir))<=K for z in t)

def brute(b,t,W,K,B,L):
    for k in range(len(t)+1):
        for S in combinations(t,k):
            if independent_ok(b,S,W,K,B,L): return list(S)
    return None

def run(b,t,W,K,B,L):
    p,cycle=plan(b,t,W,K,B,L)
    q=brute(b,t,W,K,B,L)
    assert (p is None)==(q is None),(b,t,W,K,B,L,p,q)
    if p is not None:
        assert independent_ok(b,p,W,K,B,L)
        assert replay(b,p,W,K,B,L)[0]
        assert len(p)==len(q)
    else:
        E=edges_for(b,t,W,K,B,L)
        assert all(e in E for e in cycle)
        assert sum(e.bound for e in cycle)<0
    return p is not None

if __name__=="__main__":
    checked=feasible=0
    # Exhaust all count/lifetime assignments for 3 distinct issue times,
    # compare every subset of candidate times via oracle.
    import itertools
    for c in itertools.product((1,2),repeat=3):
        for life in itertools.product((1,2,4),repeat=3):
            b=[(a,n,a+l) for a,n,l in zip((0,1,3),c,life)]
            t=list(range(6))
            for W,K,B in itertools.product(range(3),range(1,4),range(1,5)):
                feasible+=run(b,t,W,K,B,None); checked+=1
    for _ in range(2500):
        t=sorted(rng.sample(range(10),rng.randint(2,8)))
        a=sorted(rng.sample(range(t[0],t[-1]+1),rng.randint(1,min(5,t[-1]-t[0]+1))))
        if a[0]>t[0]: t=[q for q in t if q>=a[0]]
        if not t: t=[a[-1]]
        b=[(p,rng.randint(1,4),p+rng.randint(1,7)) for p in a]
        L=7 if rng.randrange(2) else None
        W,K,B=rng.randrange(5),rng.randrange(4),rng.randrange(1,11)
        feasible+=run(b,t,W,K,B,L); checked+=1
    print("cases",checked,"feasible",feasible,"infeasible",checked-feasible)
    # one explicit impossible case, return negative cycle
    b=[(0,3,7),(1,3,8),(2,3,9)]
    p,c=plan(b,[0,1,2],0,2,4)
    assert p is None
    print("infeasible example", [(e.src,e.dst,e.bound,e.label) for e in c],
          "cycle sum",sum(e.bound for e in c))
