# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent admissible-ideal/line-envelope checks, no external data."""
from itertools import product,combinations
from random import Random
from fractions import Fraction
from parametric import Model,gate_at
import json

def subsets(n):
    return [frozenset(i for i,b in enumerate(bits) if b)
            for bits in product((0,1),repeat=n)]

def direct(P,K,U,c,d):
    return [(H,sum(c[e] for e in H),sum(v for F,v in zip(U,d) if H.isdisjoint(F)))
            for H in subsets(len(P)) if all(P[e]<=H for e in H)
            and all(H&F for F in K)]

def exact_samples(lines,L):
    crossings={Fraction(0),L}
    for a,b in combinations({(c,d) for H,c,d in lines},2):
        if a[1]!=b[1]:
            t=Fraction(b[0]-a[0],a[1]-b[1])
            if 0<=t<=L:crossings.add(t)
    ps=sorted(crossings)
    return sorted(set(ps)|{(a+b)/2 for a,b in zip(ps,ps[1:])}|{L+1})

def optima(lines,t):
    v=min(c+t*d for H,c,d in lines)
    return [(H,c,d) for H,c,d in lines if c+t*d==v],v

def check_cut(P,K,U,c,d,counts):
    lines=direct(P,K,U,c,d)
    if not lines:raise AssertionError("test generator invalid")
    model=Model(P,K,U,c,d);frontier=model.frontier()
    L=Fraction(1+sum(abs(v) for v in c))
    prev=None
    for t in exact_samples(lines,L):
        opts,v=optima(lines,t)
        least=frozenset.intersection(*(h for h,a,b in opts))
        greatest=frozenset.union(*(h for h,a,b in opts))
        A,B=model.oracle(t)
        assert A.gate==least and B.gate==greatest and A.value(t)==B.value(t)==v
        assert gate_at(frontier,t)==A
        if prev is not None:
            assert prev[0]<=least and prev[1]<=greatest
            counts["nested_adjacent"]+=1
        prev=least,greatest
        counts["parametric_oracle_comparisons"]+=1
    initial,jumps,calls=frontier
    assert len(jumps)+1<=len(P)-len(model.C)+1 and calls<=2*(len(jumps)+1)
    for t,A,B in jumps:
        assert A.value(t)==B.value(t)
        assert model.oracle(t)[0]==A and model.oracle(t)[1].gate>=B.gate
    counts["cut_models"]+=1;counts["least_jumps"]+=len(jumps)
    counts["frontier_oracle_calls"]+=calls

def check_general(P,K,U,c,d,counts):
    lines=direct(P,K,U,c,d)
    if not lines:return
    prev=None
    L=Fraction(1+sum(abs(v) for v in c))
    for t in exact_samples(lines,L):
        opts,v=optima(lines,t)
        D=[b for h,a,b in opts];C=[a for h,a,b in opts]
        if prev is not None:
            assert max(D)<=prev[0] and min(C)>=prev[1]
            counts["general_monotonic_comparisons"]+=1
        prev=min(D),max(C)
    counts["general_models"]+=1

def main():
    rng=Random(20261224)
    counts=dict(cut_models=0,parametric_oracle_comparisons=0,nested_adjacent=0,
                least_jumps=0,frontier_oracle_calls=0,general_models=0,
                general_monotonic_comparisons=0)
    exhaustive=0
    for n in range(4):
        E=[(a,b) for b in range(n) for a in range(b)]
        for mask in product((0,1),repeat=len(E)):
            P=[frozenset(a for (a,j),v in zip(E,mask) if v and j==b) for b in range(n)]
            for hard in subsets(n):
                K=tuple(frozenset({i}) for i in hard)
                U=tuple(frozenset({i}) for i in range(n))
                for c in product((-1,0,1),repeat=n):
                    for d in product((0,1),repeat=n):
                        check_cut(P,K,U,c,d,counts);exhaustive+=1
    random_cut=0
    for n in range(1,7):
        for _ in range(90):
            P=[frozenset(j for j in range(i) if rng.random()<0.22) for i in range(n)]
            K=[frozenset({i}) for i in range(n) if rng.random()<0.25]
            h0=frozenset.intersection(*(H for H,_,_ in direct(P,K,[],[0]*n,[])))
            if h0:
                # Redundant hard alternative containing a forced event.
                K.append(frozenset({rng.choice(tuple(h0)),rng.randrange(n)}))
            U=[];d=[]
            for _ in range(rng.randrange(1,10)):
                F=frozenset(i for i in range(n) if rng.random()<0.35)
                v=rng.randrange(6)
                if len(F)>1 and not F&h0 and v:
                    # Often keep multiplicities, zero rows, or use singleton.
                    F=frozenset({rng.choice(tuple(F))})
                U.append(F);d.append(v)
            c=[rng.randrange(-5,9) for _ in range(n)]
            check_cut(P,K,U,c,d,counts);random_cut+=1
    for n in range(0,7):
        for _ in range(100):
            P=[frozenset(j for j in range(i) if rng.random()<0.25) for i in range(n)]
            rows=lambda m:[frozenset(i for i in range(n) if rng.random()<0.4) for _ in range(m)]
            K,U=rows(rng.randrange(4)),rows(rng.randrange(6))
            c=[rng.randrange(-4,8) for _ in range(n)]
            d=[rng.randrange(6) for _ in U]
            check_general(P,K,U,c,d,counts)
    P=[frozenset() for _ in range(3)]
    U=[frozenset({0,1}),frozenset({0,2}),frozenset({1}),frozenset({2})]
    c,d=(3,4,4),(4,4,2,2)
    lines=direct(P,[],U,c,d)
    A,_=optima(lines,Fraction(1,2)); B,_=optima(lines,Fraction(2))
    assert A==[(frozenset({0}),3,4)] and B==[(frozenset({1,2}),8,0)]
    check_general(P,[],U,c,d,counts)
    # Zero breakpoint: cost-free positive-evidence event is not in least
    # gate at zero, but is in the right-hand interval.
    m=Model([frozenset()],[],[frozenset({0})],[0],[1]);F=m.frontier()
    assert len(F[1])==1 and F[1][0][0]==0
    check_cut([frozenset()],[],[frozenset({0})],[0],[1],counts)
    # Strict sharpness: n independent events, distinct positive ratios.
    n=120;M=Model([frozenset()]*n,[],[frozenset({i}) for i in range(n)],list(range(1,n+1)),[1]*n)
    frontier=M.frontier();jumps=frontier[1]
    assert len(jumps)==n and [t for t,A,B in jumps]==list(range(1,n+1))
    assert all(len(A.gate)==i and len(B.gate)==i+1 for i,(t,A,B) in enumerate(jumps))
    print(json.dumps({"seed":20261224,"exhaustive_cut_models":exhaustive,
          "random_cut_models":random_cut,**counts,
          "nonnested_example":{"lambda_1/2":"{a}","lambda_2":"{b,c}"},
          "sharp_independent_120":{"distinct_least_gates":len(jumps)+1,"breakpoints":len(jumps),"oracle_calls":frontier[2]}},
          indent=2,sort_keys=True))
if __name__=="__main__":main()
