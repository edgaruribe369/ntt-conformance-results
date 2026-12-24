# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent exhaustive gate, polynomial coefficient and cut oracles."""
from itertools import combinations,product
from random import Random
import json
from core import downsets,forced_core,core_update,recognize

def subsets(n):
    return [frozenset(i for i,b in enumerate(bits) if b)
            for bits in product((0,1),repeat=n)]

def is_ideal(H,parents):
    return all(parents[e]<=H for e in H)

def all_feasible(parents,K):
    return [H for H in subsets(len(parents))
            if is_ideal(H,parents) and all(H&row for row in K)]

def costs(H,U,c,d):
    return sum(c[i] for i in H)+sum(d[t] for t in range(len(U)) if H.isdisjoint(U[t]))

def coefficients(parents,K,U):
    return {(H,frozenset(t for t,row in enumerate(U) if H.isdisjoint(row))):1
            for H in all_feasible(parents,K)}

def evaluate_coefficients(R,x,z):
    ans=0
    for (H,T),c in R.items():
        for i in H:c*=x[i]
        for t in T:c*=z[t]
        ans+=c
    return ans

def factor_boolean_sum(parents,K,U,x,z):
    # Direct Boolean sum of the algebraic factors, distinct from the
    # admissible-ideal decision procedure in coefficients().
    result=0
    for h in product((0,1),repeat=len(parents)):
        v=1
        for e,p in enumerate(parents):
            v*=1-h[e]+h[e]*x[e]
            for a in p:v*=1-h[e]*(1-h[a])
        for row in K:
            b=1
            for e in row:b*=1-h[e]
            v*=1-b
        for t,row in enumerate(U):
            b=1
            for e in row:b*=1-h[e]
            v*=1+(z[t]-1)*b
        result+=v
    return result

def specialize(R,t,success):
    """z_t=1 on successful receipt; z_t=0 on failure. Reindex remaining z."""
    S={}
    for (H,T),c in R.items():
        if not success and t in T:continue
        key=H,frozenset(i if i<t else i-1 for i in T if i!=t)
        S[key]=S.get(key,0)+c
    return S

def cap_for(H,arcs,src):
    side=H|{src}
    return sum(w for u,v,w in arcs if u in side and v not in side)

def check_case(parents,K,U,c,d,rng,counts):
    n=len(parents);feas=all_feasible(parents,K);F=set(feas)
    R=coefficients(parents,K,U);ans=recognize(parents,K,U,c,d)
    down=downsets(parents);counts["models"]+=1
    x=[rng.randint(-2,3) for _ in parents];z=[rng.randint(-2,3) for _ in U]
    assert evaluate_coefficients(R,x,z)==factor_boolean_sum(parents,K,U,x,z)
    counts["factor_evaluation_checks"]+=1
    C=forced_core(K,down)
    if not feas:
        assert C is None and not R and ans["kind"]=="infeasible"
        counts["infeasible"]+=1
    else:
        gcd_support=frozenset.intersection(*(H for H,T in R))
        assert C==ans["core"]==gcd_support==frozenset.intersection(*feas)
        for e in range(n):
            assert (evaluate_coefficients(R,[int(i!=e) for i in range(n)],
                                          [1]*len(U))==0)==(e in C)
            if e not in C:
                H=frozenset(i for i in range(n) if e not in down[i])
                assert H in F and e not in H
            counts["forced_coefficients_checked"]+=1
        lattice=all(A&B in F for A,B in combinations(feas,2))
        assert lattice==(C in F)
        if not lattice:
            assert ans["kind"]=="nonlattice"
            assert ans["A"] in F and ans["B"] in F and ans["A"]&ans["B"] not in F
            counts["nonlattice"]+=1
        else:
            assert F=={H for H in subsets(n) if is_ideal(H,parents) and C<=H}
            vals={H:costs(H,U,c,d) for H in feas}
            strict=0
            for A,B in combinations(feas,2):
                gap=vals[A|B]+vals[A&B]-vals[A]-vals[B]
                assert gap>=0;strict+=int(gap>0);counts["supermodularity_checks"]+=1
            if strict:
                assert ans["kind"]=="supermodular"
                A,B=ans["A"],ans["B"]
                assert A in F and B in F
                assert vals[A|B]+vals[A&B]-vals[A]-vals[B]==ans["gap"]>0
                counts["nonmodular"]+=1
            else:
                assert ans["kind"]=="cut"
                assert ans["gate"] in F
                assert ans["objective"]==min(vals.values())==vals[ans["gate"]]
                for H in subsets(n):
                    hard=cap_for(H,ans["hard"],n)
                    assert (hard==0)==(H in F)
                    if H in F:
                        soft=cap_for(H,ans["soft"],n)
                        assert ans["offset"]+soft==vals[H]
                    counts["cut_assignment_checks"]+=1
                counts["cut_models"]+=1
    if U:
        t=rng.randrange(len(U));U2=U[:t]+U[t+1:]
        for success in (True,False):
            K2=K if success else K+(U[t],)
            want=coefficients(parents,K2,U2)
            assert specialize(R,t,success)==want
            expect=C if success else core_update(C,U[t],down)
            assert expect==forced_core(K2,down)
            if want:assert expect==frozenset.intersection(*(H for H,T in want))
            else:assert expect is None
            counts["receipt_checks"]+=1

def main():
    seed=20261224;rng=Random(seed)
    counts=dict(models=0,infeasible=0,nonlattice=0,nonmodular=0,
                cut_models=0,forced_coefficients_checked=0,
                supermodularity_checks=0,cut_assignment_checks=0,
                receipt_checks=0,factor_evaluation_checks=0)
    exhaustive=0
    for n in range(4):
        E=[(a,b) for b in range(n) for a in range(b)]
        allrows=subsets(n)
        for mask in product((0,1),repeat=len(E)):
            p=[frozenset(a for (a,j),bit in zip(E,mask) if bit and j==b)
               for b in range(n)]
            for knownmask in product((0,1),repeat=len(allrows)):
                K=tuple(row for row,bit in zip(allrows,knownmask) if bit)
                U=tuple(rng.choice(allrows) for _ in range(rng.randrange(4)))
                c=tuple(rng.randint(-3,4) for _ in p)
                d=tuple(rng.randrange(4) for _ in U)
                check_case(p,K,U,c,d,rng,counts);exhaustive+=1
    random_models=0
    for n in range(8):
        for _ in range(120 if n else 20):
            p=[frozenset(j for j in range(i) if rng.random()<0.3) for i in range(n)]
            rows=lambda m:tuple(frozenset(i for i in range(n) if rng.random()<0.45)
                                for _ in range(m))
            K,U=rows(rng.randrange(4)),rows(rng.randrange(5))
            c=tuple(rng.randint(-6,7) for _ in p);d=tuple(rng.randrange(6) for _ in U)
            check_case(p,K,U,c,d,rng,counts);random_models+=1
    controls=0
    empty=frozenset();a,b=frozenset({0}),frozenset({1});ab=a|b
    for p,K,U,c,d,kind in [
        ([empty,empty],(ab,a),(),(1,1),(),"cut"),
        ([empty,empty],(ab,),(),(1,1),(),"nonlattice"),
        ([empty,empty],(),(ab,),(0,0),(0,),"cut"),
        ([empty,empty],(),(ab,),(0,0),(2,),"supermodular"),
        ([empty],(),(),(-2,),(),"cut"),
        ([],(),(),(),(),"cut"),
        ([],(empty,),(),(),(),"infeasible"),
        ([],(),(empty,),(),(3,),"cut"),
        ([empty,a,a],(frozenset({1,2}),),(),(1,2,3),(),"nonlattice"),
        ([empty,a,a],(frozenset({1,2}),frozenset({1})),(),(1,2,3),(),"cut"),
    ]:
        assert recognize(p,K,U,c,d)["kind"]==kind
        check_case(p,K,U,c,d,rng,counts);controls+=1
    try:recognize([empty,empty],(),(ab,),(0,0),(-1,))
    except ValueError:controls+=1
    else:raise AssertionError("negative evidence penalty accepted")
    assert counts["models"]==exhaustive+random_models+controls-1
    print(json.dumps({"seed":seed,"exhaustive_models":exhaustive,
        "random_models":random_models,"explicit_controls":controls,**counts},
        indent=2,sort_keys=True))
if __name__=="__main__":main()
