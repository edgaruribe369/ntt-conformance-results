# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reproduce exact combinatorial checks; only public mathematical inputs."""
import itertools as I
import json
from math import prod
import random
import unittest
from probes import (common_probes, certify_rank, degree_bound,
                    syntactic_support, row)

def evaluate(s,coeff,point,q):
    return sum(c*prod(p**a for a,p in zip(m,point)) for m,c in zip(s,coeff))%q

def coefficient_match(s,P,q):
    # independent direct exhaustive nullspace test, only for small fields
    return sum(all(evaluate(s,c,p,q)==0 for p in P)
               for c in I.product(range(q),repeat=len(s)))

def mlkem_pair_ref(a,b,gamma,q):
    # independent quotient-ring polynomial convolution and reduction
    c=[0,0,0]
    for i in range(2):
        for j in range(2):
            c[i+j]+=a[i]*b[j]
    return ((c[0]+gamma*c[2])%q,c[1]%q)

def mlkem_pair_formula(a,b,gamma,q):
    return ((a[0]*b[0]+gamma*a[1]*b[1])%q,(a[0]*b[1]+a[1]*b[0])%q)

def negacyclic(a,b,q):
    n=len(a); c=[0]*n
    for i in range(n):
        for j in range(n):
            idx=i+j
            c[idx%n]=(c[idx%n]+(1 if idx<n else -1)*a[i]*b[j])%q
    return c

def test_small_models():
    # All multiaffine supports on two variables, pairs with q=3; each
    # output support <=4 and sum of degree maxima always <=2 < q.
    q=3; n=2
    mons=list(I.product(range(2),repeat=n))
    family=[tuple(m for j,m in enumerate(mons) if mask>>j&1) for mask in range(16)]
    n_case=n_coeff=0
    for s,t in I.product(family,repeat=2):
        P=common_probes([s,t],n,q); D=max(len(s),len(t))
        assert len(P)==D
        assert certify_rank([s,t],P,n,q)==(len(s),len(t))
        for support in (s,t):
            assert coefficient_match(support,P,q)==1
            n_coeff+=q**len(support)
        if D:
            largest=max((s,t),key=len)
            assert coefficient_match(largest,P[:-1],q)>1
        n_case+=1
    return {"support_families":n_case,"coefficient_vectors_examined":n_coeff}

def test_random():
    R=random.Random(20261224); n_cases=0; maxD=0
    for _ in range(500):
        q=17; n=R.randrange(1,6); m=R.randrange(1,5)
        mons=list(I.product(range(3),repeat=n))
        S=[tuple(R.sample(mons,R.randrange(min(8,len(mons))+1))) for _ in range(m)]
        assert max(degree_bound(S,n),default=0)<q
        D=max(map(len,S)); P=common_probes(S,n,q)
        assert len(P)==D
        assert certify_rank(S,P,n,q)==tuple(map(len,S))
        if D: assert certify_rank(S,P[:-1],n,q)[max(range(m),key=lambda k:len(S[k]))]==D-1
        # Unrelated random coefficients, compute rows and output independently.
        for s in S:
            for p in P:
                c=[R.randrange(q) for a in s]
                assert sum(a*b for a,b in zip(c,row(s,p,q)))%q==evaluate(s,c,p,q)
        n_cases+=1; maxD=max(D,maxD)
    return {"support_families":n_cases,"largest_support":maxD}

def test_obstruction():
    q=2; n=4
    mons=tuple(tuple(int(k in pair) for k in range(4)) for pair in ((0,2),(0,3),(1,2),(1,3)))
    S=tuple(I.combinations(mons,2)); grid=tuple(I.product(range(q),repeat=n))
    # six 2-term output supports. If all work, four nonzero column vectors
    # in F_2^2 must represent different projective points; only three exist.
    successful_two=0; successful_three=0
    def valid(P):
        return all(coefficient_match(s,P,q)==1 for s in S)
    for P in I.product(grid,repeat=2): successful_two+=valid(P)
    for P in I.combinations(grid,3): successful_three+=valid(P)
    assert not successful_two and successful_three
    try:
        common_probes(S,n,q)
    except ValueError: pass
    else: raise AssertionError("sufficient gate not applied")
    return {"ordered_two_probe_designs":len(grid)**2,"valid_two_probe_designs":successful_two,
            "distinct_three_probe_designs":len(tuple(I.combinations(grid,3))),"valid_three_probe_designs":successful_three}

def test_structural():
    # a0*b0 + gamma*a1*b1 and a0*b1 + a1*b0, treating gamma as constant.
    gates=[('var',i) for i in range(4)]+[('const',17),
        ('mul',0,2),('mul',1,3),('mul',6,4),('add',5,7),
        ('mul',0,3),('mul',1,2),('add',9,10)]
    S=syntactic_support(gates,4)
    assert len(S[8])==len(S[11])==2
    P=common_probes([sorted(S[8]),sorted(S[11])],4,3329)
    assert len(P)==2
    # Reject unsupported nodes; over-approximation never relies on cancellation.
    try: syntactic_support(gates+[('select',0,4,5)],4)
    except ValueError: pass
    else: raise AssertionError("unsupported node accepted")
    try: syntactic_support(gates,4,1)
    except ValueError: pass
    else: raise AssertionError("support limit accepted")
    return {"gates":len(gates),"shared_probes":len(P),"point_design":[list(p) for p in P]}

def test_mlkem():
    q=3329
    gamma=[pow(17,2*int(f'{i:07b}'[::-1],2)+1,q) for i in range(128)]
    assert len(set(gamma))==128
    assert all(pow(g,128,q)==q-1 for g in gamma)
    local=[((1,1),(1,1)),((1,2),(1,3))]
    # output0 features (a0*b0,a1*b1); output1 (a0*b1,a1*b0)
    mats=[[[a[0]*b[0],a[1]*b[1]] for a,b in local],
          [[a[0]*b[1],a[1]*b[0]] for a,b in local]]
    determinants=[(M[0][0]*M[1][1]-M[0][1]*M[1][0])%q for M in mats]
    assert all(determinants)
    checks=0
    for g in gamma:
        for a,b in local:
            assert mlkem_pair_ref(a,b,g,q)==mlkem_pair_formula(a,b,g,q)
            checks+=2
    return {"public_base_case_pairs":128,"probe_calls":2,"outputs":256,
            "coordinate_comparisons":checks,"rank_determinants":determinants,
            "unstructured_bilinear_probe_calls":256**2}

def test_negacyclic():
    n=256; q=3329
    # For fixed output k, row i has exactly one matching pair (i,j), j=k-i mod n.
    # Ordered by i (not arbitrary columns), its feature matrix is I_n.
    # Independently compute schoolbook reference for each probe, compare shift formula.
    b=[1]*n
    for i in range(n):
        a=[0]*n; a[i]=1
        expected=[q-1]*i+[1]*(n-i)
        assert negacyclic(a,b,q)==expected
        for k in range(n):
            j=(k-i)%n
            assert (i+j)%n==k
            # integer indicator a is sparse, b is all ones
            assert a[i]*b[j]==1
    return {"n":n,"prime":q,"probe_calls":n,"unstructured_bilinear_probe_calls":n*n,
            "output_coordinate_comparisons":n*n}

def main():
    results={}
    for f in (test_small_models,test_random,test_obstruction,test_structural,test_mlkem,test_negacyclic):
        results[f.__name__]=f()
        print(f.__name__,results[f.__name__])
    with open("results.json","w") as f: json.dump(results,f,indent=2); f.write("\n")
if __name__=="__main__":
    main()
