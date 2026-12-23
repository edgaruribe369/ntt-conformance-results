# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Finite independent checks for the shared-verification bounds. Standard library."""
from collections import Counter
from fractions import Fraction
from random import Random
import json
from checklists import (bits, subsets, score, restrict, bound, deficit,
                        conflicts, cover, run, forced, exact_for_all_weights)


def require(claim, label):
    if not claim:
        raise ArithmeticError(label)


def census():
    """Test all pairs on three facts and all subfamilies via subset closure."""
    families=[{t:1 for t in range(1,8) if s & (1 << (t-1))} for s in range(128)]
    failing=[False]*(128*128)
    for i,a in enumerate(families):
        for j,b in enumerate(families):
            order, truth = deficit(a,b), bound(a,b,"literal")
            require(order >= truth, "failure of safety")
            failing[i*128+j] = order > truth
    unit_failures=sum(failing)
    # Every zero-one weighting on a fixed pair corresponds to a subfamily.
    for bit in bits(128*128-1):
        for mask in range(128*128):
            if mask & bit and failing[mask^bit]:
                failing[mask] = True
    def projection(family, tested, passed):
        return sum(1 << (k-1) for k in restrict(family,tested,passed) if k)
    restrictions=[(t,p) for t in range(8) for p in subsets(t)]
    table=[[projection(a,t,p) for a in families] for t,p in restrictions]
    hereditary=0
    for i,a in enumerate(families):
        for j,b in enumerate(families):
            require(exact_for_all_weights(a,b) == (not failing[128*i+j]), "single state")
            bad=[t for (t,_),proj in zip(restrictions,table) if failing[128*proj[i]+proj[j]]]
            edges=conflicts(a,b)
            require(bool(edges) == bool(bad), "hereditary")
            hereditary += int(not bad)
            for c in range(8):
                used=any((t&c)==c for t in bad)
                require(used == any(not(e&c) for e in edges), "precheck subsets")
    return dict(family_pairs=len(failing),unit_weight_failures=unit_failures,
                exact_for_all_nonnegative_weights=len(failing)-sum(failing),
                hereditary_exact=hereditary,restricted_pairs=27*len(failing),
                candidate_precheck_sets=8*len(failing))


def random_checks():
    rng=Random(823533)
    total=0
    covers=Counter()
    for n in range(3,9):
        for _ in range(80):
            def sample_terms():
                return {i:rng.randint(1,11)
                        for i in rng.sample(range(1<<n),min(1<<n, rng.randint(3,13)))}
            a,b=sample_terms(),sample_terms()
            brute=max(score(b,x)-score(a,x) for x in range(1<<n))
            require(bound(a,b,"branch")==brute,"virtual cover mismatch")
            require(brute<=bound(a,b,"flow")<=bound(a,b,"cancel")<=bound(a,b,"interval"),
                    "ordering")
            edges=conflicts(a,b)
            selected=cover(edges)
            require(all(e & selected for e in edges),"cover")
            require(selected.bit_count()==min(x.bit_count() for x in range(1<<n)
                                               if all(x&e for e in edges)),"cover size")
            covers[selected.bit_count()]+=1
            total+=1
    return dict(seed=823533,weighted_pairs=total,cover_size_histogram=dict(sorted(covers.items())))


def guards(n):
    # Answer 0 gets one vote per guard, answer 1 per guard+detail plus a trigger.
    # Ties are explicitly settled for 0.
    a,b={},{1:1}
    order=[1]
    for j in range(n):
        g=1<<(2*j+1)
        h=2*g
        a[g]=1
        b[g|h]=1
        order.extend([g,h])
    return [a,b],order


def family(n):
    terms,order=guards(n)
    path=(1<<(2*n+1))-2
    results={}
    for method in ("interval","cancel","flow"):
        winner,calls=run(terms,lambda i:i&path,order,method)
        require(winner==0,"winner on complete guard path")
        results[method]=calls
    require(results==dict(interval=2*n,cancel=2*n,flow=1),"guard path costs")
    return results


def guard_distribution(n):
    terms,order=guards(n)
    distributions={str(p): Counter() for p in (Fraction(1,2),Fraction(9,10))}
    methods=("interval","cancel","flow")
    dim=2*n+1
    for world in range(1<<dim):
        winner=int(score(terms[1],world)>score(terms[0],world))
        calls={}
        for method in methods:
            index,calls[method]=run(terms,lambda i:i&world,order,method)
            require(index==winner,"wrong answer")
        for p in (Fraction(1,2),Fraction(9,10)):
            num=(world>>1).bit_count()
            weight=Fraction(1,2)*p**num*(1-p)**(2*n-num)
            for name,c in calls.items():
                distributions[str(p)][name]+=weight*c
    return dict(n=n,worlds=1<<dim,trigger="fair",
                means={p:{name:str(v) for name,v in totals.items()}
                       for p,totals in distributions.items()})


if __name__=="__main__":
    print(json.dumps(dict(census=census(),weighted=random_checks(),
                          guards={n:family(n) for n in [2,4,8,16,32]},
                          distribution=guard_distribution(5)),indent=2))
