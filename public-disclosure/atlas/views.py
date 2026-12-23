# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive finite view equality for a textbook graph-isomorphism proof.
No external input. Public instance is a pair of labeled four-cycles.
The invented metadata is an abstract cost model, not part of that proof.
"""
from itertools import permutations, combinations, product
from collections import Counter
from fractions import Fraction as F
import json

perms = list(permutations(range(4)))
edges = list(combinations(range(4), 2))


def require(v):
    if not v:
        raise ValueError("Proof transcript check failed")


def relabel(graph,perm):
    return tuple(sorted(tuple(sorted((perm[i],perm[j]))) for i,j in graph))


def compose(a,b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in range(len(a)))


def check():
    left=((0,1),(0,3),(1,2),(2,3))
    right=relabel(left,(0,2,1,3))
    pair=(left,right)
    witnesses=[s for s in perms if relabel(left,s)==right]
    images=sorted(set(relabel(left,s) for s in perms))
    require(len(witnesses)==8 and len(images)==3)
    checks=0
    # Every deterministic map from a legal first message to a challenge bit.
    for bits in product(range(2),repeat=len(images)):
        challenge=dict(zip(images,bits))
        simulated=Counter()
        for c,reply in product(range(2),perms):
            msg=relabel(pair[c],reply)
            if challenge[msg]==c:
                simulated[msg,c,reply]+=1
        require(sum(simulated.values())==len(perms))
        for w in witnesses:
            real=Counter()
            for s in perms:
                msg=relabel(left,s)
                c=challenge[msg]
                response=s if c==0 else compose(s,inverse(w))
                require(relabel(pair[c],response)==msg)
                real[msg,c,response]+=1
            require(real==simulated)
            checks+=1
    # For each labeled graph pair check the orbit test underlying soundness.
    graphs=[tuple(e for i,e in enumerate(edges) if (k>>i)&1) for k in range(64)]
    orbits=[frozenset(relabel(g,s) for s in perms) for g in graphs]
    yes=no=0
    for i,j in product(range(64),repeat=2):
        common=orbits[i]&orbits[j]
        require(bool(common)==(graphs[j] in orbits[i]))
        if common:
            yes+=1
        else:
            no+=1
    # A separate finite TV example: with probability alpha disclose the
    # witness index, otherwise use a common label. Check the uniform simulator.
    budgets=[]
    for alpha in [F(0),F(1,7),F(1,2),F(1)]:
        q=[1-alpha]+[alpha/8]*8
        values=set()
        for i in range(8):
            p=[1-alpha]+[alpha*int(j==i) for j in range(8)]
            values.add(sum(abs(x-y) for x,y in zip(p,q))/2)
        require(values=={alpha*F(7,8)})
        budgets.append([str(alpha),str(values.pop())])
    return dict(witnesses=len(witnesses),first_messages=len(images),
                deterministic_challenge_maps=8,exact_histogram_matches=checks,
                labeled_graph_pairs=dict(isomorphic=yes,nonisomorphic=no),
                disclosure_probability_and_radius=budgets)


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
