# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Count-only batch shaping in a trusted worker. This is a research simulator.

Each group supplies n exchangeable counts. Its first k_g positions contain
the k_g live counts of that group in arrival order. The rest are references.
Pass a random.Random(seed) only for deterministic simulations. Use private
fresh randomness in the model. This does not shape execution time or logs.
"""
from collections import Counter,defaultdict
from random import SystemRandom

def first_free(order,used):
    return next(i for i,j in enumerate(order) if j not in used)

def align(groups,labels,rng):
    if not groups or not labels:
        raise ValueError("nonempty block required")
    n=len(groups[0])
    if n<len(labels) or any(len(x)!=n for x in groups):
        raise ValueError("need equal sample sizes n >= batch size")
    if any(not 0<=g<len(groups) for g in labels):
        raise ValueError("invalid group")
    if any(type(x) is not int or x<1 for row in groups for x in row):
        raise ValueError("counts must be positive integers")
    ranks=[]
    for row in groups:
        order=list(range(n))
        rng.shuffle(order)
        order.sort(key=row.__getitem__)
        inv=[0]*n
        for j,i in enumerate(order):inv[i]=j
        ranks.append(inv)
    envelope=[max(col) for col in zip(*(sorted(row) for row in groups))]
    indexes=Counter()
    live=[]
    for g in labels:
        live.append(ranks[g][indexes[g]])
        indexes[g]+=1
    return envelope,live

def conditioned(order,used,want):
    """Map a uniform permutation to one with the specified first available rank."""
    if want in used or want not in order:
        raise ValueError("infeasible live rank")
    i=first_free(order,used)
    j=order.index(want)
    order[i],order[j]=order[j],order[i]
    return order

def shape(groups,labels,rng=None,*,same_group_design=False):
    """Release one padded tuple. Fix the design before the group vector is known.

    same_group_design=True is only for a problem allowing constant label vectors.
    Otherwise use this general construction even when the realized labels agree.
    """
    if rng is None:rng=SystemRandom()
    envelope,ranks=align(groups,labels,rng)
    if same_group_design:
        if len(set(labels))!=1:
            raise ValueError("all labels must be equal under this design")
        return tuple(envelope[r] for r in ranks)
    used=defaultdict(set)
    global_used=set()
    out=[]
    for g,r in zip(labels,ranks):
        order=list(range(len(envelope)))
        rng.shuffle(order)
        conditioned(order,used[g],r)
        stop=first_free(order,global_used)
        out.append(envelope[max(order[:stop+1])])
        global_used.add(order[stop])
        used[g].add(r)
    return tuple(out)
