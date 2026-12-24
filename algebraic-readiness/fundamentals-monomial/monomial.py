# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact minimal prerequisite ideals via squarefree monomial intersections."""
from collections.abc import Iterable

def downsets(parents):
    n=len(parents); d={}
    if any(any(i==j or not 0<=j<n for j in p) for i,p in enumerate(parents)):
        raise ValueError("invalid prerequisite")
    while len(d)<n:
        ready=[i for i,p in enumerate(parents) if i not in d and all(j in d for j in p)]
        if not ready: raise ValueError("cycle")
        for i in ready:
            v=1<<i
            for j in parents[i]:v|=d[j]
            d[i]=v
    return tuple(d[i] for i in range(n))

def minimal(gens):
    """Divisibility antichain of squarefree monomials (encoded as masks)."""
    out=[]
    for g in sorted(set(gens),key=lambda x:(x.bit_count(),x)):
        if not any(h&g==h for h in out):out.append(g)
    return tuple(out)

def add_row(gens,row,down):
    """Intersect current ideal with (x^(down f) : f in row)."""
    return minimal(h|down[f] for h in gens for f in row)

def frontier(parents,rows):
    down=downsets(parents); n=len(down)
    rows=[frozenset(row) for row in rows]
    if any(any(not 0<=e<n for e in row) for row in rows):raise ValueError("row event")
    # Process smaller generator families first, order is algebraically immaterial.
    divisors=[minimal(down[e] for e in row) for row in rows]
    gens=(0,)
    peak=1
    for row in sorted(set(divisors),key=lambda r:(len(r),r)):
        gens=minimal(a|b for a in gens for b in row)
        peak=max(peak,len(gens))
        if not gens:break
    return gens,peak

def witness(h,parents,rows):
    """For a minimal admissible ideal, one uniquely hit row per maximal event.
    Return None if h is not admissible and inclusion-minimal; otherwise dict.
    """
    down=downsets(parents);n=len(down)
    if h<0 or h>>n:return None
    live=[i for i in range(n) if h>>i&1]
    if any(down[i]&h!=down[i] for i in live):return None
    sets=[sum(1<<e for e in set(row)) for row in rows]
    if any(not h&r for r in sets):return None
    maxima=[i for i in live if not any(i!=j and down[j]>>i&1 for j in live)]
    cert={}
    for e in maxima:
        idx=next((j for j,r in enumerate(sets) if r&h==1<<e),None)
        if idx is None:return None
        cert[e]=idx
    return cert
