"""Independent finite tests of rank-m ring lines and arbitrary stabilizers.
Run with Python 3.10+ and assertions enabled. No dependencies.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd


def check_ring(p, e, polynomial):
    # Coefficients in ascending powers, monic leading 1 suppressed.
    m = len(polynomial)
    d, q = p**e, p**m
    order = d**m
    ring = list(product(range(d), repeat=m))
    def mul(a, b):
        u = [0]*(2*m-1)
        for i in range(m):
            for j in range(m):
                u[i+j] += a[i]*b[j]
        for k in range(2*m-2, m-1, -1):
            for j in range(m):
                u[k-m+j] -= u[k]*polynomial[j]
        return tuple(t%d for t in u[:m])
    def sub(a,b):
        return tuple((x-y)%d for x,y in zip(a,b))
    def depth(v):
        return gcd(d,*v)
    zero, one = (0,)*m, (1,)+(0,)*(m-1)
    mult = {(x,y):mul(x,y) for x in ring for y in ring}
    diff = {(x,y):sub(x,y) for x in ring for y in ring}
    # Top-coefficient bilinear form, and the claimed units.
    for x in ring:
        assert (one in {mult[x,y] for y in ring}) == (depth(x)==1)
        assert any(mult[x,y][-1] for y in ring) == (x!=zero)
    lines = [(one,x) for x in ring]+[(x,one) for x in ring if depth(x)>1]
    n = len(lines)
    assert n == q**e + q**(e-1)
    val = {x:(d//depth(x))**m for x in ring}
    scores = {x:Q(-q,val[x]**2) if x!=zero else Q(1) for x in ring}
    for x,y in product(ring,repeat=2):
        observations = Counter(diff[mult[a,y], mult[b,x]] for a,b in lines)
        r = max(val[x],val[y])
        if r==order:
            assert observations[zero] == 1
        assert sum(scores[z]*v for z,v in observations.items()) == n*int(r==1)
        moment = sum(scores[z]**2*v for z,v in observations.items())/n
        target = Q(1) if r==1 else (Q((q+1)*q,r)+Q(q**3,r**4))/(q*q+q+1)
        assert moment==target
    # Missing-line witness in the symplectic convention.
    for j in range(1,e+1):
        shift=(p**(e-1),)+(0,)*(m-1)
        support=[x for x in ring if depth(x) % p**(e-j)==0]
        assert len(support) == q**j
        kept=0
        for a,b in lines:
            if depth(b)%p**j==0:
                continue
            kept+=1
            assert Counter(diff[mult[a,zero],mult[b,x]] for x in support)==Counter(
                diff[mult[a,shift],mult[b,x]] for x in support)
        assert kept == n-q**(e-j)
    print('p,e,m',p,e,m,'labels',order**2,'directions',n)


def all_stabilizers():
    # Exhaustive enumeration over (Z/4)^4 by isotropic extensions.
    v = list(product(range(4),repeat=4))
    def code(x):
        return sum((t%4)<<(2*(3-i)) for i,t in enumerate(x))
    add=[[code(x+y for x,y in zip(a,b)) for b in v] for a in v]
    pairing=[[sum(a[j]*b[2+j]-a[2+j]*b[j] for j in range(2))%4
              for b in v] for a in v]
    frontier = {frozenset({0})}
    visited = set()
    orders = Counter()
    noise = [a for a in range(1,256) if add[a][a]==0]
    while frontier:
        L = frontier.pop()
        visited.add(L)
        if len(L)==16:
            zero = (0,)*len(L)
            syndromes=Counter(tuple(pairing[x][a] for x in L) for a in noise)
            s = syndromes.pop(zero)+1
            assert s in {4,8,16} and all(v==s for v in syndromes.values())
            primitive = sum(add[a][a]!=0 for a in L)
            assert primitive <= 12
            orders[s,primitive]+=1
            continue
        for y in range(1,256):
            if y in L or any(pairing[x][y] for x in L):
                continue
            u = set(L)
            z = y
            while z not in L:
                u.update(add[x][z] for x in L)
                z = add[z][y]
            assert len(u)<=16
            child = frozenset(u)
            if child not in visited:
                frontier.add(child)
    assert set(orders)=={(4,12),(8,8),(16,0)}
    print('Z4 rank two maximal isotropic subgroups (torsion, primitive):',dict(orders))


if __name__=='__main__':
    if not __debug__: raise SystemExit('enable assertions')
    for case in [(2,2,(1,1)),(2,3,(1,1)),(3,2,(1,0)),(2,2,(1,1,0))]:
        check_ring(*case)
    all_stabilizers()
