# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent exact state enumeration with explicit inventories."""
from itertools import product
from random import Random
from relay import graph, solve, minimum, simulate, report_certificate


def oracle(d, b, kinds, sc, extra, lower, upper):
    cap=[c+extra for c in b]
    S=len(sc)
    m=len(kinds)
    states={tuple(cap)*S}
    for t,D in enumerate(d):
        next_states=set()
        for s in states:
            for a in range(lower[t],upper[t]+1):
                debit=[a if k=='A' else D-a if k=='B' else D for k in kinds]
                z=[s[j]-debit[j%m] for j in range(S*m)]
                if min(z)<0:
                    continue
                if t<len(d)-1:
                    z=[min(cap[j%m],v+sc[j//m][j%m][t]) for j,v in enumerate(z)]
                next_states.add(tuple(z))
        if not next_states:return False
        states=next_states
    return True


def verify(d,b,k,sc,ex,l=None,u=None,check_min=False):
    l=[0]*len(d) if l is None else l
    u=d if u is None else u
    g=graph(d,b,k,sc,l,u)
    y,c,_=solve(g,ex)
    expected=oracle(d,b,k,sc,ex,l,u)
    assert expected==(y is not None)
    if expected:
        assert simulate(d,b,k,sc,ex,y,l,u)
    else:
        assert c and all(g.edges[i].dst==g.edges[j].src for i,j in zip(c,c[1:]+c[:1]))
        assert sum(g.edges[i].w+ex*g.edges[i].a for i in c)<0
    if check_min:
        ans=minimum(g)
        ans2=minimum(g,'bisect')
        best=next(x for x in range(sum(d)+1) if oracle(d,b,k,sc,x,l,u))
        assert ans[0]==ans2[0]==best
        assert all(simulate(d,b,k,sc,a[0],a[1],l,u) for a in (ans,ans2))
        report_certificate(g,ans);report_certificate(g,ans2)


def tests():
    count=[0,0,0,0]
    # One scenario, 2 or 4 distinct links, two refills; all binary receipts,
    # all service profiles [0,1,2]^3 and opening capacities=1.
    for k in ('AB','AABB'):
        for g in product(range(2),repeat=2*len(k)):
            sc=[[g[2*i:2*i+2] for i in range(len(k))]]
            for d in product(range(3),repeat=3):
                verify(d,[1]*len(k),k,sc,0)
                count[0]+=1
    # Two scenarios with one receipt each and four links.
    for g in product(range(2),repeat=8):
        sc=[[g[4*s+i:4*s+i+1] for i in range(4)] for s in range(2)]
        for d in product(range(3),repeat=2):
            verify(d,[1]*4,'AABB',sc,0,check_min=True)
            count[1]+=1
    r=Random(903)
    for _ in range(2500):
        T=r.randint(1,5)
        d=[r.randrange(4) for _ in range(T)]
        k=r.choice(('AB','ABB','AABB','ABC','ABCC','AC','AABBC'))
        b=[r.randrange(4) for _ in k]
        sc=[[[r.randrange(4) for _ in range(T-1)] for _ in k] for _ in range(r.randint(1,3))]
        l=[r.randint(0,z) for z in d]
        u=[r.randint(a,z) for a,z in zip(l,d)]
        verify(d,b,k,sc,r.randrange(3),l,u,check_min=True)
        count[2]+=1
    # Fixed common split counterexample; each complete scenario feasible separately.
    # This example is searched systematically, not fabricated as empirical evidence.
    for g in product(range(2),repeat=4):
        d=(1,1);sc=[[g[:1],g[1:2]],[g[2:3],g[3:]]]
        if all(oracle(d,[1,1],'AB',[s],0,[0,0],d) for s in sc) and not oracle(d,[1,1],'AB',sc,0,[0,0],d):
            count[3]+=1
        verify(d,[1]*2,'AB',sc,0,check_min=True)
    print('exhaustive one scenario:',count[0])
    print('exhaustive two scenarios + minimum capacity:',count[1])
    print('seeded varied capacities, scenarios, shared links and eligibility:',count[2])
    print('tiny two-slot cases admitting each scenario separately but not jointly:',count[3])


if __name__=='__main__':tests()
