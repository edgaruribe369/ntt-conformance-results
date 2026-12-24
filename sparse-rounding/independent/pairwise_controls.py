# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent endpoint-rounding, strict budget, and stock-fit controls."""
from fractions import Fraction as Q
from itertools import product
from math import ceil
from random import Random
from inventory import HALF, integer_sizing, physical_replay


def endpoint(a, p_i, p_j, lo):
    assert lo <= a < lo+1
    assert 0 < p_i < 1 and 0 < p_j < 1
    small = -min(p_i, 1-p_j)
    large = min(1-p_i, p_j)
    assert large-small <= 1
    good=[d for d in (small,large) if lo <= a-d < lo+1]
    assert good
    # Independent convention favors the smaller movement, then negative.
    delta=min(good,key=lambda d:(abs(d),d))
    return delta, a-delta


def split(state, x, lo=-HALF, orient=None):
    orient={} if orient is None else orient
    before=dict(state)
    state=dict(state)
    floor=[v//1 for v in x]
    p=[v-y for v,y in zip(x,floor)]
    active={i for i,a in enumerate(p) if 0<a<1}
    touched=set()
    while active:
        assert len(active)>=2
        i,j=sorted(active)[:2]
        edge=orient.get((i,j),(i,j))
        assert edge in ((i,j),(j,i))
        u,v=edge
        delta,new=endpoint(state.get(edge,Q(0)),p[u],p[v],lo)
        p[u]+=delta
        p[v]-=delta
        state[edge]=new
        touched.add(edge)
        active={k for k in active if 0<p[k]<1}
    g=tuple(y+int(a) for y,a in zip(floor,p))
    assert sum(g)==sum(x) and all(y<=a<=ceil(b) for y,a,b in zip(floor,g,x))
    assert all(lo<=a<lo+1 for a in state.values())
    assert all(state[e]==a for e,a in before.items() if e not in touched)
    z_b=[Q(0)]*len(x)
    z_a=[Q(0)]*len(x)
    for (i,j),v in before.items():
        z_b[i]+=v
        z_b[j]-=v
    for (i,j),v in state.items():
        z_a[i]+=v
        z_a[j]-=v
    assert all(b+x_i-g_i==a for a,b,x_i,g_i in zip(z_a,z_b,x,g))
    # Each operation fixes >=1 fractional coordinate, last fixes both.
    assert len(touched) <= max(0,sum(0<a-y<1 for a,y in zip(x,floor))-1)
    return g,state,frozenset(touched)


def cut(touched,members):
    return tuple(e for e in touched if (e[0] in members) != (e[1] in members))


def allowance(twice,strict):
    return max(0,(twice-1)//2 if strict else twice//2)


def new_edge_twice(edge,members,lo):
    # Incoming (head in members) has discrepancy sign -.
    return int(2*(lo+1 if edge[1] in members else -lo))


def direct_budget(touches,members,lo):
    assert lo in (-HALF,Q(0))
    old=set()
    peak=0
    for a,touched in enumerate(touches):
        used=set()
        for later in touches[a:]:
            used.update(cut(later,members))
            twice=2*len(used&old)
            strict=bool(used&old)
            for e in used-old:
                twice+=new_edge_twice(e,members,lo)
                strict|=e[1] in members
            peak=max(peak,allowance(twice,strict))
        old.update(cut(touched,members))
    twice=sum(new_edge_twice(e,members,lo) for e in old)
    strict=any(e[1] in members for e in old)
    return allowance(twice,strict),peak


def fast_budget(touches,members,lo):
    first={}
    last={}
    n=len(touches)
    for t, touched in enumerate(touches):
        for e in cut(touched,members):
            first.setdefault(e,t)
            last[e]=t
    jumps=[0]*(n+1)
    flag=[0]*(n+1)
    initial=0
    init_strict=False
    for e,f in first.items():
        l=last[e]
        w=new_edge_twice(e,members,lo)
        incoming=e[1] in members
        initial+=w
        init_strict|=incoming
        jumps[0]+=w
        jumps[f+1]+=2-w
        jumps[l+1]-=2
        flag[0 if incoming else f+1]+=1
        flag[l+1]-=1
    doubled=0
    strict=0
    peak=0
    for w,s in zip(jumps[:-1],flag[:-1]):
        doubled+=w
        strict+=s
        assert doubled>=0 and strict>=0
        peak=max(peak,allowance(doubled,bool(strict)))
    return allowance(initial,init_strict),peak


def naive_budget(touches,members):
    count=len({edge for step in touches for edge in cut(step,members)})
    return count//2,count


def make_rational(rng,n):
    # Random nonintegral support may be any subset, including empty.
    x=[Q(rng.randrange(0,9)) for _ in range(n)]
    F=rng.sample(range(n),rng.randrange(n+1))
    if len(F)>=2:
        denominator=rng.randrange(2,11)
        rem=[rng.randrange(1,denominator) for _ in F[:-1]]
        rem.append(-sum(rem)%denominator)
        for i,j in zip(F,rem):
            x[i]+=Q(j,denominator)
    assert sum(x)%1==0
    return tuple(x)


def check_endpoints():
    cases=0
    for lo in (-HALF,Q(0)):
        for p_i,p_j in product((Q(i,20) for i in range(1,20)), repeat=2):
            for a in (lo+Q(i,80) for i in range(80)):
                d,new=endpoint(a,p_i,p_j,lo)
                q_i,q_j=p_i+d,p_j-d
                assert 0<=q_i<=1 and 0<=q_j<=1
                assert q_i in (0,1) or q_j in (0,1)
                assert lo<=new<lo+1
                cases+=1
    print("endpoint cases",cases)


def check_paths():
    rng=Random(89805)
    nodes=0
    links=0
    intervals=0
    improved_open=0
    improved_cap=0
    for lo in (-HALF,Q(0)):
        for _ in range(200):
            n=rng.randrange(2,10)
            T=rng.randrange(1,16)
            state={}
            xs,gs,touches=[],[],[]
            for t in range(T):
                x=make_rational(rng,n)
                g,state,touched=split(state,x,lo)
                xs.append(x)
                gs.append(g)
                touches.append(touched)
                nodes+=1
            for _ in range(8):
                members=set(rng.sample(range(n),rng.randrange(n+1)))
                I,C=fast_budget(touches,members,lo)
                assert (I,C)==direct_budget(touches,members,lo)
                assert C>=I
                real=[sum(x[i] for i in members) for x in xs]
                rounded=[sum(g[i] for i in members) for g in gs]
                acc=[Q(0)]
                for x,g in zip(real,rounded):
                    acc.append(acc[-1]+g-x)
                old=set()
                for a,touched in enumerate(touches):
                    used=set()
                    for b in range(a,T):
                        used.update(cut(touches[b],members))
                        twice=2*len(used&old)
                        strict=bool(used&old)
                        for e in used-old:
                            twice+=new_edge_twice(e,members,lo)
                            strict|=e[1] in members
                        err=acc[b+1]-acc[a]
                        assert err<Q(twice,2) if strict else err<=Q(twice,2)
                        assert err//1<=allowance(twice,strict)<=C
                        intervals+=1
                    old.update(cut(touched,members))
                assert max(acc)//1<=I
                receipts=[rng.randrange(0,48) for _ in xs]
                floor=rng.randrange(0,4)
                opening,cap=integer_sizing(receipts,real,floor)
                physical_replay(receipts,real,opening,cap,floor)
                physical_replay(receipts,rounded,opening+I,cap+C,floor)
                if lo==-HALF:
                    v_i,v_c=naive_budget(touches,members)
                    improved_open+=I<v_i
                    improved_cap+=C<v_c
                links+=1
    print("exact paths 400 nodes",nodes,"links",links,"explicit strict interval checks",intervals)
    print("symmetric strict opening improvements",improved_open,
          "capacity improvements",improved_cap,"of 1600 links")


def connected_members(n,graph):
    for m in range(1,1<<n):
        S={j for j in range(n) if m>>j&1}
        seen={min(S)}
        while True:
            update={j for i,j in graph if i in seen and j in S}
            update.update(i for i,j in graph if j in seen and i in S)
            if update<=seen:
                break
            seen.update(update)
        if seen==S:
            yield S


def check_pseudoforest():
    rng=Random(98129)
    members_count=0
    nodes=0
    for n in range(2,10):
        # Orient a rooted binary tree away from root.
        tree=tuple(((i-1)//2,i) for i in range(1,n))
        # And orient a single cycle with appended leaves away from cycle.
        graphs=[tree]
        if n>=3:
            r=max(3,n//2)
            cycle=tuple((i,(i+1)%r) for i in range(r))
            graph=cycle+tuple((i%r,i) for i in range(r,n))
            graphs.append(graph)
        for graph in graphs:
            orientation={tuple(sorted(e)):e for e in graph}
            for rep in range(8):
                state={}
                xs=[]
                gs=[]
                touches=[]
                for _ in range(18):
                    i,j=rng.choice(graph)
                    f=Q(rng.randrange(1,20),20)
                    x=[Q(0)]*n
                    x[i],x[j]=f,1-f
                    g,state,touched=split(state,x,Q(0),orientation)
                    xs.append(x)
                    gs.append(g)
                    touches.append(touched)
                    nodes+=1
                for S in connected_members(n,graph):
                    I,C=fast_budget(touches,S,Q(0))
                    assert I==0
                    assert (I,C)==direct_budget(touches,S,Q(0))
                    excess=Q(0)
                    for x,g in zip(xs,gs):
                        excess+=sum(g[i]-x[i] for i in S)
                        assert excess<1
                    members_count+=1
    print("oriented pseudoforest pair nodes",nodes,"connected membership controls with zero opening",members_count)


def check_branches():
    rng=Random(58204)
    nodes=0
    for lo in (-HALF,Q(0)):
        for _ in range(120):
            n=rng.randrange(2,11)
            state={}
            for _ in range(4):
                _,state,_=split(state,make_rational(rng,n),lo)
            saved=state.copy()
            for branch in range(4):
                child=state
                for _ in range(5):
                    _,child,_=split(child,make_rational(rng,n),lo)
                    nodes+=1
                assert state==saved
    print("independent branching continuation nodes",nodes)


def check_matching_sharp():
    """Sparse matching with an exponential transversal link family."""
    controls=0
    for p in range(2,10):
        n=2*p
        xs=[]
        touches=[]
        for j in range(p):
            xs.append(tuple(HALF if i in (2*j,2*j+1) else Q(0) for i in range(n)))
            touches.append(((2*j,2*j+1),))
        cap=ceil(Q(p,2))
        for selection in product((0,1),repeat=p):
            members={2*j+selection[j] for j in range(p)}
            # Every integral support-preserving schedule selects such a
            # transversal, and the physical link for its selected set exists.
            physical_replay([0]*p,[HALF]*p,cap,cap,0)
            physical_replay([p]+[0]*(p-1),[HALF]*p,0,cap,0)
            opening,capacity=integer_sizing([0]*p,[1]*p,0)
            assert opening-cap==p//2==capacity-cap
            _,capacity=integer_sizing([p]+[0]*(p-1),[1]*p,0)
            assert capacity-cap==p//2
            # The all-tail choice attains the symmetric weak endpoint bound;
            # links with an open endpoint have no larger certificate.
            I,C=fast_budget(touches,members,-HALF)
            assert I<=p//2 and C<=p//2
            if not any(selection):
                assert I==p//2==C
            controls+=1
    print("matching-transversal sharpness exact controls",controls)


if __name__=='__main__':
    check_endpoints()
    check_paths()
    check_pseudoforest()
    check_branches()
    check_matching_sharp()
