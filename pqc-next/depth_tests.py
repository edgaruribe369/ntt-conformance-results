# SPDX-License-Identifier: MIT
from itertools import combinations
from random import Random
from plan import depth,plan

def split(a,b):
    # Merkle recursive split: left subtree is largest power of two < length
    return a+(1<<((b-a-1).bit_length()-1))

def lca(a,b,s,e):
    """Find least subtree of prefix recursive tree that contains [s,e)."""
    while b-a>1:
        m=split(a,b)
        if e<=m: b=m
        elif s>=m: a=m
        else: break
    return a,b

def cover(s,e):
    if e-s==1: return (s,e),(e,e)
    a,b=lca(0,e,s,e)
    m=split(a,b)
    return lca(a,m,s,m),lca(m,b,m,e)

def path_len(a,b,i):
    n=0
    while b-a>1:
        m=split(a,b)
        if i<m: b=m
        else: a=m
        n+=1
    return n

def oracle(s,e):
    C=cover(s,e)
    return max(path_len(a,b,i) for a,b in C for i in range(max(a,s),min(b,e)))

def valid(b,t,W,K,h,L):
    from tests import independent_ok
    if not independent_ok(b,t,W,K,10**9,L): return False
    prev=0
    for z in t:
        e=sum(c for a,c,v in b if a<=z)
        if oracle(prev,e)>h: return False
        prev=e
    return True

if __name__=='__main__':
    checked=0
    for e in range(1,150):
        for s in range(e):
            d=depth(s,e)
            assert d==oracle(s,e)
            if s+1<e:
                assert depth(s+1,e)<=d
                assert depth(s,e-1)<=d
            checked+=1
    print("recursive interval depth checks",checked)
    rng=Random(742)
    yes=0
    for n in range(1000):
        ages=sorted(rng.sample(range(6),rng.randint(1,4)))
        b=[(a,rng.randint(1,5),a+rng.randint(1,6)) for a in ages]
        t=list(range(ages[0],8))
        W,K,h=rng.randrange(5),rng.randrange(1,5),rng.randrange(4)
        L=6 if rng.randrange(2) else None
        p,cycle=plan(b,t,W,K,10**9,L,h)
        q=None
        for k in range(len(t)+1):
            q=next((S for S in combinations(t,k) if valid(b,S,W,K,h,L)),None)
            if q is not None: break
        assert (p is None)==(q is None)
        if p is not None:
            assert valid(b,p,W,K,h,L) and len(p)==len(q);yes+=1
        else: assert sum(e.bound for e in cycle)<0
    print("exact-depth schedules",1000,"feasible",yes,"infeasible",1000-yes)
