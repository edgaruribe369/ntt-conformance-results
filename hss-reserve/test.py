# SPDX-License-Identifier: MIT
from reserve import *
from itertools import product
from random import Random

def comps(t,n):
    if n==1:yield (t,);return
    for x in range(t+1):
        for y in comps(t-x,n-1):yield (x,)+y

def brute_setup(scope):
    # Enumerate unit jobs' eligible sets from explicit scope structure.
    d,ch=scope
    if not ch:return [(0,)]*d,1
    jobs=[];n=0
    for c in ch:
        a,k=brute_setup(c)
        jobs.extend(tuple(x+n for x in j) for j in a)
        n+=k
    return jobs+[tuple(range(n))]*d,n

def brute_assign(jobs,x,h,f):
    # Independent: for every failed module set, recursively assign units.
    for dead in combinations(range(len(x)),min(f,len(x))):
        avail=[0 if i in dead else q*h for i,q in enumerate(x)]
        order=sorted(jobs,key=lambda j:sum(avail[i]>0 for i in j))
        from functools import lru_cache
        @lru_cache(None)
        def go(k,l):
            if k==len(order):return True
            for i in order[k]:
                if l[i]>0:
                    v=list(l);v[i]-=1
                    if go(k+1,tuple(v)):return True
            return False
        if not go(0,tuple(avail)):return False
    return True

def tree(r,n,depth=0):
    if n==1:return (0,[])
    k=r.randrange(1,n)
    return (r.randrange(0,4),[tree(r,k,depth+1),tree(r,n-k,depth+1)])

rng=Random(6601)
cases=0;vectors=0;oracle=0;impossible=0
for trial in range(360):
    s=tree(rng,rng.randrange(2,7))
    f=rng.randrange(0,3);h=rng.randrange(1,4)
    jobs,n=brute_setup(s)
    try:v,d=solve(s,h,f)
    except ValueError:
        assert any(len(set(j))<=f for j in jobs)
        impossible+=1;continue
    assert check(s,v,h,f)
    assert brute_assign(jobs,v,h,f);oracle+=1
    # Search every vector through optimum plus one, checking more than totals.
    pref=prefixes(v)
    for t in range(sum(v)+2):
        if t>9:break
        for q in comps(t,n):
            vectors+=1
            valid=check(s,q,h,f)
            if trial<100 or rng.random()<0.002:
                assert valid==brute_assign(jobs,q,h,f);oracle+=1
            if valid:
                assert all(a<=b for a,b in zip(pref,prefixes(q)))
    cases+=1
print(f'{cases} feasible and {impossible} impossible trees; {vectors} allocation checks; {oracle} independent assignment checks')
# Exhaustive universal water-fill comparison at equal totals.
c=0
for n in range(2,5):
    for x in product(range(3),repeat=n):
        px=prefixes(x)
        for t in range(sum(x),sum(x)+3):
            y=prefixes(water(x,t))
            for z in comps(t,n):
                pz=prefixes(z)
                if all(a<=b for a,b in zip(px,pz)):
                    assert all(a<=b for a,b in zip(y,pz))
                    c+=1
print(c,'weak-majorization extensions checked')
