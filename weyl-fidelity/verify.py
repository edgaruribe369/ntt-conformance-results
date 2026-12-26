"""Exact tests of minimal frames, score moments and omitted blocks."""
# SPDX-License-Identifier: MIT
from itertools import product
from math import prod,gcd
from fractions import Fraction as Q
from collections import Counter
from score import decomposition,score
from frames import frames

def syndrome(L,v,d,m):
    return tuple(sum(row[i]*v[i+m]-row[i+m]*v[i] for i in range(m))%d
                 for row in L)

def test(d,m):
    parts=list(decomposition(d))
    p=parts[0][0]
    q=p**m
    settings=list(frames(d,m))
    count=len(settings)
    assert count==prod(h**m+(h//r)**m for r,h in parts)
    ys=list(product(range(d),repeat=m))
    scores={y:score(d,y) for y in ys}
    assert min(z for s,z in scores.values())==0
    assert max(z for s,z in scores.values())==1
    coverage=Counter()
    for L in settings:
        assert all(not any(syndrome(L,x,d,m)) for x in L)
        labelset={tuple(sum(a*b for a,b in zip(y,col))%d for col in zip(*L))
                  for y in ys}
        assert len(labelset)==d**m
        coverage.update(labelset)
    for v in product(range(d),repeat=2*m):
        if gcd(d,*v)==1:
            assert coverage[v]==1
        laws=Counter(scores[syndrome(L,v,d,m)] for L in settings)
        assert sum(s*k for (s,z),k in laws.items())==count*int(not any(v))
        assert sum(z*k for (s,z),k in laws.items())==Q(count*(1+q*int(not any(v))),q+1)
        second=sum(s*s*k for (s,z),k in laws.items())/count
        theory=Q(1)
        for r,h in parts:
            B=r**m
            H=(h//gcd(h,*v))**m
            if H>1:
                theory*=(Q(B*(B+1),H)+Q(B**3,H**4))/(B*B+B+1)
        assert theory==second
        if any(v):
            assert second<=Q(1,q)
    for b in range(2,d+1):
        if d%b: continue
        primes=list(decomposition(b))
        f=[]
        for x in product(range(0,d,d//b),repeat=m):
            for signs in product([0,1],repeat=len(primes)):
                shift=sum(a*(d//r) for a,(r,h) in zip(signs,primes))%d
                f.append((x+(shift,)+(0,)*(m-1),(-1)**sum(signs)))
        assert len(f)==len(set(v for v,w in f))==2**len(primes)*b**m
        missing=0
        for L in settings:
            law=Counter()
            for v,w in f:
                law[syndrome(L,v,d,m)]+=w
            erased=all(not (z%b) for row in L for z in row[m:])
            assert any(law.values())==erased
            missing+=erased
        assert missing==prod((h//gcd(b,h))**m if b%r==0 else h**m+(h//r)**m
                             for r,h in parts)
    print(d,m,d**m,count,d**(2*m),Q(1,d**m*2**(len(parts)-1)))

if __name__=='__main__':
    if not __debug__: raise SystemExit('enable assertions')
    print('d m D frames Bell_labels single_missing_diameter')
    for d,m in ([(x,1) for x in range(2,17)]+[(2,2),(2,3),(2,4),(3,2),(3,3),
                    (4,2),(4,3),(5,2),(6,2),(8,2),(9,2)]):
        test(d,m)
