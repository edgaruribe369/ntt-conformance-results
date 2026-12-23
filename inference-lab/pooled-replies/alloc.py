# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Conditional short counts under balanced sampling. No network or training."""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb,prod
from fractions import Fraction as F
import json


def require(v):
    if not v:raise ArithmeticError("certificate failure")


@lru_cache(None)
def row(n,i,a):
    """Numerators for one active group. The denominator is C(n,i)."""
    return tuple(comb(a,r)*comb(n-a,i-r) if r<=i else 0 for r in range(a+1))


def counts(n,I,a):
    """Exact conditional PMF numerators for a specified allocation."""
    mass=[1]
    for i,d in zip(I,a):
        y=[0]*(len(mass)+d)
        for j,v in enumerate(row(n,i,d)):
            if v:
                for h,x in enumerate(mass):
                    y[j+h]+=v*x
        mass=y
    return mass


def allocations(n,g):
    if g==1:
        yield (n,)
    else:
        for x in range(n+1):
            for y in allocations(n-x,g-1):
                yield (x,)+y


def tails(mass):
    out=[0]*len(mass)
    h=0
    for i in reversed(range(len(mass))):
        h+=mass[i]
        out[i]=h
    return out


def laws(n,I):
    den=prod(comb(n,i) for i in I)
    rows={}
    for a in allocations(n,len(I)):
        w=counts(n,I,a)
        require(sum(w)==den and sum(j*x for j,x in enumerate(w))*n==den*sum(i*d for i,d in zip(I,a)))
        rows[a]=tails(w)
    return den,rows


@lru_cache(None)
def floor_counts(n,k):
    """Right tails of min(k,Bin(n,k/n)), each with denominator n**n."""
    v=[comb(n,j)*k**j*(n-k)**(n-j) for j in range(n+1)]
    return tuple(x if j<=k else 0 for j,x in enumerate(tails(v)))


def target(n,I,a):
    """Integer right tails for live count and the certified pooled floor."""
    k=min(I)
    active=[(i,d) for i,d in zip(I,a) if d]
    totals,slots=zip(*active)
    return tails(counts(n,totals,slots)),floor_counts(n,k)


def sample(n,I,a,x,rng=None):
    """Sample the pooled floor from an already observed live count x.

    I has the total number of short observations per group among its n
    independent observations, including live ones. a lists live multiplicities.
    The returned count determines the padded stream size. It does not assign
    padding to individual messages. Seeded RNGs are for reproducibility only.
    """
    from random import SystemRandom
    if not isinstance(n,int) or n<1 or not I or len(I)!=len(a) or sum(a)!=n:
        raise ValueError('need a nonempty balanced block')
    if any(type(v)!=int or not 0<=v<=n for v in (*I,*a,x)):
        raise ValueError('integer count outside the block')
    live,dest=target(n,I,a)
    bottom=live[x+1] if x<n else 0
    if bottom>=live[x]:
        raise ValueError('live count impossible with these totals')
    if rng is None:rng=SystemRandom()
    rank=rng.randrange(bottom*dest[0],live[x]*dest[0])
    y=sum(rank<t*live[0] for t in dest[1:])
    require(y<=x)
    return y


def interval_certificate(v,t):
    """Quantile coupling partitions, including every ordered integer rank."""
    d,c=v[0],t[0]
    hi=0
    mass=[0]*len(t)
    cuts=sorted({j*c for j in v}|{j*d for j in t}|{0},reverse=True)
    for upper,lower in zip(cuts,cuts[1:]):
        x=sum(lower<j*c for j in v[1:])
        y=sum(lower<j*d for j in t[1:])
        require(y<=x)
        mass[y]+=upper-lower
        hi+=1
    require(tails(mass)==[j*d for j in t])
    return hi


def enumerate_banks():
    banks=cases=intervals=hit=failed_common=0
    groups=[(n,g) for n in range(1,11) for g in (1,2,3)]
    groups+=[(n,4) for n in range(1,8)]
    for n,g in groups:
        for I in combinations_with_replacement(range(n+1),g):
            den,rows=laws(n,I)
            k=min(I)
            t=floor_counts(n,k)
            opt=[min(v[j] for v in rows.values()) for j in range(n+1)]
            require(opt[k+1:]==[0]*(n-k))
            require(all(o*t[0]>=b*den for o,b in zip(opt,t)))
            if I.count(k)>=n:
                require(all(o*t[0]==b*den for o,b in zip(opt,t)))
                hit+=1
            if g>=n:
                require(F(sum(opt[1:]),den)-F(sum(t[1:]),t[0])<=F(sum(I[:n]),n)-k)
            if not any(v[:k+1]==opt[:k+1] for v in rows.values()):
                failed_common+=1
            banks+=1
            for a,v in rows.items():
                intervals+=interval_certificate(v,t)
                cases+=1
    return dict(banks=banks,allocations=cases,quantile_intervals=intervals,
                at_least_n_minima=hit,no_single_minimizer_through_k=failed_common)


def checks():
    from random import Random
    rng=Random(20261222)
    tests=mean_checks=sharp=0
    for n in range(1,65):
        prev=F(-1)
        for k in range(n+1):
            t=floor_counts(n,k)
            pmf=F(comb(n,k)*k**k*(n-k)**(n-k),n**n)
            mean=F(sum(t[1:]),t[0])
            require(mean==k-k*F(n-k,n)*pmf)
            if k:
                require(mean/k>prev)
                prev=mean/k
            mean_checks+=1
            a=[1]*n
            I=[k]*n
            v,u=target(n,I,a)
            require(all(x*u[0]==y*v[0] for x,y in zip(v[:k+1],u[:k+1])))
            sharp+=1
    for _ in range(1000):
        n=rng.randint(2,35)
        g=rng.randint(2,20)
        I=[rng.randrange(n+1) for _ in range(g)]
        a=[0]*g
        for j in range(n):a[rng.randrange(g)]+=1
        x=sum(sum(rng.sample([1]*i+[0]*(n-i),z)) for i,z in zip(I,a))
        y=sample(n,I,a,x,rng)
        require(0<=y<=min(x,min(I)))
        tests+=1
    return dict(mean_and_ratio_cases=mean_checks,distinct_minima_cases=sharp,sampler_calls=tests)


def counterexample():
    n=4
    I=(2,3,3)
    den,rows=laws(n,I)
    opt=[min(v[j] for v in rows.values()) for j in (1,2)]
    mins=[[a for a,v in rows.items() if v[j+1]==z] for j,z in enumerate(opt)]
    require(not set(mins[0]).intersection(mins[1]))
    return dict(n=n,totals=I,denominator=den,minimum_tail_numerators=opt,
                minimizers_by_threshold=mins,optimum_mean=str(F(sum(opt),den)))


if __name__=='__main__':
    print(json.dumps(dict(scope='Exact integer comparisons. For one to three groups lengths 1 to 10, for four groups 1 to 7. All sorted totals and ordered live multiplicities. Extra sampler and mean checks use separate ranges.',
                          enumeration=enumerate_banks(),checks=checks(),
                          crossing=counterexample()),indent=2))
