# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Seeded direct computations for the proofs, including integer burst paths."""
if not __debug__: raise RuntimeError("requires assertions enabled")
import burst,joint,meter
from random import Random
from itertools import accumulate,product
r=Random(2312)
ncheck=[0,0,0,0,0]
def burstpath(c,q,D,h,i,j):
    C=list(accumulate(c,initial=0))
    x=[-((C[i]-C[t])//q) if t<=i else h+(C[t]-C[i])//q for t in range(len(C))]
    a=[v-w for w,v in zip(x,x[1:])]
    slack=sum(a)-D
    assert slack>=0 and min(a)>=0
    for p in list(range(i))+list(range(j,len(a)))+list(range(i,j)):
        b=min(slack,a[p]);a[p]-=b;slack-=b
    assert sum(a)==D and sum(a[i:j])==min(D,h+(C[j]-C[i])//q)
    # Independent pairwise envelope checks in integer units.
    for t in range(len(a)):
        v=0
        for u in range(t+1,len(a)+1):
            v+=a[u-1]
            assert v*q<=C[u]-C[t]+q*h
    ncheck[0]+=1
def test_burst():
    for k in range(5000):
        n=r.randint(1,9)
        q=r.randint(1,23)
        c=[r.randrange(4*q) for _ in range(n)]
        y=[r.randrange(7) for _ in range(n)]
        D=r.randrange(sum(c)//q+1)
        h=r.randint(1,4)
        def value(i,j):
            return min(D,h+sum(c[i:j])//q)-sum(y[i:j]) if i<j else 0
        ans=(D-sum(y),max(value(0,j) for j in range(n+1)),max(value(i,n) for i in range(n+1)),max(value(i,j) for j in range(n+1) for i in range(j+1)))
        assert ans==burst.summarize(y,c,q,D,h)
        ncheck[1]+=1
        for i in range(n):
            for j in range(i+1,n+1):
                burstpath(c,q,D,h,i,j)
def random_meter(n):
    c=[r.randrange(3) for _ in range(n)]
    points=[tuple(accumulate(x,initial=0)) for x in product(*(range(t+1) for t in c))]
    seed=r.choice(points)
    a=[0]+[max(0,z-r.randrange(3)) for z in seed[1:]]
    b=[0]+[z+r.randrange(3) for z in seed[1:]]
    return (c,a,b),[p for p in points if all(l<=x<=u for l,x,u in zip(a,p,b))]
def draw(X,Y):
    return max(X[j]-X[i]-Y[j]+Y[i] for j in range(len(X)) for i in range(j+1))
def test_meters():
    for _ in range(4000):
        n=r.randrange(6)
        u,U=random_meter(n)
        v,V=random_meter(n)
        val,(i,j),x,y=joint.joint(u,v)
        assert val==max(draw(a,b) for a in U for b in V)
        assert tuple(x) in U and tuple(y) in V and val==x[j]-x[i]-y[j]+y[i]
        ncheck[2]+=1
        b=r.choice(V)
        fixed=[z-x for x,z in zip(b,b[1:])]
        values=set(draw(a,b) for a in U)
        assert values==set(range(min(values),max(values)+1))
        for t in values:
            d=meter.witness(fixed,*u,t)
            assert tuple(d) in U and draw(d,b)==t
            ncheck[3]+=1
def test_merge():
    def line():
        n=r.randint(1,4)
        c=[r.randrange(12) for _ in range(n)]
        q=r.randint(2,5)
        D=r.randrange(min(5,sum(c)//q)+1)
        h=r.randint(1,4)
        y=[r.randrange(4) for _ in range(n)]
        paths=[tuple(v-w for v,w in zip(a,y)) for a in product(range(D+1),repeat=n) if sum(a)==D and all(q*sum(a[i:j])<=q*h+sum(c[i:j]) for j in range(1,n+1) for i in range(j))]
        return burst.summarize(y,c,q,D,h),paths
    for _ in range(1000):
        a,A=line()
        b,B=line()
        paths=[x+y for x in A for y in B]
        x=paths[0]
        m=len(x)
        direct=(sum(x),max(sum(z[:j]) for z in paths for j in range(m+1)),max(sum(z[i:]) for z in paths for i in range(m+1)),max(sum(z[i:j]) for z in paths for j in range(m+1) for i in range(j+1)))
        assert direct==burst.merge(a,b)
        ncheck[4]+=1
test_burst()
test_meters()
test_merge()
print(ncheck)
