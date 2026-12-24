# SPDX-License-Identifier: MIT
"""Independent inventory replays, numerical checks and proof-by-certificate tests."""
from itertools import product
from random import Random
from reserve import F,curves,loss
from units import fetch,dispatch,D
from math import exp

def replay(cap,outputs,seq,size):
    inventory=list(cap)
    rows=0
    for j,withdrawal in enumerate(outputs):
        assert sum(withdrawal)==size
        assert all(0<=d<=i for d,i in zip(withdrawal,inventory,strict=True))
        inventory=[i-d for i,d in zip(inventory,withdrawal)]
        if j<len(seq):
            inventory=[min(c,i+p) for i,p,c in zip(inventory,seq[j],cap)]
        rows+=1
    assert rows==len(seq)+1

def offline(cap,seq):
    inventory=list(cap)
    for p in (*seq,[0]*len(cap)):
        target=[min(c,a) for c,a in zip(cap,p)]
        need=F(1)
        for j,t in enumerate(target):
            w=max(0,t-(cap[j]-inventory[j]))
            inventory[j]-=w
            need-=w
        assert need>=0
        for j,x in enumerate(inventory):
            take=min(x,need)
            inventory[j]-=take
            need-=take
        assert need==0 and min(inventory)>=0
        inventory=[min(b,r+a) for b,r,a in zip(cap,inventory,p)]

def check():
    rng=Random(7703)
    counts=[0,0,0]
    for s,c in curves():
        for k in range(4):
            cap=c.online(k)[1]
            oc=c.offline(k)[1]
            for seq in product(c.P,repeat=k):
                replay(cap,c.dispatch(k,seq),seq,1)
                offline(oc,seq)
                counts[0]+=1
        # Interior points, causally drawn by a fixed generator.
        for k in (5,11,21):
            cap=c.online(k)[1]
            oc=c.offline(k)[1]
            for _ in range(30):
                seq=[tuple((a+2*b)/3 for a,b in zip(rng.choice(c.P),rng.choice(c.P))) for _ in range(k)]
                replay(cap,c.dispatch(k,seq),seq,1)
                offline(oc,seq)
                counts[1]+=1
        pmin=min(v for p in c.P for v in p if v)
        r=1-F(s,5)
        first_on,first_off={2:(6,17),3:(4,10),4:(2,4)}[s]
        for k in range(100):
            x=c.online(k)[0]
            y=c.offline(k)[0]
            assert 1<=y<=x<=c.H
            A=5*(1-r**(k+1))/s
            B=F(5*(k+1),5+s*k)
            assert x>=A and y>=B
            assert (x==A)==(pmin>=(1-r**k)/s)==(k<first_on)
            assert (y==B)==(pmin>=B/5)==(k<first_off)
        if s==4:
            assert c.online(2)[0] <= F(5,4) < c.online(3)[0]
            assert 1+r+r**2+r**3 == F(1248,1000)
            assert abs(float(c.online(4)[0])-1.268672516185244)<1.e-13
            assert abs(float(c.offline(4)[0])-1.190622054665410)<1.e-13
    for s,P,X,Z in fetch():
        for k in (0,1,2,3,4):
            for seq in product(P,repeat=k):
                replay(Z[k],dispatch(Z,k,seq),seq,D)
                counts[2]+=1
        for k in (8,20,40):
            for _ in range(100):
                seq=[rng.choice(P) for _ in range(k)]
                replay(Z[min(k,len(Z)-1)],dispatch(Z,k,seq),seq,D)
                counts[2]+=1
        if s==2:
            assert X[8:10]==[2494,2510]
    print("vertex words, convex mixtures, whole-unit words",counts)
    l,r=1.,3.
    for _ in range(60):
        y=(l+r)/2
        if exp(y)>1+y+y*y:
            r=y
        else:
            l=y
    print('symmetric supremum',y,(1-exp(-y))*(1+1/y))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check()
