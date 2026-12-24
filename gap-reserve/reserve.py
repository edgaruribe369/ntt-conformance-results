# SPDX-License-Identifier: MIT
"""Exact-rational certificate verifier, capacity calculator and online dispatcher."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json

# Table 3, Zhou et al., Photonics Research 14 (2026), DOI 10.1364/PRJ.590895.
# Estimated rates in tenths of a kb/s. Only the parallel configuration is used.
WEIGHTS=(769,768,883,756,775)

def modes(rates,active):
    for S in combinations(range(len(rates)),active):
        t=sum(rates[i] for i in S)
        yield tuple(F(r,t) if i in S else F(0) for i,r in enumerate(rates))

def loss(z,p):
    return sum(max(F(0),x-y) for x,y in zip(z,p,strict=True))

def subsets(P):
    m=len(P[0])
    for mask in range(1<<m):
        row=tuple(mask>>i & 1 for i in range(m))
        v=min(sum(x*w for x,w in zip(row,p)) for p in P)
        yield row,v

class Curve:
    def __init__(self,P,record):
        if not __debug__:
            raise RuntimeError("Enable assertions")
        self.P=tuple(P)
        m=len(self.P[0])
        assert all(len(p)==m and min(p)>=0 and sum(p)==1 for p in self.P)
        self.H=sum(map(max,zip(*self.P)))
        rows=list(subsets(self.P))
        self.X=list(map(F,record['totals']))
        self.Z=[tuple(map(F,z)) for z in record['vectors']]
        assert len(self.Z)==len(self.X)==len(record['dual'])+1
        assert self.X[0]==1 and self.X[-1]==self.H
        self.lines=[]
        for i,dual in enumerate(record['dual']):
            weights={int(k):F(v) for k,v in dual.items()}
            assert all(0<=mask<len(rows) for mask in weights)
            assert min(weights.values())>=0 and sum(weights.values())==1
            cover=[sum(w*rows[k][0][j] for k,w in weights.items()) for j in range(m)]
            a=min(cover)
            b=sum(w*rows[k][1] for k,w in weights.items())
            assert self.X[i]<self.X[i+1] and 0<=a<1
            assert all(x<=y for x,y in zip(self.Z[i],self.Z[i+1]))
            for k in (i,i+1):
                z=self.Z[k]
                assert len(z)==m and min(z)>=0 and sum(z)==self.X[k]
                assert max(loss(z,p) for p in self.P)==a*self.X[k]-b
            self.lines.append((a,b))

    def at(self,x):
        assert 1<=x<=self.H
        for i,(a,b) in enumerate(self.lines):
            if x<=self.X[i+1]:
                w=F(x-self.X[i],self.X[i+1]-self.X[i])
                z=tuple(l+w*(r-l) for l,r in zip(self.Z[i],self.Z[i+1]))
                return a*x-b,z
        raise ValueError('nontrivial menu required')

    def online(self,k):
        assert k>=0
        x=F(1)
        for _ in range(k):
            x=1+self.at(x)[0]
        return x,self.at(x)[1]

    def offline(self,k):
        assert k>=0
        x=max(F((k+1)-k*b,(k+1)-k*a) for a,b in self.lines)
        h,z=self.at(x)
        assert x==1+k*(1-x+h)
        return x,z

    def dispatch(self,k,receipts):
        """Yield withdrawal vectors before reading each next refill. Use rationals.
        Inputs must be in the convex hull. Caller is responsible for that premise."""
        C,cap=self.online(k)
        free=(F(0),)*len(cap)
        it=iter(receipts)
        x=F(1)
        for t in range(k+1):
            h,target=self.at(x)
            need=F(1)
            draw=[]
            for a,b in zip(free,target):
                assert 0<=a<=b
                d=min(b-a,need)
                draw.append(d)
                need-=d
            assert need==0 and sum(draw)==1
            yield tuple(draw)
            if t<k:
                p=next(it)
                assert len(p)==len(free) and sum(p)==1 and min(p)>=0
                free=tuple(max(F(0),a+b-c) for a,b,c in zip(free,draw,p))
                assert sum(free)<=h
                x=1+h

def curves():
    records=json.loads((Path(__file__).parent/'certificates.json').read_text())
    for s in (2,3,4):
        yield s,Curve(modes(WEIGHTS,s),records[str(s)])

if __name__=='__main__':
    for s,c in curves():
        print('active',s,'limit',float(c.H),'segments',len(c.lines))
        print('knots',*[round(float(v),9) for v in c.X])
        print('slopes',*[str(a) for a,b in c.lines])
        for k in (1,2,3,4,8,16,32):
            off=c.offline(k)[0]
            on=c.online(k)[0]
            print(k,*(format(float(x),'.9f') for x in (off,on,100*(on/off-1))))
