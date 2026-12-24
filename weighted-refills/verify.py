# SPDX-License-Identifier: MIT
"""Exact verification of three services with two refills."""
from fractions import Fraction as F
from itertools import product, combinations
from random import Random

if not __debug__:
    raise RuntimeError("Assertions required")

P=((40,28,44,0,28),(0,40,40,32,28),(28,43,27,2,40),
   (36,0,36,36,32),(33,40,3,36,28))
T=F(22,15)
I=range(5)
sets=[s for j in range(6) for s in combinations(I,j)]
def ss(x,S): return sum(x[i] for i in S)
def profile(menu):
    assert all(len(p)==5 and min(p)>=0 and sum(p)==140 for p in menu)
    return {S:min(ss(p,S) for p in menu) for S in sets}
V=profile(P)
def theta(menu):
    if profile(menu)!=V:
        raise ValueError('Different subset minima')
    return min(T,min(p[2]+2*p[3] for p in menu)-29)

def extra(t): return (30-t,43,29-t,t,38+t)
def mix(x,y,w): return tuple(a+(b-a)*w for a,b in zip(x,y,strict=True))
def residual(x,p): return tuple(max(u-v,0) for u,v in zip(x,p,strict=True))
def endpoints():
    for d,l,h in [(31,(1121,1227,1116,762,979),(1132,1216,1083,784,968)),
                  (15,(541,593,540,368,473),(552,582,507,390,462))]:
        yield tuple(F(i,d) for i in l),tuple(F(i,d) for i in h)

def segment(s):
    return (30-s,43,29+T-2*s,s,38-T+2*s)

class Plan:
    """Pass the clipped statistic t. Optional K restricts the T-case to K targets."""
    def __init__(self,t,K=None):
        assert 0<=t<=T
        self.t=t=F(t)
        self.K=K
        if K is not None:
            assert t==T and type(K)==int and K>=1
            t-=31*T/(31*K-15)
        self.u=t
        self.a=a=(865-5*t)/31
        self.b=b=109-3*a
        self.x=(a,a,a+3,b,28)
        self.g=(1232-3*t)/31
        self.w=2*self.g-27
        self.l=self.w-a
        (lo,hi),(lo1,hi1)=endpoints()
        self.low=mix(lo,lo1,t/T)
        self.high=mix(hi,hi1,t/T)
        if K==1:
            assert self.high==self.low
        cap=list(map(max,zip(self.low,self.high,self.x)))
        assert sum(cap)<=140+self.g
        cap[0]+=140+self.g-sum(cap)
        self.cap=tuple(cap)
    def target(self,p):
        from math import ceil
        assert len(p)==5 and sum(p)==140 and all(ss(p,S)>=V[S] for S in sets)
        assert p[2]+2*p[3]>=29+self.t
        if self.K==1:
            return self.low
        u=max(self.l,self.b-p[3])
        if self.K:
            step=T-self.u
            assert (self.K-1)*step==self.b-self.l
            u=self.l+step*ceil((u-self.l)/step)
        assert self.l<=u<=self.b
        return mix(self.low,self.high,(u-self.l)/(self.b-self.l))

def corners():
    for c in (Plan(0),Plan(T),Plan(T,1)):
        assert 0<c.l<=c.b and sum(c.x)==140 and min(c.x)>=0
        assert c.a<=c.w and c.low[3]==c.l and c.high[3]==c.b
        for S in sets:
            assert ss(c.x,S)-V[S]<=c.a
            if 3 in S:
                lower=V[S]
                if S==(0,2,3): lower=V[(0,3)]+V[(2,3)]
                if S==(2,3):
                    assert ss(c.x,S)+c.b-29-c.u==c.w
                else:
                    assert ss(c.x,S)+c.b-lower<=c.w-(T-c.u)
        for y in (c.low,c.high):
            assert sum(y)+y[3]==140+c.w
            assert all(y[i]>=c.x[i] for i in I if i!=3)
            assert all(ss(y,S)-V[S]<=c.g for S in sets)
        assert sum(c.cap)==140+c.g
        print('parameter',c.u,'first',c.x,'cost',sum(c.cap))
    assert profile(P+(extra(0),extra(2),segment(0),segment(T)))==V
    assert theta(P)==theta(P+(segment(0),segment(T)))==T
    assert [V[S] for S in ((1,3,4),(0,2,4),(0,2,3),(0,1,2))]==[56,64,57,72]
    assert [V[S] for S in ((2,3),(1,),(0,4),(4,),(2,4))]==[29,0,28,28,31]

def draw(stock,limits,d):
    after=[]
    for n,u in zip(stock,limits,strict=True):
        assert 0<=u<=n
        take=min(d,u)
        after.append(n-take)
        d-=take
    assert d==0
    return tuple(after)

def replay(cap,x,y,p,q,d):
    # y is an upper bound on free space, not a prescribed withdrawal.
    assert sum(x)==d and min(x)>=0 and all(i<=j for i,j in zip(x,cap))
    s=tuple(min(c,c-u+w) for c,u,w in zip(cap,x,p,strict=True))
    assert all(i<=j for i,j in zip(y,cap))
    post=draw(s,[n+u-c for n,u,c in zip(s,y,cap,strict=True)],d)
    pre=tuple(min(c,n+w) for c,n,w in zip(cap,post,q,strict=True))
    draw(pre,pre,d)

def whole():
    from math import ceil
    plans=[
        [(139,119,108,78,95),(83,83,92,78,84),(108,113,104,78,95),
         (108,119,108,73,95),(108,119,108,73,95),(108,119,108,73,95),
         (108,118,108,74,95)],
        [(138,120,108,79,95),(85,85,87,79,84),(111,117,101,79,92),
         (109,119,108,74,95),(104,120,108,73,95),(109,119,108,74,95),
         (111,116,99,79,93),(109,114,102,79,95)]]
    for menu,(cap,x,*Y) in zip((P,P+(extra(0),)),plans,strict=True):
        assert sum(cap)==ceil(3*sum(Plan(theta(menu)).cap))
        modes=[tuple(3*w for w in p) for p in menu]
        for p,y in zip(modes,Y,strict=True):
            for q in modes:
                replay(cap,x,y,p,q,420)
        print('whole',sum(cap),'words',len(modes)**2)

def trial():
    rng=Random(19191)
    for n in range(61):
        menu=P+(extra(F(n,30)),)
        c=Plan(theta(menu))
        assert c.t==min(T,F(n,30))
        for p,q in product(menu,repeat=2):
            replay(c.cap,c.x,c.target(p),p,q,140)
    print('parameter words',61*36)
    hull=P+(segment(0),segment(T))
    for K in [None,1,2,3,4,8,16,32,64,128]:
        c=Plan(T,K)
        assert c.g==F(198,5)+(F(22,5*(31*K-15)) if K else 0)
        cases=list(hull)+[segment(T*i/500) for i in range(501)]
        def rnd():
            return mix(rng.choice(hull),rng.choice(hull),F(rng.randrange(1001),1000))
        cases.extend(rnd() for _ in range(500))
        targets=set()
        for p in cases:
            y=c.target(p)
            r=residual(c.x,p)
            assert sum(y)>=140+sum(r) and all(u<=v for u,v in zip(r,y))
            assert all(ss(y,S)<=c.g+V[S] for S in sets)
            targets.add(y)
            replay(c.cap,c.x,y,p,rnd(),140)
        if K:
            assert len(targets)==K
        print('K',K,'cost',sum(c.cap),'sampled targets',len(targets),'cases',len(cases))

if __name__=='__main__':
    print('subset minima',list(V.values()))
    corners()
    whole()
    trial()
