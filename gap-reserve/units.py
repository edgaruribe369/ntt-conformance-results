# SPDX-License-Identifier: MIT
"""Whole-unit certificates for the three five-store menus."""
from math import ceil
from reserve import F, WEIGHTS, Curve, modes, loss, Path, json

D=1000

def quantize(p):
    counts=[int(x*D) for x in p]
    order=sorted(range(len(p)),key=lambda i:counts[i]-D*p[i])
    for i in order[:D-sum(counts)]:
        counts[i]+=1
    assert sum(counts)==D
    return tuple(counts)

def recurrence(s,curve):
    # A continuous dual implies an integer lower bound. An odd pair
    # constraint strengthens it when s=2. See the proof in the paper.
    X=[D]
    while True:
        x=X[-1]
        y=D+ceil(D*curve.at(F(x,D))[0])
        if s==2:
            assert min(p[3]*D for p in curve.P if p[2] and p[3])==461
            while True:
                u=x+D-y
                if u-461+4*((u+1)//2)-u%2<=x:
                    break
                y+=1
        if y==x:
            assert x==D*curve.H
            return X
        assert x<y<=D*curve.H
        X.append(y)

def fetch():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    records=json.loads((Path(__file__).parent/'whole.json').read_text())
    for s in (2,3,4):
        P=[quantize(p) for p in modes(WEIGHTS,s)]
        data=records[str(s)]
        curve=Curve([tuple(F(v,D) for v in p) for p in P],data['fractional'])
        X=recurrence(s,curve)
        Z=data['integer']
        assert len(X)==len(Z)
        last=[0]*5
        for j,(x,z) in enumerate(zip(X,Z)):
            assert len(z)==5 and all(type(v)==int for v in z)
            assert sum(z)==x and all(a<=b for a,b in zip(last,z))
            assert D+max(loss(z,p) for p in P)==X[min(j+1,len(X)-1)]
            last=z
        yield s,P,X,Z

def dispatch(Z,k,receipts):
    """Yield each withdrawal before reading the next whole-unit receipt."""
    assert k>=0
    it=iter(receipts)
    free=[0]*5
    for j in range(k+1):
        bound=Z[min(j,len(Z)-1)]
        left=D
        draw=[]
        for q,t in zip(free,bound):
            assert 0<=q<=t
            draw.append(min(left,t-q))
            left-=draw[-1]
        assert left==0
        yield tuple(draw)
        if j<k:
            p=next(it)
            assert len(p)==5 and sum(p)==D and all(type(v)==int and v>=0 for v in p)
            if loss(bound,p)>sum(Z[min(j+1,len(Z)-1)])-D:
                raise ValueError("outside certified headroom bound")
            free=[max(0,q+x-a) for q,x,a in zip(free,draw,p)]

if __name__=='__main__':
    for s,P,X,Z in fetch():
        print('active',s,'totals',X)
        print('k=4 split',Z[4],'k=8 split',Z[8],'limit',Z[-1])
