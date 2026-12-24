"""Brute-force competing groups and generator choices. Python 3.11+."""
from itertools import product
from math import prod
from quota import Quotas


def types(n,previous=1):
    if n==1:
        yield ()
    for f in range(max(previous,2),n+1,previous):
        if n%f==0:
            for rest in types(n//f,f):
                yield (f,)+rest


def works(generators,factors,yes,no):
    def state(point):
        return tuple(sum(v*a for v,a in zip(point,values))%n
                     for values,n in zip(zip(*generators),factors))
    accept={state(x) for x in yes}
    return not any(state(x) in accept for x in no)


def test():
    options=[(L,r) for L in (1,2,3) for r in range(1,L+1)]
    boxes=groups=maps=correct=0
    for d in (1,2,3):
        for spec in product(options,repeat=d):
            q=Quotas(*zip(*spec))
            if q.states>12:
                continue
            boxes+=1
            yes=[]
            no=[]
            for x in product(*(range(v+1) for v in q.L)):
                (yes if q.passes(x) else no).append(x)
            found=False
            for n in range(1,q.states+1):
                for fac in types(n):
                    assert prod(fac)==n and all(b%a==0 for a,b in zip(fac,fac[1:]))
                    groups+=1
                    G=list(product(*(range(k) for k in fac)))
                    for images in product(G,repeat=d):
                        maps+=1
                        if works(images,fac,yes,no):
                            assert n==q.states
                            found=True
                            correct+=1
            assert found
    print(boxes,groups,maps,correct)
    assert (boxes,groups,maps,correct)==(106,1164,298031,509)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test()
