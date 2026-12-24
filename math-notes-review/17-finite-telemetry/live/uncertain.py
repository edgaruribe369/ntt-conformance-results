"""Decision when a trusted source supplies a bounded interval for the total."""
from itertools import product
from collections import defaultdict
from math import prod


def classify(L,r,u,lo,hi):
    """Return inconsistent, fail, pass or pending for the specified legal model."""
    s=tuple(m-a+1 for m,a in zip(L,r))
    if (not L or len(L)!=len(r) or len(u)!=len(L)-1 or
        not all(1<=a<=m for a,m in zip(r,L)) or
        not all(0<=v<b for v,b in zip(u,s)) or
        s[-1]!=min(s) or L[-1]+1<max(s)):
        raise ValueError("requires valid quotas, minimum slack pivot and interval coverage")
    A=sum(a+(v-a)%b for v,a,b in zip(u,r,s))
    left=max(lo,sum(u))
    right=min(hi,A+L[-1])
    if left>right:
        return "inconsistent"
    if right<A+r[-1]:
        return "fail"
    if left>=A+r[-1]:
        return "pass"
    return "pending"


def check():
    cases=intervals=0
    results={frozenset():"inconsistent",frozenset([0]):"fail",frozenset([1]):"pass",
             frozenset([0,1]):"pending"}
    for d in (1,2,3):
        specs=[(m,a) for m in range(1,5) for a in range(1,m+1)]
        for config in product(specs,repeat=d):
            L,r=zip(*config)
            s=tuple(b-a+1 for b,a in config)
            if s[-1]!=min(s) or L[-1]+1<max(s):
                continue
            cases+=1
            labels=defaultdict(list)
            for x in product(*(range(b+1) for b in L)):
                u=tuple(v%b for v,b in zip(x[:-1],s))
                labels[u].append((sum(x),int(all(v>=a for v,a in zip(x,r)))))
            assert len(labels)==prod(s[:-1])
            for u,points in labels.items():
                for i in range(-1,sum(L)+2):
                    for j in range(i,sum(L)+2):
                        expected=results[frozenset(q for t,q in points if i<=t<=j)]
                        assert classify(L,r,u,i,j)==expected
                        intervals+=1
    print("Bounded-total boxes and intervals",cases,intervals)
    L,r,u=(100,)*8,(95,)*8,(5,)*7
    for lo,hi,expected in ((759,760,"pending"),(760,761,"pass"),
                            (756,759,"fail"),(766,800,"inconsistent")):
        assert classify(L,r,u,lo,hi)==expected
        print(lo,hi,expected)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    check()
