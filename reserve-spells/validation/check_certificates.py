# SPDX-License-Identifier: MIT
"""Small exact subsets vs. erasure scans and lower-bound certificates."""
from itertools import combinations
from random import Random

from certificates import longest, lower


def brute(end,v,t,ids,mode):
    if mode=="utc":
        lost=[{j for j in ids if t[j]//300 == t[i]//300} for i in ids]
    elif mode=="unknown":
        lost=[{j for j in ids if (t[j]-phase)//300==batch}
              for phase in range(0,300,50)
              for batch in {(t[i]-phase)//300 for i in ids}]
    else:
        lost=[{j} for j in ids]
    res=0
    for erased in lost+[set()]:
        for extra in list(ids)+[None]:
            last=0
            for j in ids:
                if j in erased or j==extra:
                    continue
                a,b,_=v[j]
                res=max(res,a-last)
                last=max(last,b)
            res=max(res,end-last)
    return res


def main():
    rng=Random(16083)
    count=checks=0
    for _ in range(160):
        n=rng.randint(3,8)
        t=sorted(rng.sample(range(0,1800,50),n))
        l=r=0
        v=[]
        for stamp in t:
            l+=rng.randrange(5)
            r=max(l,r+rng.randrange(5))
            v.append((l,r,stamp//300))
        end=r+rng.randrange(5)
        for mode in ("isolated","utc","unknown"):
            curve=[]
            for k in range(n+1):
                values=[]
                for ids in combinations(range(n),k):
                    # Every timestamp is a multiple of 50. The six tested
                    # phase classes therefore include every batch partition.
                    ref=brute(end,v,t,ids,mode)
                    assert longest(end,v,t,ids,mode)==ref
                    values.append(ref)
                    count+=1
                curve.append(min(values))
            for d in range(curve[-1],end+1):
                assert lower(end,v,t,d,mode)<=next(k for k,z in enumerate(curve) if z<=d)
                checks+=1
    print("Independent erasure scans",count,"lower bound checks",checks)


if __name__=="__main__":
    if not __debug__: raise SystemExit("enable assertions")
    main()
