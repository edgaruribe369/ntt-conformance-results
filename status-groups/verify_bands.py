# SPDX-License-Identifier: MIT
"""Independent labelled set partitions and dense dynamic-program checks."""
from random import Random
from functools import lru_cache
from itertools import accumulate
from bands import solve


def subsets(w,L,F):
    from itertools import combinations
    @lru_cache(None)
    def brute(idx,r):
        if r == 0:
            return 0
        u,*tail=idx
        return min(sum(w[i] for i in (u,)+J)*F[k-1]+
                   brute(tuple(i for i in tail if i not in J),r-1)
                   for k in range(max(1,len(idx)-(r-1)*len(F)),
                                  min(len(idx)-r+1,len(F))+1)
                   for J in combinations(tail,k-1))
    return brute(tuple(range(len(w))),min(L,len(w)))


def dense(w,L,F):
    P=list(accumulate(sorted(w,reverse=True),initial=0))
    n=len(w)
    d={0:0}
    for t in range(1,min(n,L)+1):
        d={j:min(d[i]+F[j-i-1]*(P[j]-P[i])
                 for i in range(max(t-1,j-len(F)),min(j,(t-1)*len(F)+1)))
           for j in range(t,min(n,t*len(F))+1)}
    return d[n]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng=Random(925085)
    for j in range(3000):
        n=rng.randint(1,9 if j<1000 else 60)
        B=rng.randint(1,n+2)
        L=rng.randint((n+B-1)//B,n+1)
        H=rng.choice([0,129,2048,10**30])
        d=rng.choice([0,1,32,160])
        F=[H+k*d+int(k>=B//2)*rng.choice([0,1,1000]) for k in range(1,B+1)]
        if j%3==0:
            F=list(accumulate([rng.randint(0,2)**10 for _ in range(B)]))
        F=sorted(F)
        w=[rng.choice([0,1,1,12,100,10**20]) if j%10 else 0 for _ in range(n)]
        c,g=solve(w,L,F)
        P=list(accumulate(sorted(w,reverse=True),initial=0))
        assert sum(g)==n and len(g)==min(L,n) and all(1<=k<=B for k in g)
        assert sum((P[t]-P[t-k])*F[k-1] for t,k in zip(accumulate(g),g))==c
        assert c==dense(w,L,F)
        if j<1000:
            assert c==subsets(w,L,F)
    print("3000 dense comparisons and 1000 exact labelled set-partition comparisons passed")
