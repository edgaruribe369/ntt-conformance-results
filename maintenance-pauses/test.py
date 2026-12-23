# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""All integer jitter offsets and exhaustive menu optimization on small universes."""
from itertools import combinations, combinations_with_replacement, product
from guards import intervals, menu, critical


def check():
    tasks = queries = 0
    for gap in range(1,10):
        req = [(2,4),(4+gap,8+gap)]
        for length in range(1,7):
            for jitter in range(5):
                for deadline in range(10):
                    got = intervals(req,length,jitter,deadline)
                    for tick in range(gap+6):
                        possible = all(2<=s and s+length<=gap+2 and tick<=s<=tick+deadline
                                       for s in range(2,3+2*jitter))
                        if possible!=any(a<=tick<b for a,b in got):
                            raise ArithmeticError('guarded starts')
                        queries+=1
    for n in range(1,5):
        universe = list(combinations(range(n+1),2))
        for k in range(6):
            for records in combinations_with_replacement(universe,k):
                for r in (1,2,3):
                    def brute(keep):
                        return [min(r,sum(records[j][0]<=t<records[j][1] for j in keep))
                                for t in range(n)]
                    target=brute(range(k))
                    best=next(i for i in range(k+1)
                              if any(brute(u)==target for u in combinations(range(k),i)))
                    found,profile=menu(n,records,r)
                    if not (brute(found)==target and len(found)==best
                            and profile==[target.count(x) for x in range(r+1)]):
                        raise ArithmeticError('menu optimality')
                    tasks+=1
    inverse = 0
    for lengths in product((1,3,6),repeat=3):
        req=[(0,1)]
        for gap in lengths:
            start=req[-1][1]+gap
            req.append((start,start+1))
        T=req[-1][1]
        for d,p,r in product(range(11),(1,2),(1,2)):
            viable = -1
            for j in range(d//2+1):
                hits=0
                for tick in range(T):
                    count=sum(a>=tick and a+2*j<=tick+d and a+2*j+p<=b
                              for (_,a),(b,_) in zip(req,req[1:]))
                    hits+=count>=r
                if 2*hits>=T:
                    viable=j
            if critical(req,p,d,r)!=viable:
                raise ArithmeticError("wrong jitter limit")
            inverse+=1
    return dict(guarded_ticks=queries, subset_problems=tasks, inverse=inverse)


if __name__=='__main__':
    print(check())
