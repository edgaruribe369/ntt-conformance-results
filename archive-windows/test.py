# SPDX-License-Identifier: MIT
from planner import *
from itertools import product
from random import Random

def brute(jobs,c,b,a):
    # Alternative: enumerate placements of each job, group flexible at each slot.
    for ts in product(*(range(l,r+1) for l,r,_ in jobs)):
        strict=[0]*len(c);d=strict[:]
        for (_,_,k),t in zip(jobs,ts):
            if k:strict[t]+=1
            else:d[t]+=1
        if all(x+(y+b-1)//b<=z*a for x,y,z in zip(strict,d,c)):return True
    return False

rng=Random(871)
n=0
for T in range(1,5):
  w=[(a,z,k) for a in range(T) for z in range(a,T) for k in (0,1)]
  for _ in range(1600):
    jobs=[rng.choice(w) for i in range(rng.randrange(0,7))]
    c=[rng.randrange(3) for t in range(T)]
    b=rng.choice((1,2,4)); a=rng.choice((1,2,4))
    r=brute(jobs,c,b,a)
    ans=plan(jobs,c,b,a)
    assert r==(ans is not None)
    if ans is None:
        cyc=feasible(jobs,c,b,a,explain=True)
        assert sum(e[2] for e in cyc)<0
        assert all(x[1]==y[0] for x,y in zip(cyc,cyc[1:]+cyc[:1]))
    if ans is not None:
        assert sorted(jobs)==sorted(j for batches in ans for tok in batches for group in tok for j in group)
        for t,groups in enumerate(ans):
            for tok in groups:
                assert len(tok)<=a
                for group in tok:
                    assert len(group)<=b and all(l<=t<=z for l,z,k in group)
                    assert len(group)==1 or all(not j[2] for j in group)
    n+=1
print(n,"seeded independent placement checks passed")
# Weighted Hall alone overstates feasibility: one large flexible, two small fixed.
j=[(0,1,1),(0,0,0),(1,1,0)]
assert feasible(j,[1,1],2) is None
print("Fractional-capacity control passed",feasible(j,[1,1],2,explain=True))
