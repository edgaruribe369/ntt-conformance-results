# SPDX-License-Identifier: MIT
"""Independent finite enumeration of assignments and changed identities."""
from itertools import combinations
from random import Random
import csv
from pathlib import Path
from planner import plan,score
from measure import size,PROFILE


def partitions(n,L,B):
    def rec(ids,remaining):
        if not ids:
            if not remaining:
                yield []
            return
        if remaining<1:
            return
        head,*rest=ids
        for k in range(max(1,len(ids)-(remaining-1)*B),min(B,len(ids)-remaining+1)+1):
            for c in combinations(rest,k-1):
                for tail in rec([x for x in rest if x not in c],remaining-1):
                    yield [(head,)+c]+tail
    return rec(list(range(n)),L)


def enumerate_cases():
    rng=Random(891)
    tight=cases=total=0
    for n in range(2,9):
        for _ in range(32):
            B=rng.randint(1,n)
            L=rng.randint((n+B-1)//B,n)
            alg=rng.choice(tuple(PROFILE))
            reason=rng.choice([False,True])
            r=rng.randint(0,min(6 if reason else 8,n))
            d=22 if reason else 17
            weights=[rng.randint(0,50) for _ in range(n)]
            sizes=[size(alg,j) for j in range(1,B+1)]
            lo,hi,decision,_=plan(weights,L,B,r,alg,reason)
            optimum=None
            scenarios=list(map(set,combinations(range(n),r)))
            table={(k,a):size(alg,k,a,reason) for k in range(1,B+1)
                   for a in range(k+1)}
            for part in partitions(n,L,B):
                total+=1
                obj=max(sum(sum(weights[i] for i in g)*table[len(g),len(s.intersection(g))]
                            for g in part) for s in scenarios)
                assert score([[weights[i] for i in g] for g in part],r,sizes,d)==obj
                optimum=obj if optimum is None else min(optimum,obj)
            assert lo<=optimum<=hi and score(decision,r,sizes,d)==hi
            if lo!=hi:
                print('open',alg,'reason',reason,'weights',weights,'L B r',L,B,r,
                      'lower optimum upper',lo,optimum,hi)
            cases+=1
            tight+=lo==hi
    print('instances',cases,'labelled partitions',total,'closed',tight)


def check_caps():
    rows=list(csv.DictReader((Path(__file__).with_name('sizes.csv')).open()))
    for z in rows:
        assert int(z['der_bytes'])==int(z['predicted_bytes'])==size(
            z['issuer'],int(z['count']),int(z['revoked']),z['reason']!='absent')
    print('DER cases',len(rows),'entries',sum(int(z['count']) for z in rows),
          'revoked',sum(int(z['revoked']) for z in rows))
    for alg in PROFILE:
        base=size(alg,2)-288
        checked=0
        for k in range(1,513):
            for r in range(k+1):
                for reason,d in [(False,17),(True,22)]:
                    got=size(alg,k,r,reason)
                    simplified=base+144*k-2*(k==1)+d*r
                    if min(got,simplified)<=65527:
                        assert got==simplified
                        checked+=1
        print(alg,'in-range count combinations',checked)
        for m,d in [(9,17),(7,22)]:
            # i counts heavy items in the smaller of two groups.
            for r in [m-1,m]:
                costs=[]
                for i in range(m+1):
                    w1=m+i
                    w2=2*m+1-i
                    costs.append(max(w1*size(alg,m,h,d==22)+
                                     w2*size(alg,m+1,r-h,d==22) for h in range(r+1)))
                assert costs.index(min(costs))==(m if r<m else (m+1)//2)
                print(alg,'m',m,'r',r,'sorted',costs[m],'best',min(costs),
                      'delta',costs[m]-min(costs))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check_caps()
    enumerate_cases()
    w=[8,7,6,5,4,2]
    low,high,_,_=plan(w,2,3,1)
    ideal=32*size('ML-DSA-44',3)+17*16
    assert low==ideal and high==ideal+17
    assert sum([8,6,2])==sum([7,5,4])==16
    print('constructed example: lower, optimum, upper',low,ideal,high)
