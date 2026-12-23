# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Calendar optimization on a clock grid. Integer comparisons, no external inputs."""
from fractions import Fraction as F
from itertools import combinations
from minimax import gaps, attempt_mass
import json


def solve(T,m,L,U,R=None):
    """Minimize largest redraw mass, optionally capping mass/width by R."""
    if not (1<=L<=U<=T and m*L<=T<=m*U):
        raise ValueError('inconsistent gap limits')
    a,b = (0,0) if R is None else F(R).as_integer_ratio()
    if b and a<b:
        return None
    D=T**m
    def reach(peak):
        dp={0:(D,())}
        for i in range(1,m+1):
            nxt={}
            for h,(s,path) in dp.items():
                each=s//T
                assert each*T==s
                end=min(T-(m-i)*L,h+U)
                for k in range(max(h+L,T-(m-i)*U),end+1):
                    p=each*k
                    if p<=peak and p*T*b<=D*a*(k-h):
                        v=s-p,path+(k,)
                        if k not in nxt or v<nxt[k]:
                            nxt[k]=v
            dp=nxt
        return dp.get(T,(None,None))[1]
    if reach(D) is None:
        return None
    lo,hi=-1,D
    while lo+1<hi:
        mid=(lo+hi)//2
        if reach(mid) is None:
            lo=mid
        else:
            hi=mid
    ts=reach(hi)
    q=tuple(F(x,T) for x in ts)
    p=attempt_mass(q)
    assert max(p)==F(hi,D)
    ratio=max(x/y for x,y in zip(p,gaps(q)))
    assert R is None or ratio<=R
    return max(p),ratio,sum(i*x for i,x in enumerate(p,1)),ts


def tests():
    checks=0
    for T in range(2,11):
        for m in range(2,min(T,6)+1):
            grids=[]
            for times in combinations(range(1,T),m-1):
                ticks=times+(T,)
                width=[x-y for x,y in zip(ticks,(0,)+ticks)]
                pool=F(1)
                probs=[]
                for t in ticks:
                    probs.append(pool*t/T)
                    pool-=probs[-1]
                grids.append((min(width),max(width),max(probs),
                              max(x*T/d for x,d in zip(probs,width))))
            for L in range(1,T//m+1):
                for U in range((T+m-1)//m,T+1):
                    for R in [None,F(1),F(3,2),F(2)]:
                        opt=min((p for l,u,p,r in grids if l>=L and u<=U
                                 and (R is None or r<=R)),default=None)
                        sol=solve(T,m,L,U,R)
                        assert (sol[0] if sol else None)==opt
                        checks+=1
    return checks


if __name__=='__main__':
    data=[]
    for l,u in [(6,6),(5,7),(4,8),(1,12)]:
        for r in [None,F(5,2),F(2)]:
            v=solve(72,12,l,u,r)
            data.append(dict(min_gap=l,max_gap=u,ratio_bound=str(r),
                        solution=None if not v else dict(peak=str(v[0]),ratio=str(v[1]),
                        visits=str(v[2]),hours=v[3])))
    print(json.dumps(dict(exhaustive_cases=tests(),cases=data),indent=2))
