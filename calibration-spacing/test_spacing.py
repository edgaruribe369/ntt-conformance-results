# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Direct cone sampling and exhaustive contiguous partitions."""
from itertools import product
from random import Random
from spacing import bridges,schedule,tolerance_for


def oracle(t,y,e,v):
    # At v>0 all kinks lie on the 1/(2v) time grid for integer data.
    scale=2*max(1,v)
    low=[]
    high=[]
    for q in range(0,t[-1]*scale+1):
        low.append(max(2*(a-e)-2*v*abs(q-x*scale)//scale for x,a in zip(t,y)))
        high.append(min(2*(a+e)+2*v*abs(q-x*scale)//scale for x,a in zip(t,y)))
    feasible=all(a<=b for a,b in zip(low,high))
    try:
        pairs=bridges(t,y,e,v)
    except ValueError:
        if feasible:
            raise
        return False
    direct=[(min(low[scale*a:scale*b+1]),max(high[scale*a:scale*b+1])) for a,b in zip(t,t[1:])]
    if not feasible or direct!=pairs:
        raise ArithmeticError('envelope mismatch')
    best={}
    for mask in product((False,True),repeat=len(t)-2):
        cuts=[0]+[i for i,bit in enumerate(mask,1) if bit]+[len(t)-1]
        required=0
        for i,j in zip(cuts,cuts[1:]):
            a=min(low[t[i]*scale:t[j]*scale+1])
            b=max(high[t[i]*scale:t[j]*scale+1])
            required=max(required,(b-a+1)//2)
        cost=len(cuts)-1
        best[cost]=min(best.get(cost,required),required)
    for k in best:
        want=min(value for n,value in best.items() if n<=k)
        if tolerance_for(pairs,k)!=want:
            raise ArithmeticError('inverse')
        for tau in (want,max(0,want-1)):
            plan=schedule(pairs,tau)
            count=min((n for n,value in best.items() if value<=tau),default=None)
            if count!=(len(plan) if plan else None):
                raise ArithmeticError('partition')
    return True


if __name__=='__main__':
    counts=[0,0]
    for n in range(2,6):
        for y in product((-2,0,2),repeat=n):
            for e,v in product((0,1),range(3)):
                counts[oracle(list(range(n)),y,e,v)]+=1
    print('exhaustive infeasible and feasible',counts)
    r=Random(390)
    counts=[0,0]
    for _ in range(700):
        t=[0]
        for i in range(r.randrange(1,8)):
            t.append(t[-1]+r.randint(1,4))
        y=[r.randint(-6,6) for _ in t]
        counts[oracle(t,y,r.randrange(5),r.randrange(5))]+=1
    print('seeded infeasible and feasible',counts)
