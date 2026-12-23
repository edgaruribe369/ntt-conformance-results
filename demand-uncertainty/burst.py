# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Integer requests under a per-block reset of an affine traffic envelope."""
from collections import deque
from itertools import accumulate,product
from fractions import Fraction
import argparse,json
from pathlib import Path
from study import endpoints,grid
from cambridge import reconstruct


def summarize(supply,credits,scale,total,burst):
    """credits[i]/scale is the real rate allowance integrated over slot i.

    For every nonempty subinterval, its integer demand is bounded by
    burst plus its allowance. The block demand sums to total.
    """
    if (len(supply)!=len(credits) or
        any(type(x)!=int or x<0 for x in (*supply,*credits,total,scale,burst))
        or burst<1 or scale<1 or total*scale>sum(credits)):
        raise ValueError('invalid integer model')
    if not supply:
        return (0,0,0,0)
    S=list(accumulate(supply,initial=0))
    C=list(accumulate(credits,initial=0))
    def bound(a,b):
        return min(total,burst+(C[b]-C[a])//scale)-S[b]+S[a]
    n=len(supply)
    pre=suf=value=p=0
    q=deque()
    for j in range(1,n+1):
        pre=max(pre,bound(0,j))
        suf=max(suf,bound(j-1,n))
        r=j-1
        while q and C[q[-1]]-scale*S[q[-1]]>=C[r]-scale*S[r]:
            q.pop()
        q.append(r)
        while p<j and C[j]-C[p] >= (total-burst)*scale:
            p+=1
        if p:
            value=max(value,total-S[j]+S[p-1])
        while q and q[0]<p:
            q.popleft()
        if q:
            value=max(value,bound(q[0],j))
    return total-S[-1],pre,suf,value


def merge(a,b):
    z,p,s,v=a
    t,q,r,w=b
    return (z+t,max(p,z+q),max(r,s+t),max(v,w,s+q))


def slack(counts,credits,scale):
    score=best=0
    for x,c in zip(counts,credits):
        score=max(0,score+x*scale-c)
        best=max(best,score)
    return Fraction(best,scale)


def experiment(dt,y,d,ends):
    inputs=[]
    excess=[]
    for i,j in zip(ends,ends[1:]):
        total=sum(d[i:j])
        denom=10*sum(dt[i:j])
        credits=[11*total*t for t in dt[i:j]]
        excess.append(slack(d[i:j],credits,denom))
        inputs.append((y[i:j],credits,denom,total))
    half=len(inputs)//2
    train=max(excess[:half])
    validation=max(excess[half:])
    burst=max(1,-(-train.numerator//train.denominator))
    summary=(0,0,0,0)
    for row in inputs:
        summary=merge(summary,summarize(*row,burst))
    return dict(blocks=len(inputs),fit_blocks=half,fit_max=str(train),
                later_max=str(validation),fitted_burst=burst,
                later_violations=sum(x>burst for x in excess[half:]),
                one_key_failures=sum(x>1 for x in excess),
                maximum=summary[-1])


def oracle():
    cases=0
    for n in range(1,4):
        for credits in product((0,1,3,5),repeat=n):
            for total in range(min(4,sum(credits)//2)+1):
                for b in (1,2):
                    feasible=[d for d in product(range(total+1),repeat=n) if sum(d)==total
                              and all(2*(sum(d[i:j])-b)<=sum(credits[i:j])
                                      for j in range(1,n+1) for i in range(j))]
                    for y in product((0,2),repeat=n):
                        def best(i,j):
                            return max(sum(d[i:j])-sum(y[i:j]) for d in feasible)
                        ans=(total-sum(y),max(best(0,j) for j in range(n+1)),
                             max(best(i,n) for i in range(n+1)),
                             max(best(i,j) for j in range(n+1) for i in range(j+1)))
                        if summarize(y,credits,2,total,b)!=ans:
                            raise ArithmeticError((y,credits,total,b,ans))
                        cases+=1
    return cases


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    dt,y,d,_=reconstruct(p.parse_args().folder)
    reports={str(w):experiment(dt,y,d,endpoints(len(dt),w)) for w in (8,64,256)}
    reports['3840_seconds']=experiment(dt,y,d,grid(dt,3840))
    print(json.dumps(dict(cases=oracle(),reports=reports),indent=2))
