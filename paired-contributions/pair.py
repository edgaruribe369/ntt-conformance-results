# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""One-use matching of two aggregate supply streams and service opportunities."""
from functools import lru_cache
from itertools import combinations_with_replacement,product
from random import Random
from rates import observations,DOI
import argparse,json


def match(a,b,r,life,skew,error=0):
    """Ordered (stamp,quantity) batches. Return count and (a-index,b-index,r-index,count)."""
    seq=(a,b,r)
    if any(type(x) is not int or x<0 for x in (life,skew,error)):
        raise ValueError("nonnegative integral limits")
    for rows in seq:
        if any(type(t) is not int or type(x) is not int or x<0 for t,x in rows) or any(
            x[0]>y[0] for x,y in zip(rows,rows[1:])):
            raise ValueError("ordered integer batches with nonnegative quantities")
    # Each rule requires stamp[i]-stamp[j] <= limit.
    rules=((2,0,life-error),(2,1,life-error),(0,2,-error),(1,2,-error),
           (0,1,skew-2*error),(1,0,skew-2*error))
    pos=[0,0,0]
    used=[0,0,0]
    witness=[]
    volume=0
    while True:
        for k in range(3):
            while pos[k]<len(seq[k]) and seq[k][pos[k]][1]==used[k]:
                pos[k]+=1
                used[k]=0
            if pos[k]>=len(seq[k]):
                return volume,witness
        heads=[seq[k][pos[k]] for k in range(3)]
        for i,j,limit in rules:
            if heads[i][0]-heads[j][0]>limit:
                pos[j]+=1
                used[j]=0
                break
        else:
            x=min(heads[k][1]-used[k] for k in range(3))
            volume+=x
            witness.append((*pos,x))
            for k in range(3):
                used[k]+=x


def check_witness(a,b,r,L,K,e):
    volume,witness=match(a,b,r,L,K,e)
    left=[[v for t,v in row] for row in (a,b,r)]
    if volume!=sum(x[3] for x in witness):
        raise ArithmeticError("volume")
    for i,j,k,v in witness:
        for m,t in enumerate((i,j,k)):
            left[m][t]-=v
            if left[m][t]<0:
                raise ArithmeticError("reuse")
        if not valid(a[i][0],b[j][0],r[k][0],L,K,e):
            raise ArithmeticError("incompatible")
    return volume


def valid(a,b,r,L,K,e):
    return all(0<=r-x<=L and 0<=r-y<=L and abs(x-y)<=K
               for x in (a-e,a+e) for y in (b-e,b+e))


def brute(a,b,r,L,K,e):
    @lru_cache(None)
    def solve(x,y,p):
        if p==len(r):
            return 0
        result=solve(x,y,p+1)
        for i,u in enumerate(a):
            if x&(1<<i):
                continue
            for j,v in enumerate(b):
                if not y&(1<<j) and valid(u,v,r[p],L,K,e):
                    result=max(result,1+solve(x|(1<<i),y|(1<<j),p+1))
        return result
    return solve(0,0,0)


def test():
    def verify(a,b,r,L,K,e):
        def compress(row):
            return sorted((t,row.count(t)) for t in set(row))
        value=check_witness(compress(a),compress(b),compress(r),L,K,e)
        if value!=brute(a,b,r,L,K,e):
            raise ArithmeticError((a,b,r,L,K,e))
    sequences=[row for n in range(3) for row in combinations_with_replacement(range(3),n)]
    count=0
    for a,b,r in product(sequences,repeat=3):
        for L,K,e in product(range(3),range(3),range(2)):
            verify(a,b,r,L,K,e)
            count+=1
    rng=Random(329)
    for _ in range(3000):
        def draw():
            return sorted(rng.randrange(12) for i in range(rng.randrange(6)))
        verify(draw(),draw(),draw(),rng.randrange(13),rng.randrange(13),rng.randrange(3))
    return count,3000


def experiment(folder):
    output=[]
    for hold in ("earlier","later"):
        t1,_,v1=observations(folder,"COW",hold)
        t2,_,v2=observations(folder,"T12",hold)
        a=list(zip(t1[1:],v1))
        b=list(zip(t2[1:],v2))
        start=max(t1[0],t2[0])+3600
        end=min(t1[-1],t2[-1])
        requests=[(t,300*90*10**7) for t in range(start,end+1,300)]
        total=sum(x for t,x in requests)
        rows=[]
        for L,K,e in product([600,1800,7200],[60,180,300,600],[0,5,30]):
            served=check_witness(a,b,requests,L,K,e)
            rows.append([L,K,e,served,round(100*served/total,6)])
        minimum_skews=[]
        for e in (0,5,30):
            hi=1800+2*e
            lo=-1
            while hi-lo>1:
                mid=(lo+hi)//2
                if match(a,b,requests,1800,mid,e)[0]==total:
                    hi=mid
                else:
                    lo=mid
            if check_witness(a,b,requests,1800,hi,e)!=total:
                raise ArithmeticError("no complete service")
            if hi and check_witness(a,b,requests,1800,hi-1,e)==total:
                raise ArithmeticError("nonminimal skew")
            minimum_skews.append([e,hi])
        # Deliberately move one source clock by a second as an alignment control.
        shifted=[(t+1,x) for t,x in b]
        control=[check_witness(a,shifted,requests,1800,k,e) for k,e in [(60,30),(180,5),(300,5)]]
        ta,tb={t for t,x in a},{t for t,x in b}
        grid=dict(a_mod_10_zero=sum(t%10==0 for t in ta),b_mod_10_zero=sum(t%10==0 for t in tb),
                  common=len(ta & tb),after_shift=len(ta & {t+1 for t in tb}))
        output.append(dict(grid=grid,minimum_skew_at_1800_by_error=minimum_skews,
                           shifted_volume_60_30_180_5_300_5=control,hold=hold,first_attempt=start,attempts=len(requests),total=total,
            totals_through_last_attempt=[sum(v for t,v in z if t<=requests[-1][0]) for z in (a,b)],
            rows=rows))
    return output


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",nargs="?")
    folder=p.parse_args().folder
    report=dict(tests_exhaustive_seeded=test())
    if folder:
        report.update(source=DOI,units="UTC epoch seconds, 1e-9 normalized rate-seconds",
                      columns=["lifetime_s","skew_s","error_s","volume","pct"],
                      scenarios=experiment(folder))
    print(json.dumps(report,indent=1))
