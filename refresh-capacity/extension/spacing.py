# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Many separated declines under a fixed, age-legal plan, on release clocks."""
from itertools import product
from pathlib import Path
import json
import sys


def fits(t,plan,size,c,d,gap):
    """Caller validates plan for universal acceptance. gap=0 permits any subset."""
    f,r,h=[8000*x for x in size]
    p=0
    history=[0]
    origin=work=last=0
    for i,(u,full) in enumerate(zip(t,plan)):
        while p<i and t[p]+gap<=u:
            p+=1
        origin=max(origin,u*c-work)
        last=max(last,origin)
        if full:
            work+=f
        else:
            work+=r
            last=max(last,max(history[p],origin)+h-r)
        if last+work>c*(u+d):
            return False
        history.append(last)
    return True


def rest(t,plan,size,c,d):
    lo,hi=-1,t[-1]-t[0]+1
    if not fits(t,plan,size,c,d,hi):
        return None
    while hi>lo+1:
        mid=(hi+lo)//2
        if fits(t,plan,size,c,d,mid):
            hi=mid
        else:
            lo=mid
    return hi


def rates(t,plan,size,d,gap):
    lo,hi=0,(len(t)*max(size)*8000+d-1)//d
    while hi>lo+1:
        mid=(hi+lo)//2
        if fits(t,plan,size,mid,d,gap):
            hi=mid
        else:
            lo=mid
    return hi


def small():
    checked=0
    f,r,h=7,2,9
    d=5
    for n in range(1,6):
        for steps in product((1,4),repeat=n-1):
            t=[sum(steps[:j]) for j in range(n)]
            for flags in product((0,1),repeat=n-1):
                plan=(1,)+flags
                cases=[]
                for m in product((0,1),repeat=n):
                    if any(x and y for x,y in zip(m,plan)):
                        continue
                    bad=[v for v,x in zip(t,m) if x]
                    bound=min((b-a for a,b in zip(bad,bad[1:])),default=t[-1]+1)
                    units=[f if x else h if y else r for x,y in zip(plan,m)]
                    rate=max((8000*sum(units[i:j+1])+t[j]-t[i]+d-1)//(t[j]-t[i]+d)
                             for i in range(n) for j in range(i,n))
                    cases.append((bound,rate))
                for gap in range(t[-1]+2):
                    rate=max(v for b,v in cases if b>=gap)
                    if (not fits(t,plan,(f,r,h),rate,d,gap)
                        or fits(t,plan,(f,r,h),rate-1,d,gap)):
                        raise ArithmeticError('exhaustive spacing')
                    checked+=1
    return checked

def main(path):
    from replay import profiles
    from pace import earliest_expiry
    from second import clock,ARCHIVE,META,A,D
    from zipfile import ZipFile
    from hashlib import sha256
    if sha256(Path(path).read_bytes()).hexdigest()!=ARCHIVE:
        raise ValueError('archive mismatch')
    out=[]
    with ZipFile(path) as z:
        for name in META:
            t=clock(z,name)
            flags=earliest_expiry(t,A)
            for profile,size in profiles():
                rate=rates(t,flags,size,D,t[-1]+1)
                gap=rest(t,flags,size,rate,D)
                before=rates(t,flags,size,D,gap-1)
                if before<=rate or not fits(t,flags,size,rate,D,gap):
                    raise ArithmeticError('inversion')
                out.append(dict(clock=name,profile=profile,one_global=rate,minimum_gap=gap,
                                rate_one_us_shorter=before,
                                gaps_and_rates=[[s,rates(t,flags,size,D,s)]
                                                for s in (0,10000,20000,50000,100000,200000)]))
    return dict(unit='microseconds and kbit/s',exhaustive=small(),results=out)


if __name__=='__main__':
    print(json.dumps(main(sys.argv[1]),indent=2))
