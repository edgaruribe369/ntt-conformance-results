# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Small deterministic oracles. No public data or optional packages needed."""
from itertools import product
from random import Random
from collections import Counter
import json
from frontier import capacity,frontier,horizon_for,one_sided_capacity,preview,run,thresholds


def direct(jobs,targets,B):
    stock=B
    result=[]
    for (s,d,u),T in zip(jobs,targets):
        choices=[stock+s-d+x for x in range(u+1)]
        x=next((j for j,value in enumerate(choices) if value>=min(B,T)),u)
        stock=min(B,choices[x])
        if stock<0:
            return None
        result.append(x)
    return result


def first_success(jobs,targets):
    for cap in range(sum(d for _,d,_ in jobs)+1):
        if direct(jobs,targets,cap) is not None:
            return cap
    raise ArithmeticError("all-demand capacity failed")


def raw_targets(jobs,ends,h):
    result=[]
    for i,t in enumerate(ends):
        total=worst=0
        for j in range(i+1,len(ends)):
            if ends[j]-t>h:
                break
            s,d,u=jobs[j]
            total+=d-s-u
            worst=max(worst,total)
        result.append(worst)
    return result


def check(condition,*context):
    if not condition:
        raise ArithmeticError(context)


def compare(jobs,ends,counts,extra=None):
    B0,r,cuts,delays=thresholds(jobs,ends)
    points=frontier(B0,cuts,delays)
    bound=sum(d for s,d,u in jobs)
    zero=[0]*len(jobs)
    tall=ends[-1]-ends[0] if ends else 0
    check(r==raw_targets(jobs,ends,tall),jobs,r)
    check(B0==first_success(jobs,r),jobs,r,B0)
    under=[r[:i]+[x-1]+r[i+1:] for i,x in enumerate(r) if x]
    one_error=max([B0]+[first_success(jobs,t) for t in under])
    check(one_error==first_success(jobs,zero)==points[0][1],jobs,"one error")
    counts["single_error_instances"]+=1
    for B in range(B0,bound+1):
        full=direct(jobs,r,B)
        check(full is not None and full==run(jobs,B,r),jobs,B)
        check([x>0 for x in full]==[B<v for v in cuts],jobs,cuts,B,full)
        counts["active_set_comparisons"]+=1
    opts=product(range(3),repeat=len(jobs)) if extra is None else [extra]
    for T in opts:
        expected=first_success(jobs,T)
        check(expected==capacity(jobs,T)[0],jobs,T,expected)
        counts["arbitrary_target_vectors"]+=1
        if all(v<=u for u,v in zip(r,T)):
            check(expected==one_sided_capacity(B0,cuts,r,T),jobs,T,expected)
            counts["one_sided_vectors"]+=1
    observed=[]
    earliest={}
    for h in range(tall+1):
        T=raw_targets(jobs,ends,h)
        check(T==preview(jobs,ends,h),jobs,h)
        val=first_success(jobs,T)
        counts["preview_durations"]+=1
        if not observed or observed[-1][1]!=val:
            observed.append((h,val))
        for B in range(val,bound+1):
            earliest.setdefault(B,h)
    check(points==observed,jobs,observed,points)
    for B in range(B0,bound+1):
        check(horizon_for(B,B0,cuts,delays)==earliest[B],jobs,B,earliest)
    counts["curves"]+=1


def test():
    slots=[(s,d,u) for s in range(3) for d in range(3) for u in range(d+1)]
    small=Counter()
    for n in range(4):
        for seq in product(slots,repeat=n):
            compare(seq,[2,4,7][:n],small)
    random=Random(20261223)
    seeded=Counter()
    for _ in range(1000):
        jobs=[]
        clock=[]
        T=[]
        t=0
        for _ in range(random.randint(1,10)):
            s,d=random.randrange(5),random.randrange(5)
            jobs.append((s,d,random.randrange(d+1)))
            t+=random.randint(1,4)
            clock.append(t)
            T.append(random.randrange(8))
        compare(jobs,clock,seeded,T)
    return dict(exhaustive=small,seeded=seeded)


if __name__=="__main__":
    print(json.dumps(test(),indent=2))
