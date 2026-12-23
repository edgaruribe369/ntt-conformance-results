# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp reserve for a delayed replenishment after each complete batch."""
from collections import Counter
from itertools import product, accumulate
from random import Random
from pathlib import Path
import argparse
import json
from cambridge import reconstruct
from study import readings, endpoints
from meter import _inputs, evaluate


def validate(total, batch, delays):
    if (type(batch)!=int or batch<=0 or total//batch!=len(delays)
        or any(type(lag)!=int or not 0<=lag<batch for lag in delays)):
        raise ValueError("need a valid delay for each full batch")


def replay(path,batch,delays):
    """Directly simulate the trigger rule. Path counts from zero."""
    if (not path or path[0]!=0 or any(type(v)!=int for v in path)
        or any(y-x not in (0,1) for x,y in zip(path,path[1:]))):
        raise ValueError("binary increments required")
    validate(path[-1],batch,delays)
    y=[0]*(len(path)-1)
    for i,(x,z) in enumerate(zip(path,path[1:])):
        if z>x and z%batch==0:
            j=i+delays[z//batch-1]
            if j<len(y):
                y[j]+=batch
    return y


def feedback(lower,upper,batch,delays):
    """Return exact worst reserve and its cumulative witness in linear time."""
    n=len(lower)-1
    if n<0:
        raise ValueError('empty bounds')
    _,_,a,b=_inputs([0]*n,[1]*n,lower,upper)
    if a[-1]!=b[-1]:
        raise ValueError("exact terminal total required")
    validate(a[-1],batch,delays)
    best=(a[-1]%batch,0,0)
    t=0
    for k,lag in enumerate(delays,1):
        level=k*batch
        while a[t]<level:
            t+=1
        v=min(n,t+lag-1)
        best=max(best,(min(b[v],level+v-t)-level+batch,k,t))
    value,k,t=best
    if k:
        path=[min(u,k*batch-1 if i<t else k*batch+i-t) for i,u in enumerate(b)]
    else:
        path=b
    if evaluate(replay(path,batch,delays),path)!=value:
        raise ArithmeticError('feedback witness mismatch')
    return value,path


def check(candidates,lower,upper,batch,delays):
    v,x=feedback(lower,upper,batch,delays)
    direct=max(evaluate(replay(p,batch,delays),p) for p in candidates)
    if v!=direct or x not in candidates:
        raise ArithmeticError((lower,upper,batch,delays,v,direct))


def tests():
    count=0
    for n in range(8):
        paths=[list(accumulate(p,initial=0)) for p in product((0,1),repeat=n)]
        for lo in paths:
            for hi in paths:
                if lo[-1]!=hi[-1] or any(x>y for x,y in zip(lo,hi)):
                    continue
                allowed=[p for p in paths if all(x<=z<=y for x,y,z in zip(lo,hi,p))]
                for batch in range(1,5):
                    for lags in product(range(batch),repeat=lo[-1]//batch):
                        check(allowed,lo,hi,batch,lags)
                        count+=1
    rng=Random(200)
    for _ in range(1000):
        n=rng.randrange(1,11)
        path=list(accumulate((rng.randrange(2) for _ in range(n)),initial=0))
        lo,hi=readings([y-x for x,y in zip(path,path[1:])],endpoints(n,rng.randrange(1,6)),rng.randrange(3))
        allowed=[p for row in product((0,1),repeat=n)
                 for p in [list(accumulate(row,initial=0))] if all(x<=z<=y for x,y,z in zip(lo,hi,p))]
        batch=rng.randrange(1,7)
        check(allowed,lo,hi,batch,[rng.randrange(batch) for _ in range(path[-1]//batch)])
    return dict(exhaustive=count,seeded=1000)


def analyze(folder):
    dt,s,d,_=reconstruct(folder)
    t=list(accumulate(dt,initial=0))
    x=list(accumulate(d,initial=0))
    fill=[i for i,v in enumerate(s,1) if v]
    crossing=[i for i,v in enumerate(d,1) if v and x[i]%200==0]
    delays=[j-i for i,j in zip(crossing,fill,strict=True)]
    seconds=[t[j]-t[i] for i,j in zip(crossing,fill)]
    if replay(x,200,delays)!=s:
        raise ArithmeticError('conditional pairing')
    half=len(delays)//2
    cap=max(delays[:half])
    split=dict(fit=half,fit_max_slots=cap,later=len(delays)-half,
               later_max_slots=max(delays[half:]),later_violations=sum(v>cap for v in delays[half:]))
    report=[]
    for w in (8,64,256,len(s)):
        lo,hi=readings(d,endpoints(len(s),w))
        v,_=feedback(lo,hi,200,delays)
        uniform=[feedback(lo,hi,200,[lag]*len(fill))[0] for lag in (0,1,2,3,5,10)]
        report.append(dict(width=w,paired_delay_maximum=v,uniform_delay_maxima=uniform))
    return dict(tests=tests(),split=split,slots=dict(sorted(Counter(delays).items())),
                seconds=dict(sorted(Counter(seconds).items())),
                uniform_lags=[0,1,2,3,5,10],replay=evaluate(s,x),results=report)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    print(json.dumps(analyze(parser.parse_args().folder),indent=2))
