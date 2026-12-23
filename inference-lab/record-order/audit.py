# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent small enumeration, catalog cost checks and paired date splits."""
from pathlib import Path
from itertools import combinations_with_replacement as combos, product
from math import gcd
from random import Random
from collections import Counter
import json
from frames import solve,plan,divup
from game import datasets,draw

HERE=Path(__file__).resolve().parent

def check(flag):
    if not flag:raise ArithmeticError('mismatch')

def small():
    fast=tests=0
    for sizes in combos(range(1,8),3):
        for b,c in product((1,2,3,4),(2,5,16)):
            p=solve(sizes,b,c,2)
            check(p==solve(sizes,b,c,2,slow=True))
            fast+=1
            for count in (1,2):
                seen={}
                for order in product(range(3),repeat=b*count):
                    if b==4 and len(sizes)==3 and count==2 and sizes!=(1,4,7):break
                    base=10**6
                    for tight in (False,True):
                        words=plan(p,order,tight)
                        trace=tuple(x for w in words for x in w)
                        key=tuple(sorted(order)),tight
                        check(seen.setdefault(key,trace)==trace)
                        check(max(trace)<=c and min(trace)>0)
                        check(all(sum(w)>=sum(sizes[h] for h in order[i*b:i*b+b]) for i,w in enumerate(words)))
                        cost=sum(trace)+2*len(trace)
                        check(cost<=base)
                        base=cost
                        tests+=1
    return dict(optimizer_cases=fast,trace_checks=tests)

def reports():
    r=json.loads((HERE/'replay-results.json').read_text())['results']
    certs=json.loads((HERE/'policies.json').read_text())
    dates=json.loads((HERE/'corpus-results.json').read_text())['start_dates']
    result={}
    rng=Random(213)
    for key,a in datasets():
        v=r[key]
        n=len(a)
        check(v['unpadded']==sum(a)+n*22 and v['fixed']==(max(a)+22)*n)
        p=solve(a,1)
        check(p==solve(a,1,slow=True))
        power=min((sum(divup(x,s)*(s+22) for x in a),s) for s in (2**k for k in range(6,15)))
        check(power[0]==v['power']['bytes'])
        bydate=sorted(range(n),key=dates.__getitem__) if key.startswith('certifi') else list(range(n))
        fit=[a[i] for i in bydate[:n//2]]
        test=[a[i] for i in bydate[n//2:]]
        post=v['later']
        for method,grid in [('all',None),('grid',[2**j for j in range(6,15)])]:
            unit=solve(fit,units=grid)['unit']
            check(post[method]['unit']==unit)
            check(sum(divup(x,unit)*(unit+22) for x in test)==post[method]['total_bytes'])
        for b in (1,2,4,8):
            opt=solve(a,b)
            N=b//gcd(n,b)
            check(v['batches'][str(b)]['stationary']['bytes']*b==opt['cost_numerator']*N)
            check(v['batches'][str(b)]['stationary']['records']*b==opt['records_numerator']*N)
        for name in (key,key+'_cap'):
            check(all(str(draw(certs[name],rng)) in certs[name]['units'] for _ in range(256)))
        c=p['cost_numerator']
        result[key]=dict(objects=n,unit=p['unit'],bytes=c,
             vs_power_percent=round(100*(1-c/power[0]),6),
             vs_fixed_percent=round(100*(1-c/v['fixed']),6),
             over_direct_percent=round(100*(c/v['unpadded']-1),6),
             later_vs_power_percent=round(100*(1-post['all']['total_bytes']/post['grid']['total_bytes']),6))
    return result

if __name__=='__main__':
    print(json.dumps(dict(small=small(),catalog=reports()),indent=2))
