# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reproduce the hypothetical two-route replay from attributed numeric data."""
import csv
from pathlib import Path
from hashlib import sha256
from decimal import Decimal
from itertools import product
from statistics import median
import argparse
from relay import graph, minimum, report_certificate, simulate

DATA=Path(__file__).parent/'data'/'chen-monthly.csv'
DIGEST='283e50cc39b39909778b3e11b9ecc574e3d2d133dbc613630df6808d8a54055a'

def rates():
    assert sha256(DATA.read_bytes()).hexdigest()==DIGEST
    rows=list(csv.DictReader(DATA.open()))
    assert len(rows)==31 and [int(r['month']) for r in rows]==list(range(1,32))
    columns=list(rows[0])[1:]
    assert len(columns)==11
    values=[[int(Decimal(row[c])*10) for row in rows] for c in columns]
    return columns,values

def min_stock(d,r):
    # Single-link greedy overflow identity, independently coded.
    lost=need=0
    for i,z in enumerate(d):
        lost=max(0,lost-(r[i-1] if i else 0))+z
        need=max(need,lost)
    return need

def constant_split(d,sc):
    # All positive demand slots are identical size. Use the same integer split
    # at each positive slot. Two monotone reserve curves cross at the optimum.
    level=max(d)
    assert all(x==0 or x==level for x in d)
    def cost(a,p):
        q=[(a if p==0 else level-a) if x else 0 for x in d]
        return max(min_stock(q, s[e]) for s in sc for e in range(2*p,2*p+2))
    lo=0;hi=level
    while lo<hi:
        z=(lo+hi)//2
        if cost(z,0)<cost(z,1):lo=z+1
        else:hi=z
    return min(max(cost(z,0),cost(z,1)) for z in [max(0,lo-1),lo])

def run(output):
    cols,v=rates()
    writer=csv.writer(output,lineterminator='\n')
    writer.writerow(['start','pairing','load_percent','burst','demand_per_active_slot',
                     'scenario_preplanned_max','common_plan','pointwise_min','constant_split',
                     'jump_calls','bisect_calls','jump_scans','bisect_scans'])
    for start,pat,pct,burst in product(range(11),range(3),(80,100,120),(0,1)):
        quartet=[(start+i)%11 for i in range(4)]
        p=[(0,1,2,3),(0,2,1,3),(0,3,1,2)][pat]
        a=[v[quartet[j]] for j in p]
        nominal=sum(min(sum(a[i]),sum(a[i+1])) for i in (0,2))
        avg=nominal*pct//(31*100)
        d=[avg if not burst else 2*avg if t%2==0 else 0 for t in range(32)]
        sc=[[[r[(t+s)%31] for t in range(31)] for r in a] for s in (0,1,2)]
        base=[0]*4
        g=graph(d,base,'AABB',sc)
        ans=minimum(g); bs=minimum(g,'bisect')
        assert ans[0]==bs[0]
        report_certificate(g,ans)
        assert simulate(d,base,'AABB',sc,ans[0],ans[1])
        c=max(minimum(graph(d,base,'AABB',[s]))[0] for s in sc)
        low=[[min(z) for z in zip(*(s[i] for s in sc))] for i in range(4)]
        m=minimum(graph(d,base,'AABB',[low]))[0]
        fixed=constant_split(d,sc)
        assert c<=ans[0]<=min(m,fixed)
        writer.writerow([start,pat,pct,burst,max(d),c,ans[0],m,fixed,ans[3],bs[3],ans[4],bs[4]])

def summary(file):
    rows=[{k:int(x) for k,x in z.items()} for z in csv.DictReader(open(file))]
    assert len(rows)==198
    for pct,burst in product((80,100,120),(0,1)):
        cases=[x for x in rows if (x['load_percent'],x['burst'])==(pct,burst)]
        print('load',pct,'burst',burst,'n',len(cases))
        for key in ['scenario_preplanned_max','common_plan','pointwise_min','constant_split']:
            print(key, 'median',median(x[key] for x in cases), 'min/max',
                  min(x[key] for x in cases),max(x[key] for x in cases))
        for key in ['pointwise_min','constant_split']:
            red=[(x[key]-x['common_plan'])/x[key] for x in cases]
            print(key,'vs robust median reduction %', round(100*median(red),3),
                  'max %',round(100*max(red),3),'strict',sum(x>0 for x in red))
    for key in ['pointwise_min','constant_split']:
        red=[(x[key]-x['common_plan'])/x[key] for x in rows]
        print('all',key,'median/max reduction%',round(100*median(red),3),
              round(100*max(red),3),'strict',sum(x>0 for x in red))
        best=max(rows,key=lambda x:(x[key]-x['common_plan'])/x[key])
        print('largest',key,best)
    print('recourse gap positive',sum(x['scenario_preplanned_max']<x['common_plan'] for x in rows))
    print('jump/bisect calls',sum(x['jump_calls'] for x in rows),sum(x['bisect_calls'] for x in rows))
    print('jump/bisect scans',sum(x['jump_scans'] for x in rows),sum(x['bisect_scans'] for x in rows))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--summary')
    args=p.parse_args()
    if args.summary:summary(args.summary)
    else:
        import sys
        run(sys.stdout)
