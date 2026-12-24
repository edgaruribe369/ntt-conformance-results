# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Conditional replay from 341 published monthly-average key rates, not field receipts."""
import csv,sys
from decimal import Decimal
from itertools import product
from hashlib import sha256
from pathlib import Path
from statistics import median
from envelope import Step,observe,compile,minimum,prepare,query,check_policy
from oracles_new import lp
from reference import oracle

DATA=Path(__file__).parent/'data'/'chen-monthly.csv'
HASH='283e50cc39b39909778b3e11b9ecc574e3d2d133dbc613630df6808d8a54055a'
CONTRACTS=[('full',0),('lag3',3),('blind',13)]
LEVELS=[('half',1,2),('one',1,1),('two',2,1)]

def rate_rows():
    assert sha256(DATA.read_bytes()).hexdigest()==HASH
    with DATA.open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==31 and [int(r['month']) for r in rows]==list(range(1,32))
    cols=list(rows[0])[1:];assert len(cols)==11
    return [[int(Decimal(row[c])*10) for c in cols] for row in rows]

def make_case(start,pair,pct,burst,data):
    order=[(0,1,2,3),(0,2,1,3),(0,3,1,2)][pair]
    links=[(start+j)%11 for j in order]
    receipts=[]
    for choices in product(range(2),repeat=3):
        seq=[(0,)*4]
        for k,b in enumerate(choices):
            for j in range(4):
                seq.append(tuple(data[(3*start+4*k+8*b+j)%31][e] for e in links))
        receipts.append(seq)
    nominal=sum(min(r[0],r[1])+min(r[2],r[3]) for seq in receipts for r in seq[1:])
    d=nominal*pct//(8*12*100)
    demands=[d if not burst else 2*d if t%2==0 else 0 for t in range(13)]
    return [[Step(q,r) for q,r in zip(demands,seq)] for seq in receipts],d,demands[0]

def cases():return product(range(11),range(3),(75,100,125),range(2))

def run():
    d=rate_rows();kinds='AABB'
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('start pairing load_percent burst mean_d opening_d contract full_capacity initial_label initial_stock fixed_min_capacity status'.split())
    for idx,(start,pair,pct,burst) in enumerate(cases()):
        paths,mean,opening=make_case(start,pair,pct,burst,d)
        for name,delay in CONTRACTS:
            msg=observe(paths,delay);p=compile(paths,msg,kinds)
            full,res=minimum(p,[0]*4,recover=True)
            assert full is not None and check_policy(paths,msg,kinds,[full]*4,[full]*4,p,res.policy)
            if full:assert not query(prepare(p,[full-1]*4)).feasible
            for label,num,den in LEVELS:
                stock=(opening*num+den-1)//den
                K,r=minimum(p,[stock]*4,[stock]*4,grow=False,recover=True)
                if K is None:
                    status='stock-limited';total=''
                    hi=max(p.receipt_bound)
                    assert not query(prepare(p,[stock+hi]*4),[stock]*4).feasible
                else:
                    total=stock+K;assert total>=full
                    status='storage-limited' if K else 'ready'
                    assert check_policy(paths,msg,kinds,[total]*4,[stock]*4,p,r.policy)
                    if K:assert not query(prepare(p,[total-1]*4),[stock]*4).feasible
                w.writerow([start,pair,pct,burst,mean,opening,name,full,label,stock,total,status])
    sys.stdout.flush()

def independent(path):
    data=rate_rows()
    with open(path) as f:rows=list(csv.DictReader(f))
    expected={(int(r['start']),int(r['pairing']),int(r['load_percent']),int(r['burst']),r['contract'],r['initial_label']):r for r in rows}
    total=0; full_count=0; fixed_count=0; fractional=0
    for idx,c in enumerate(cases()):
        if idx%16:continue
        paths,mean,opening=make_case(*c,data)
        for name,delay in CONTRACTS:
            msg=observe(paths,delay)
            f,v=oracle.lp_minimum(paths,msg,[0]*4,'AABB')
            assert f==int(expected[(*c,name,'half')]['full_capacity'])
            full_count+=1
            for label,num,den in LEVELS:
                row=expected[(*c,name,label)];stock=int(row['initial_stock'])
                K,x=lp(paths,msg,[stock]*4,'AABB',[stock]*4,False)
                expected_k=(int(row['fixed_min_capacity'])-stock) if row['fixed_min_capacity'] else None
                assert K==expected_k,(c,name,label,K,expected_k,x)
                fixed_count+=1
                if x is not None:fractional=max(fractional,abs(x-round(x)))
    print("independent previous continuous LP full minima:",full_count)
    print("independent continuous physical LP fixed-stock minima/status:",fixed_count)
    print("maximum fractional fixed-stock optimum distance from nearest integer:",fractional)

def summary(path):
    with open(path) as f: rows=list(csv.DictReader(f))
    print("rows:",len(rows),"base cases:",len(rows)//9,"scenarios per case: 8","slots: 13")
    for name,_ in CONTRACTS:
        for label,_,_ in LEVELS:
            g=[r for r in rows if r['contract']==name and r['initial_label']==label]
            bad=sum(r['status']=='stock-limited' for r in g);storage=sum(r['status']=='storage-limited' for r in g)
            extra=[int(r['fixed_min_capacity'])-int(r['initial_stock']) for r in g if r['status']=='storage-limited']
            print(name,label,'stock-limited',bad,'storage-limited',storage,'ready',len(g)-bad-storage,
                  'conditional added cap median/max',median(extra) if extra else None,max(extra) if extra else None)
    for name,_ in CONTRACTS:
        for label,_,_ in LEVELS:
            for pct in (75,100,125):
                g=[r for r in rows if r['contract']==name and r['initial_label']==label and int(r['load_percent'])==pct]
                print(name,label,'load',pct,'infeasible',sum(r['status']=='stock-limited' for r in g),'of',len(g))
    # Contract ordering pointwise in case and stock level.
    for c in cases():
        for label,_,_ in LEVELS:
            selected=[r for r in rows if tuple(int(r[k]) for k in ('start','pairing','load_percent','burst'))==c and r['initial_label']==label]
            vals=[int(r['fixed_min_capacity']) if r['fixed_min_capacity'] else float('inf') for r in selected]
            assert vals==sorted(vals)
    print("contract ordering checked: all 594 case/stock combinations")

if __name__=='__main__':
    if len(sys.argv)==1:run()
    elif sys.argv[1]=='--summary':summary(sys.argv[2])
    elif sys.argv[1]=='--lp':independent(sys.argv[2])
    else:raise ValueError('unrecognized option')
