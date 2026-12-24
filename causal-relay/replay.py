# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Conditional capacity replays from published numeric link-rate observations."""
import argparse
import csv
from decimal import Decimal
from hashlib import sha256
from itertools import product
from pathlib import Path
from statistics import median
from causal import Step,observe,build,minimum,simulate,verify_negative
from oracle import lp_minimum


DATA=Path(__file__).parent/'data'/'chen-monthly.csv'
HASH='283e50cc39b39909778b3e11b9ecc574e3d2d133dbc613630df6808d8a54055a'
LEVELS=(('oracle',0),('full',0),('lag1',1),('lag3',3),('lag6',6),('blind',13))


def rate_rows():
    assert sha256(DATA.read_bytes()).hexdigest()==HASH
    with DATA.open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==31 and [int(r['month']) for r in rows]==list(range(1,32))
    columns=list(rows[0].keys())[1:]
    assert len(columns)==11
    return [[int(Decimal(row[c])*10) for c in columns] for row in rows]


def make_case(start,pairing,pct,burst,rows):
    positions=[(start+i)%11 for i in range(4)]
    order=[(0,1,2,3),(0,2,1,3),(0,3,1,2)][pairing]
    links=[positions[j] for j in order]
    # In each of three epochs a binary branch selects a four-month
    # measurement window. This deliberately reuses simultaneous measurements
    # and preserves each within-block sequence, but assembles hypothetical
    # inter-block transitions rather than historical paths.
    receipts=[]
    for choices in product(range(2),repeat=3):
        seq=[(0,)*4]
        for k,b in enumerate(choices):
            for j in range(4):
                m=(3*start+4*k+8*b+j)%31
                seq.append(tuple(rows[m][e] for e in links))
        receipts.append(seq)
    # Use a common demand calculated from mean path bottleneck sums over
    # all 8 paths and 12 non-opening receipt slots; demand is modeled.
    nominal=sum(min(r[0],r[1])+min(r[2],r[3]) for seq in receipts for r in seq[1:])
    d=nominal*pct//(8*12*100)
    demands=[d if not burst else 2*d if t%2==0 else 0 for t in range(13)]
    paths=[[Step(q,r) for q,r in zip(demands,seq)] for seq in receipts]
    return paths,d


def solve_case(paths,name,delay):
    messages=observe(paths,delay,clairvoyant=name=='oracle')
    g=build(paths,messages,[0]*4,'AABB')
    K,p,proof,calls,pairs,width=minimum(g)
    assert simulate(paths,g,[0]*4,'AABB',K,p)
    if K:verify_negative(g,K-1,proof)
    return K,len(g.block_sizes)-1,max(g.block_sizes),pairs,width,g,messages


def cases():
    return product(range(11),range(3),(75,100,125),range(2))


def run(stream):
    rows=rate_rows()
    writer=csv.writer(stream,lineterminator='\n')
    columns=['start','pairing','load_percent','burst','mean_nominal_scaled_demand']
    for name,_ in LEVELS:
        columns.extend((name,name+'_nodes',name+'_maxblock',name+'_pairs',name+'_width'))
    writer.writerow(columns)
    for start,p,pct,burst in cases():
        paths,d=make_case(start,p,pct,burst,rows)
        values=[start,p,pct,burst,d]
        caps=[]
        for name,delay in LEVELS:
            z=solve_case(paths,name,delay)
            caps.append(z[0]);values.extend(z[:5])
        assert caps==sorted(caps),caps
        writer.writerow(values)


def summarize(path):
    with open(path) as f:
        rows=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(f)]
    assert len(rows)==198
    print('cases:',len(rows),'leaf scenarios per case: 8','slots: 13')
    for key,delay in LEVELS:
        print(key,'median/min/max capacity',median(r[key] for r in rows),min(r[key] for r in rows),max(r[key] for r in rows))
        print(' ', 'max block',max(r[key+'_maxblock'] for r in rows),'max elimination front',max(r[key+'_width'] for r in rows),'total candidate pairs',sum(r[key+'_pairs'] for r in rows))
    for key in ('oracle','full','lag1','lag3','lag6'):
        rel=[100*(r['blind']-r[key])/r['blind'] for r in rows]
        print('blind vs',key,': median/max percent reduction',round(median(rel),3),round(max(rel),3),'strict',sum(x>0 for x in rel))
    for key in ('lag1','lag3','lag6','blind'):
        extra=[100*(r[key]-r['full'])/r['full'] for r in rows]
        print(key,'vs full: median/max percent extra',round(median(extra),3),round(max(extra),3),'strict',sum(x>0 for x in extra))
    extra=[100*(r['full']-r['oracle'])/r['oracle'] for r in rows]
    print('causal vs oracle: median/max percent extra',round(median(extra),3),round(max(extra),3),'strict',sum(x>0 for x in extra))
    for pct in (75,100,125):
        group=[r for r in rows if r['load_percent']==pct]
        print('load',pct,'full/blind median percent reduction',round(median(100*(r['blind']-r['full'])/r['blind'] for r in group),3))
    print('largest full vs blind:',max(rows,key=lambda x:(x['blind']-x['full'])/x['blind']))


def independent(path):
    data=rate_rows()
    with open(path) as f:
        expected=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(f)]
    # Stratified by taking every eighth case in the deterministic enumeration.
    indices=list(range(0,len(expected),8))
    max_fraction=0.
    for i in indices:
        row=expected[i]
        paths,_=make_case(row['start'],row['pairing'],row['load_percent'],row['burst'],data)
        for name,delay in LEVELS:
            msg=observe(paths,delay,clairvoyant=name=='oracle')
            cap,real=lp_minimum(paths,msg,[0]*4,'AABB')
            assert cap==row[name],(i,name,cap,row[name],real)
            max_fraction=max(max_fraction,abs(real-round(real)))
    print(len(indices)*len(LEVELS),'independent continuous physical-stock LP minima agree after integer ceiling')
    print('maximum distance of fractional LP optimum from nearest integer:',round(max_fraction,6))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summary')
    parser.add_argument('--lp')
    args=parser.parse_args()
    if args.summary:summarize(args.summary)
    elif args.lp:independent(args.lp)
    else:
        import sys
        run(sys.stdout)
