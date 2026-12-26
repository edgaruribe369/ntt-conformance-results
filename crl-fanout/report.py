"""Summarize paired objectives and check encoding qualifications."""
# SPDX-License-Identifier: MIT
from study import ALGS,SOURCES,read
from csv import DictReader
import json

for src in SOURCES:
    with open('measurements/'+src+'.csv') as f:
        rows=[r for r in DictReader(f) if r['number']=='256']
    def sizes(alg):
        return {int(r['base']):int(r['der_bytes']) for r in rows if r['algorithm']==alg}
    for alg in ALGS:
        x=sizes(alg)
        ref=sizes('Ed25519')
        diff=x[0]-ref[0]
        flips=[i for i in range(121,256) if x[i]>x[i-1]]
        extras=[i for i in range(120,256) if x[i]-ref[i]!=diff]
        print(src,alg,'shift',diff,'exceptions',extras,'increases',flips)
        assert all(x[i]-ref[i]==diff+1 for i in extras)
        if flips:
            assert flips==[128] and x[128]==x[127]+1==x[126]+1
for fname in ['results','dense']:
    rows=json.load(open(fname+'.json'))
    for src in SOURCES:
        r=[x for x in rows if x['fail'] and x['source']==src]
        def drop(x):
            return (x['score']-x['nominal_after_failure'])/(x['baseline']-x['nominal_after_failure'])
        print(fname,src,len(r),'strict',sum(drop(x)>0 for x in r),
              'negative nominal under failure',sum(x['nominal_after_failure']<0 for x in r),
              'max reduction percent',round(100*max(map(drop,r)),4))
from statistics import median
with open('edits.txt') as f:
    edits=[tuple(map(int,r.split())) for r in f]
pairs=json.load(open('results.json'))[1::2]
assert len(edits)==len(pairs)==72
for (v,a,b,total),r in zip(edits,pairs):
    assert v==r['score'] and total==r['baseline']
    assert v>=max(a,b) and min(a,b)>=max(0,r['nominal_after_failure'])
for i,name in enumerate(('nominal','local','fixed')):
    pct=[]
    for row,r in zip(edits,pairs):
        score=row[i] if i else r['nominal_after_failure']
        pct.append(100*(row[0]-score)/(row[3]-score))
    print(name,'strict',sum(x>0 for x in pct),'median',round(median(pct),5),'max',round(max(pct),5))
