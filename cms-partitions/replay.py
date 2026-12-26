"""Aggregate modeled delivery outcomes over positive group counts."""
# SPDX-License-Identifier: MIT
import csv,sys
from plan import OLD,NEW,metrics,cost,choose
from itertools import product

def replay(hist,p,a):
    out={}
    for n,v in hist.items():
        plans=dict(one=1,individual=n,inherited=choose(n,OLD,p,a),retuned=choose(n,NEW,p,a),
                   affine=choose(n,NEW,p,a,True),
                   endpoints=min((1,n),key=lambda m:cost(n,m,NEW,p,a)))
        for name,m in plans.items():
            values=[*metrics(n,m,NEW,p),m]
            acc=out.setdefault(name,[0]*4)
            for i,x in enumerate(values):
                acc[i]+=x*v
    return out

if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('source p a policy up down other copies'.split())
    for label in ('enron','eu'):
        with open('inputs/'+label+'.csv') as f:
            hist={int(r['recipients']):int(r['events']) for r in csv.DictReader(f)}
        for p,a in product((256,1024,4096,16384,65536,1048576),(1,4,16)):
            for name,row in replay(hist,p,a).items():
                w.writerow((label,p,a,name,*row))
