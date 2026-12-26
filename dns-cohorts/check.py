# SPDX-License-Identifier: MIT
"""Replay and print the tables. Run from project directory."""
from csv import DictReader
from fractions import Fraction
from itertools import groupby
from phase import predict
from fleet_oracle import sweep,uniform,replay
from inverse import mean_bound,excess_bound

def rows(path):
    with open(path) as f:
        return list(DictReader(f))

if not __debug__: raise SystemExit("enable assertions")
print(sweep(predict,40),'independent calendar comparisons')
for r in (3540,3600,3660):
    for d in (120,61,60,0):
        v=r+3600-d
        a=predict(r,3600,v)
        assert a==uniform(r,3600,v)
        print(r,v,*a)
    print('joint budget',r,max(mean_bound(r,3600,Fraction(3599)),excess_bound(r,3600,120)))
assert replay(3540,3540,[(0,7020)],range(3600))==(3540,60)
for i in range(2,200):
    assert predict(i+1,i,2*i-1)==(Fraction(i*i-1,i),2)
    assert predict(i-1,i,2*i-3)==(i-1,i)
raw=rows('inputs/observations.csv')
assert len(raw)==112 and len({(x['type'],x['inception_unix']) for x in raw})==88
assert all(int(x['remaining'])>int(x['ttl'])==int(x['cap_at_commit']) for x in raw)
for name in ['NS','NSEC','SOA','DNSKEY']:
    subset=[x for x in raw if x['type']==name]
    assert len(subset)==28
    print(name, min(int(x['remaining'])-int(x['ttl']) for x in subset))
for item in rows('sizes.csv'):
    print('algorithm',item['algorithm'],'pair bytes for peaks 60 120 3600',
          [int(item['pair'])*i for i in (60,120,3600)])
data=rows('stress.csv')
assert len(data)==156
for key,it in groupby(data,lambda x:(x['cap'],x['delay'],x['publication_delay'])):
    block=list(it)
    ranges=[]
    for column in ('total','peak1','peak60'):
        v=[int(x[column]) for x in block]
        ranges.append((min(v),max(v)))
    print(*key,*ranges)
