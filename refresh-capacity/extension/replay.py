# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reproduce measured profiles and modeled certificate reauthentication thresholds."""
import csv
import json
from pathlib import Path
import sys
from reserve import threshold, nominal, suffix
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from link_trace import requests
from pace import earliest_expiry, place


def profiles():
    with Path(__file__).with_name('offer.csv').open() as source:
        data = list(csv.DictReader(source))
    if len(data)!=88:
        raise ArithmeticError('measurement run count')
    for trust in ['direct','chain']:
        stats = []
        for mode,count in [('full',11),('resumed',22),('declined',11)]:
            rows = [(int(x['up']),int(x['down'])) for x in data if
                    x['trust']==trust and x['mode']==mode]
            if len(rows)!=count or len(set(rows))!=1:
                raise ArithmeticError('profile sizes vary')
            stats.append(rows[0])
        if not stats[2]==(stats[1][0],stats[0][1]):
            raise ArithmeticError('check declined profile')
        yield trust,tuple(map(sum,stats))


def run(path):
    data = requests(path)
    t = [q.created-data[0].created for q in data]
    age,d = 1_000_000,50_000
    exp = earliest_expiry(t,age)
    k = sum(exp)
    assert 1+suffix(t,age)[0] == k
    table = {}
    for trust,s in profiles():
        plain = threshold(t,age,d,s,0)
        plan = place(t,age,d,*s[:2],plain)
        out = dict(sizes=s, nominal_fulls=sum(plan),
                   all_full=threshold(t,age,d,s,0,flags=[1]*len(t)))
        out['budget'] = []
        for b in (0,1,2):
            opt = threshold(t,age,d,s,b)
            ex = threshold(t,age,d,s,b,flags=exp)
            orig = threshold(t,age,d,s,b,flags=plan)
            def need(m):
                lo,hi = opt-1,ex
                while hi-lo>1:
                    v = (lo+hi)//2
                    if nominal(t,age,d,s,b,v,m):
                        hi = v
                    else:
                        lo = v
                assert nominal(t,age,d,s,b,hi,m) and not nominal(t,age,d,s,b,hi-1,m)
                return hi
            constrained = [need(i) for i in range(2)]
            assert nominal(t,age,d,s,b,opt,2)
            out['budget'].append(dict(declines=b,fixed_expiry=ex,fixed_old=orig,
                    adaptive_at_K=constrained[0], adaptive_at_K_plus_one=constrained[1],
                    adaptive=opt))
        out['stall_us_and_adaptive_rates_b0_b1'] = [[v]+[
                threshold(t,age,d,s,b,v) for b in (0,1)] for v in (1000,5000,10000,20000)]
        table[trust] = out
    return dict(releases=len(t),age_us=age,deadline_us=d,K=k,units='kbit/s',profiles=table)


if __name__=='__main__':
    print(json.dumps(run(sys.argv[1]),indent=2))
