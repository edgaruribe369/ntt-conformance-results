# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from pathlib import Path
from sys import argv
from link_trace import requests
from pace import threshold,place,earliest_expiry
from arrival import minimum,fast
import csv, json


def read(path):
    by={}
    with open(path,encoding='utf8') as stream:
        for t in csv.DictReader(stream):
            i=int(t['resumed'])
            by.setdefault(t['profile'],[[],[]])[i].append(int(t['up'])+int(t['down']))
    if any(len(set(v))!=1 or len(v)!=11*(1+i) for k in by for i,v in enumerate(by[k])):
        raise ValueError('variable size or count, recalibrate')
    return {k:[a[0],b[0]] for k,(a,b) in by.items()}


def run(rows,cost):
    ts=[r.created-rows[0].created for r in rows]
    results=[]
    for name,(f,r) in cost.items():
        for D in [10000,50000,100000,500000]:
            full=threshold(ts,0,D,f,r,[1]*len(ts))
            for A in [20000,100000,1000000]:
                fixed=earliest_expiry(ts,A)
                naive=threshold(ts,A,D,f,r,fixed)
                best=minimum(ts,A,D,f,r)
                plan=place(ts,A,D,f,r,best)
                if not plan or best>naive or naive>full or fast(ts,A,D,f,r,best-1):
                    raise ArithmeticError('threshold check')
                results.append([name,D,A,full,naive,best,sum(fixed),sum(plan)])
    return dict(rows=len(ts),size_bytes=cost,columns=['profile','deadline_us','age_us',
                'always_kbps','expiry_kbps','optimal_kbps','expiry_full_count','optimal_full_at_threshold'],
                results=results)


if __name__=='__main__':
    print(json.dumps(run(requests(argv[1]),read(Path(__file__).with_name('handshake.csv'))),indent=1))
