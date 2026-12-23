# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Delft timeline replay. All model parameters in microseconds."""
import json
from sys import argv
from itertools import accumulate
from link_trace import requests
from renewal import score, greedy, fixed_budget


def run(data):
    rows=[r.commands for r in data]
    single=list(accumulate(map(len,rows)))
    base=list(range(1,single[-1]+1))
    results=[]
    for L in (10000,20000,100000,1000000,10000000):
        offline=greedy(rows,L,'offline')
        online=greedy(rows,L)
        floor=score(rows,base,L)[0]
        if (score(rows,offline,L)[0]!=floor or score(rows,online,L)[1]!=0
                or score(rows,online,2*L)[0]>floor):
            raise ArithmeticError('failed floor or dispatch bound')
        results.append(dict(grace=L,request=score(rows,single,L)[0],floor=floor,
                            offline=len(offline),online=len(online),
                            online_mass=score(rows,online,L)[0],
                            online_double_grace=score(rows,online,2*L)[0]))
    L=20000
    profile=[]
    for fid in range(50,81,5):
        x=[r.commands for r in data if r.fid==fid]
        q=[(a,b) for row in x for a,b in row]
        profile.append(dict(setting=fid,requests=len(x),commands=len(q),
                      active=sum(b-a for a,b in q),floor=sum(max(0,b-a-L) for a,b in q),
                      online=len(greedy(x,L)),offline=len(greedy(x,L,'offline'))))
    trimmed=[r.commands for r in data if r.ok-r.created<=10000000]
    controls={}
    for tag,x in [('all',rows),('up_to_ten_seconds',trimmed)]:
        spans=[b-a for row in x for a,b in row]
        end=list(accumulate(map(len,x)))
        controls[tag]=dict(requests=len(x),commands=len(spans),
            over_grace=sum(d>L for d in spans),equal_grace=sum(d==L for d in spans),
            floor=sum(max(0,d-L) for d in spans),request=score(x,end,L)[0],
            offline=len(greedy(x,L,'offline')), online=len(greedy(x,L)),
            online_mass=score(x,greedy(x,L),L)[0])
    budgets=[]
    for k,cap in [(20000,None),(40000,None),(len(greedy(rows,L)),None),
                  (50000,L),(55000,L),(60000,L)]:
        value,cuts,price,dual=fixed_budget(rows,L,k,cap)
        budgets.append(dict(count=k,cap=cap,value=value,price=price,dual=dual,
                            maximum_dispatch_age=score(rows,cuts,L)[2]))
    return dict(unit='us',sweep=results,by_setting_at_20ms=profile,
                sensitivity_at_20ms=controls,budget_at_20ms=budgets)


if __name__=='__main__':
    print(json.dumps(run(requests(argv[1])),indent=2))
