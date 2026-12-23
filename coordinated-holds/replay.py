# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""One-use observation freshness on the Stolk et al. metropolitan monitor files."""
from decimal import Decimal
from metro import table,read
from holds import uniform,minimum,match
import argparse,json


def channels(data, fractions=False):
    output=[]
    for name,col in [('phase_lock_monitor',1),('frequency_drift_data',7)]:
        arr=table(data,name)
        for label in (b'node1',b'node2'):
            output.append([Decimal(t.decode('ascii')) for t in arr[arr[:,col]==label,0]])
    if list(map(len,output))!=[84468,84468,107699,107709]:
        raise ValueError('unexpected monitor rows')
    origin=int(min(x[0] for x in output))
    if not fractions:
        output=[[int(t) for t in x] for x in output]
    return [[t-origin for t in x] for x in output]


def replay(data):
    times=channels(data)
    stop=min(x[-1] for x in times)
    duration=10
    counts=[]
    for spacing in [10,500,1000]:
        row=[]
        for lifetime in [50,100,250,500,750,1000,1250,1500,2000,5000,stop]:
            count=uniform(times,lifetime,duration,spacing,stop)
            row.append(count)
            if spacing==500 and lifetime in (250,1000):
                windows=[[(t,min(stop,t+lifetime)-duration) for t in x
                          if t+duration<=stop] for x in times]
                selected=match(windows,spacing)
                if len(selected)!=count:
                    raise ArithmeticError('algorithm disagreement')
                for j,stream in enumerate(windows):
                    seen=set()
                    for t,ids in selected:
                        i=ids[j]
                        if i in seen or not stream[i][0]<=t<=stream[i][1]:
                            raise ArithmeticError('invalid witness')
                        seen.add(i)
                if any(y-x<spacing for (x,_),(y,_) in zip(selected,selected[1:])):
                    raise ArithmeticError('spacing')
        counts.append([spacing,row])
    goals=[]
    for goal in (50000,75000,80000):
        q=minimum(times,goal,duration,500,stop)
        if q is None:
            goals.append([goal,None,None,None])
        else:
            prev=uniform(times,q-1,duration,500,stop)
            hit=uniform(times,q,duration,500,stop)
            if not prev<goal<=hit:
                raise ArithmeticError('inverse boundary')
            goals.append([goal,q,prev,hit])
    exact=channels(data,True)
    rounded=[[(int(t)+(t!=int(t)),int(t)) for t in seq] for seq in exact]
    precision=[]
    for lifetime in (500,517,614,618,750):
        robust=uniform(times,lifetime-1,duration,500,stop-1)
        point=uniform(times,lifetime,duration,500,stop)
        optimistic=uniform(times,lifetime+1,duration,500,stop)
        windows=[[(a,min(b+lifetime,stop)-duration) for a,b in row
                  if a+duration<=min(b+lifetime,stop)] for row in rounded]
        recorded=len(match(windows,500))
        if not (robust<=point<=optimistic and robust<=recorded<=optimistic):
            raise ArithmeticError("enclosure")
        precision.append([lifetime,robust,point,recorded,optimistic])
    return dict(precision_rows=['hold','robust','point','recorded','possible'],precision=precision,
                unit='millisecond',rows=list(map(len,times)),stop=stop,duration=duration,
                lifetimes=[50,100,250,500,750,1000,1250,1500,2000,5000,stop],counts_by_spacing=counts,
                inverse_at_spacing_500=['goal','hold','count_at_hold_minus_1','count_at_hold'],
                inverse=goals)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('archive')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    print(json.dumps(replay(read(args.archive,args.download)),indent=2))
