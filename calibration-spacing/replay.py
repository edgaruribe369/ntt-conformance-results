# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Timing recalibration under a declared speed and error budget."""
from metro import read,branches
from spacing import bridges,schedule,tolerance_for
import argparse,json


def replay(data):
    results=[]
    for label,samples in zip(['The Hague','Delft'],branches(data)):
        for stride in (1,2,4):
            t=list(samples)[::stride]
            if t[-1]!=max(samples):
                t.append(max(samples))
            y=[samples[x]*10 for x in t]
            for rate in (2,4,10):
                e=40
                record=dict(arm=label,stride=stride,n=len(t),span=t[-1]-t[0],
                            gap=max(b-a for a,b in zip(t,t[1:])),speed=rate)
                try:
                    z=bridges(t,y,e,rate)
                except ValueError as ex:
                    if str(ex)!='inconsistent observations':
                        raise
                    record.update(feasible=False)
                    results.append(record)
                    continue
                sampled=[(2*min(x,w),2*max(x,w)) for x,w in zip(y,y[1:])]
                record.update(feasible=True,minimum=max((b-a+1)//2 for a,b in z),
                              settings=[],budgets=[])
                for tau in (200,400,800,1200,1600,2400):
                    simple=schedule(sampled,tau)
                    plan=schedule(z,tau)
                    if plan is not None:
                        if (plan[0][0]!=0 or plan[-1][1]!=len(z)
                            or any(b!=c for (_,b,_),(c,_,_) in zip(plan,plan[1:]))
                            or any(x-tau>l or x+tau<h for i,j,x in plan for l,h in z[i:j])):
                            raise ArithmeticError('plan witness')
                    record['settings'].append([tau,None if simple is None else len(simple),
                                                None if plan is None else len(plan)])
                for b in (1,5,10,20,50,100):
                    tau=tolerance_for(z,b)
                    prev=schedule(z,tau-1) if tau else None
                    if len(schedule(z,tau))>b or (prev is not None and len(prev)<=b):
                        raise ArithmeticError('wrong inverse boundary')
                    record['budgets'].append([b,tau])
                results.append(record)
    return dict(speed_unit='1/20 ps per second',observation_error_ps=2,
                tolerance_unit='1/40 ps',times='seconds',settings_columns=['tolerance','raw_endpoint_count','robust_count'],
                budget_columns=['segment_budget','minimum_tolerance'],rows=results)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('archive')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    print(json.dumps(replay(read(args.archive,args.download)),indent=2))
