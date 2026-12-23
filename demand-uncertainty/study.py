# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Field analyses using rates, aggregate counters and explicit assumptions."""
import argparse
import hashlib
import json
import math
from datetime import datetime
from decimal import Decimal
from itertools import accumulate
from pathlib import Path
from urllib.request import urlopen
from statistics import median
from cambridge import reconstruct
from meter_rail import SHA
from meter import worst, reserve_range, evaluate, witness
from joint import joint


def rail(folder,label,download=False):
    path=folder/('data_'+label+'.txt')
    get=download and not path.exists()
    if get:
        u='https://zenodo.org/records/15873852/files/'+path.name+'?download=1'
        with urlopen(u,timeout=90) as response:
            raw=response.read(2_000_000)
    else:
        raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=SHA[label]:
        raise ValueError('source digest')
    if get:
        folder.mkdir(parents=True,exist_ok=True)
        with path.open('xb') as f:
            f.write(raw)
    rows=[line.split() for line in raw.decode('ascii').splitlines()]
    times=[datetime.fromisoformat(t) for t,_ in rows]
    rate=[Decimal(v)*10**9 for _,v in rows]
    delta=[(b-a).total_seconds() for a,b in zip(times,times[1:])]
    if any(x<=0 or int(x)!=x for x in delta) or any(x<0 or int(x)!=x for x in rate):
        raise ValueError('invalid data')
    return list(map(int,delta)),list(map(int,rate))


def cumul(items):
    return list(accumulate(items,initial=0))


def endpoints(n,width,offset=0):
    return [0]+list(range(offset or width,n,width))+[n]


def readings(values,ends,error=0):
    total=cumul(values)
    lower=[0]*len(total)
    upper=[total[-1]]*len(total)
    for i in ends:
        e=error if 0<i<len(values) else 0
        lower[i]=max(0,total[i]-e)
        upper[i]=min(total[-1],total[i]+e)
    return lower,upper


def grid(times,period):
    # First available reading on or after each clock boundary.
    result=[0]
    boundary=period
    for j,t in enumerate(cumul(times)):
        if t>=boundary:
            result.append(j)
            boundary=(t//period+1)*period
    if result[-1]!=len(times):
        result.append(len(times))
    return result


def rail_experiment(dt,rates):
    nominal=[950_000_000*t for t in dt]
    ceilings=[1_045_000_000*t for t in dt]
    n=len(dt)
    report={}
    for label,held in [('earlier',rates[:-1]),('later',rates[1:])]:
        supply=[v*t for v,t in zip(held,dt)]
        fixed=evaluate(supply,cumul(nominal))
        phases=[]
        for offset in range(64):
            cuts=endpoints(n,64,offset)
            lo,hi=readings(nominal,cuts)
            z,_,_=worst(supply,ceilings,lo,hi)
            if z<fixed:
                raise ArithmeticError('constant path missing')
            phases.append(z)
        clock=[]
        for period in [900,3600,10800]:
            cuts=grid(dt,period)
            lo,hi=readings(nominal,cuts)
            z,_,_=worst(supply,ceilings,lo,hi)
            clock.append([period,len(cuts)-1,z])
        exact=readings(nominal,endpoints(n,64))
        excess=worst(nominal,ceilings,*exact)[0]
        if not 0<=phases[0]-fixed<=excess:
            raise ArithmeticError('envelope')
        midpoint=(fixed+phases[0])//2
        path=witness(supply,ceilings,*exact,midpoint)
        if evaluate(supply,path)!=midpoint:
            raise ArithmeticError('missing interior value')
        report[label]=dict(fixed=fixed,phase_maxima=phases,
                           ratios=[round(x/fixed,5) for x in (min(phases),median(phases),max(phases))],
                           clock_period_blocks_maximum=clock,sharp_excess=excess,midpoint=midpoint)
    return report


def cam_experiment(dt,supply,served,width):
    n=len(dt)
    cuts=endpoints(n,width)
    true=evaluate(supply,cumul(served))
    bands=readings(served,cuts)
    intervals=[]
    # Fixed receipt times, absolute cap 1, uncertainty in interior meter readings.
    for error in [0,1,5]:
        lo,hi=readings(served,cuts,error)
        r=reserve_range(supply,[1]*n,lo,hi)
        for key,mode in [('minimum','min_path'),('maximum','max_path')]:
            path=r[mode]
            if (not r['minimum']<=true<=r['maximum'] or evaluate(supply,path)!=r[key]
                or any(y-x not in (0,1) for x,y in zip(path,path[1:]))
                or any(not l<=x<=h for x,l,h in zip(path,lo,hi))):
                raise ArithmeticError('invalid attainable range')
        intervals.append([error,r['minimum'],r['maximum']])
    # With receipt times also suppressed, use independent meter paths.
    joint_max,_,_,_=joint(([1]*n,*bands),([200]*n,*readings(supply,cuts)))
    # Rational fluid counterfactuals: exact scaling handles unequal durations.
    spans=[sum(dt[i:j]) for i,j in zip(cuts,cuts[1:])]
    scale=10*math.lcm(*spans)
    mean=[]
    cap=[]
    unbounded=[]
    failures=0
    for i,j,t in zip(cuts,cuts[1:],spans):
        jobs=sum(served[i:j])
        mean.extend((scale//t)*jobs*v for v in dt[i:j])
        cap.extend((scale//(10*t))*11*jobs*v for v in dt[i:j])
        unbounded.extend([scale*jobs]*(j-i))
        failures+=int(any(10*t*x > 11*jobs*v for x,v in zip(served[i:j],dt[i:j])))
    scaled=[scale*v for v in supply]
    scaled_bands=readings(mean,cuts)
    base=evaluate(scaled,cumul(mean))
    high=worst(scaled,cap,*scaled_bands)[0]
    extreme=worst(scaled,unbounded,*scaled_bands)[0]
    extra=worst(mean,cap,*scaled_bands)[0]
    if not base<=high<=min(base+extra,extreme):
        raise ArithmeticError('fluid bounds')
    return dict(width=width,blocks=len(spans),positive=sum(sum(served[i:j])>0 for i,j in zip(cuts,cuts[1:])),
                violating_blocks=failures,observed_drawdown=true,
                meter_error_min_max=intervals,independent_joint_max=joint_max,
                fluid_flat=round(base/scale,8),fluid_peak=round(high/scale,8),
                fluid_ratio=round(high/base,8),fluid_no_peak=round(extreme/scale,8),
                fluid_no_peak_ratio=round(extreme/base,8),supply_independent_gap=round(extra/scale,8))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    dt,supply,served,report=reconstruct(args.folder,args.download)
    result={'rail_unit':'1e-9 normalized rate-seconds',
            'rail':{name:rail_experiment(*rail(args.folder,name,args.download)) for name in ['COW','T12']},
            'cambridge_unit':'global key count under stated reconstruction assumptions',
            'cambridge':[cam_experiment(dt,supply,served,w) for w in (8,64,256)]}
    print(json.dumps(result,indent=2))
