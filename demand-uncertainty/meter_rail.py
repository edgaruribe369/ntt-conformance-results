# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent replay of the two-bound calculations on normalized railway rates."""
import hashlib
import json
from datetime import datetime
from decimal import Decimal
from pathlib import Path
import sys
from meter import reserve_range

SHA = {'COW': '88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac',
       'T12': 'd8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8'}


def observed(supply, path):
    total = floor = worst = 0
    for y,x,a in zip(supply,path[1:],path):
        total += x-a-y
        floor = min(floor,total)
        worst = max(worst,total-floor)
    return worst


def replay(root):
    rows = []
    for label,digest in SHA.items():
        raw = (root/f'data_{label}.txt').read_bytes()
        if hashlib.sha256(raw).hexdigest()!=digest:
            raise ValueError('wrong normalized trace')
        values = [line.split() for line in raw.decode().splitlines()]
        timestamps = [datetime.fromisoformat(t) for t,_ in values]
        rates = [int(Decimal(x)*10**9) for _,x in values]
        dt = [int((b-a).total_seconds()) for a,b in zip(timestamps,timestamps[1:])]
        if min(dt)<=0:
            raise ValueError('timestamps')
        nominal = [0]
        for t in dt:
            nominal.append(nominal[-1]+950_000_000*t)
        for hold,series in [('earlier',rates[:-1]),('later',rates[1:])]:
            supply = [x*t for x,t in zip(series,dt)]
            caps = [1_045_000_000*t for t in dt]
            baseline = observed(supply,nominal)
            for w in (8,64,256):
                known = [(t%w==0 or t==len(dt)) for t in range(len(nominal))]
                lower = [x if exact else 0 for x,exact in zip(nominal,known)]
                upper = [x if exact else nominal[-1] for x,exact in zip(nominal,known)]
                result = reserve_range(supply,caps,lower,upper)
                for key,mode in [('minimum','min_path'),('maximum','max_path')]:
                    path = result[mode]
                    if not (observed(supply,path)==result[key]
                            and all(l<=x<=u for l,x,u in zip(lower,path,upper))
                            and all(0<=b-a<=c for a,b,c in zip(path,path[1:],caps))):
                        raise ValueError('witness disagreement')
                i,j = result['critical_interval']
                rows.append(dict(channel=label,hold=hold,width=w,constant=baseline,
                    minimum=result['minimum'],maximum=result['maximum'],interval=[i,j],
                    from_utc=timestamps[i].isoformat(),to_utc=timestamps[j].isoformat()))
    return dict(units='1e-9 normalized-rate seconds',nominal_rate=0.95,peak_rate=1.045,
                demand='modeled, exact cumulative readings at block boundaries',results=rows)


if __name__ == '__main__':
    print(json.dumps(replay(Path(sys.argv[1])),indent=2))
