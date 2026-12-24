"""Audit timestamp deletion on measured-rate models of key inventory.

Czech railway normalized rates are observations. Inventories and flow caps are
hypothetical. Tests use only native rate timestamps, not an interpolation of
hidden values between those timestamps.
"""
# SPDX-License-Identifier: MIT
from bisect import bisect_left
from datetime import datetime
from decimal import Decimal, ROUND_FLOOR
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate
import csv
import json
from pathlib import Path
import statistics
from argparse import ArgumentParser

HERE = Path(__file__).resolve().parent
SCALE = 1000
DEMAND = 950
CAPACITY = 1200*SCALE
SLACK = 120*SCALE
WIDTH = 64
SOURCE_HASHES = {
    'COW': '88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac',
    'T12': 'd8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8',
}


def load(route, location):
    source = (location / f'data_{route}.txt').read_bytes()
    if sha256(source).hexdigest() != SOURCE_HASHES[route]:
        raise ValueError('railway dataset hash mismatch')
    rows = [tuple(row.split()) for row in source.decode('ascii').splitlines()]
    t = [int(datetime.fromisoformat(stamp).timestamp()) for stamp, rate in rows]
    p = [int((Decimal(rate)*SCALE).to_integral_value(rounding=ROUND_FLOOR)) for
         stamp, rate in rows]
    gap = [b-a for a,b in zip(t,t[1:])]
    assert all(g>0 for g in gap)
    assert all(v>=0 for v in p)
    return gap,p


def observed_drop(values):
    peak = max_drop = 0
    for value in values:
        peak = max(peak,value)
        max_drop = max(max_drop,peak-value)
    return max_drop


def upper_drawdown(hi,lo,fall):
    newest = -1
    peak = -1
    best = 0
    # First branch indices: high[i] + fall[i] <= low[j] + fall[j].
    # Remaining branch: start at the earliest other i, since fall is monotone.
    for j in range(len(hi)):
        cut = lo[j]+fall[j]
        while newest+1<=j and hi[newest+1]+fall[newest+1]<=cut:
            newest += 1
            peak = max(peak,hi[newest])
        if newest>=0:
            best = max(best,peak-lo[j])
        if newest<j:
            best = max(best,fall[j]-fall[newest+1])
    return best


def summary(i,j,levels,ticks):
    elapsed = [t-ticks[i] for t in ticks[i:j+1]]
    a,b,s = levels[i],levels[j],elapsed[-1]
    hi = [min(CAPACITY,a+t,b+s-t) for t in elapsed]
    lo = [max(0,a-t,b-s+t) for t in elapsed]
    return max(hi),min(lo),upper_drawdown(hi,lo,elapsed)


def by_clock(ticks,count):
    """Greedy nearest equal-time grid on the native index set."""
    n = len(ticks)
    last_target = ticks[-1]
    denominator = count-1
    locations = [0]
    for k in range(1,count-1):
        low = locations[-1]+1
        high = n-count+k
        position = k*last_target
        query = (position+denominator-1)//denominator
        split = bisect_left(ticks,query,low,high+1)
        choices = (max(low,split-1),min(high,split))
        locations.append(min(choices,key=lambda i:(abs(ticks[i]*denominator-position),i)))
    return [*locations,n-1]


def report_positions(level,ticks,goal):
    n = len(level)
    @lru_cache(None)
    def edge(i,j):
        return summary(i,j,level,ticks)

    # The earlier maximum high and the count suffice to extend a path.
    prefix = [{level[0]:1}]+[{} for _ in range(n-1)]
    for j in range(1,n):
        candidates = prefix[j]
        for i in range(j):
            high,low,drop = edge(i,j)
            if drop > goal:
                continue
            for earlier,count in prefix[i].items():
                if earlier - low <= goal:
                    picked = max(earlier,high)
                    old = candidates.get(picked,n+1)
                    candidates[picked] = min(old,count+1)
        # A smaller high and weakly fewer readings dominate other prefixes.
        best = n+1
        for high in sorted(candidates):
            cost = candidates[high]
            if cost >= best:
                del candidates[high]
            else:
                best = cost

    optimum = min(prefix[-1].values())
    assert 2 <= optimum <= n

    def meets(positions):
        earliest_peak = level[0]
        for a,b in zip(positions,positions[1:]):
            high,low,draw = edge(a,b)
            if max(draw,earliest_peak-low) > goal:
                return False
            earliest_peak = max(earliest_peak,high)
        return True

    assert meets(range(n))
    baseline = next(k for k in range(2,n+1)
                    if meets([i*(n-1)//(k-1) for i in range(k)]))
    wall_clock = next(k for k in range(2,n+1) if meets(by_clock(ticks,k)))
    assert min(baseline,wall_clock)>=optimum
    return optimum,baseline,wall_clock


def study_for(route, location):
    gaps,p = load(route,location)
    values = [CAPACITY]
    for dt,r in zip(gaps,p):
        change = (min(r,2*DEMAND)-DEMAND)*dt
        values.append(min(CAPACITY,max(0,values[-1]+change)))
    rows = []
    for i in range(0,len(gaps)-WIDTH+1,WIDTH):
        j = i+WIDTH
        label = 'first' if i < len(gaps)//2 else 'second'
        native = values[i:j+1]
        drop = observed_drop(native)
        target = min(CAPACITY,drop+SLACK)
        ticks = list(accumulate((d*DEMAND for d in gaps[i:j]),initial=0))
        optimum,baseline,wall_clock = report_positions(native,ticks,target)
        rows.append(dict(route=route,half=label,start_index=i,observed_modeled_drop=drop,
                         limit=target,optimum=optimum,equally_spaced=baseline,wall_clock=wall_clock))
    return rows


def main(folder, csv_output):
    rows = [r for route in ('COW','T12') for r in study_for(route,folder)]
    stats = {}
    for route in ('COW','T12'):
        for band in ('first','second'):
            part = [x for x in rows if x['route']==route and x['half']==band]
            informative = [x for x in part if x['limit']<CAPACITY]
            stats[f'{route}-{band}'] = dict(
                blocks=len(part),informative=len(informative),
                optimum_total=sum(x['optimum'] for x in informative),
                equally_spaced_total=sum(x['equally_spaced'] for x in informative),
                optimum_median=statistics.median(x['optimum'] for x in informative),
                equal_median=statistics.median(x['equally_spaced'] for x in informative),
                clock_total=sum(x['wall_clock'] for x in informative),
                clock_median=statistics.median(x['wall_clock'] for x in informative),
                saves_over_clock=sum(x['optimum']<x['wall_clock'] for x in informative),
                saves_in_blocks=sum(x['optimum']<x['equally_spaced'] for x in informative),
            )
    print(json.dumps(stats,indent=2))
    if csv_output is not None:
        with csv_output.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('archive_directory',type=Path)
    parser.add_argument('--csv-output',type=Path)
    args=parser.parse_args()
    main(args.archive_directory,args.csv_output)
