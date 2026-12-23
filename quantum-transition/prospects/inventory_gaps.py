# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp possible drawdown at one-second resolution with isolated missing ticks."""
from argparse import ArgumentParser
from datetime import datetime
from hashlib import sha256
from itertools import product
from pathlib import Path
import json


def peak_drop(values):
    highest = result = 0
    for v in values:
        result = max(result, highest-v)
        highest = max(highest, v)
    return result


def bounds(records, capacity, max_rise, max_drop):
    """Return min and max drawdown under stated integer tick constraints."""
    if not records or min(capacity,max_rise,max_drop)<0 or any(not 0<=v<=capacity for _,v in records):
        raise ValueError('invalid inputs')
    high = records[0][1]
    worst = 0
    for (t,v),(s,w) in zip(records,records[1:]):
        dt = s-t
        if dt not in (1,2) or not -dt*max_drop<=w-v<=dt*max_rise:
            raise ValueError('requires feasible one or two tick gaps')
        if dt == 2:
            lo = max(0,v-max_drop,w-max_rise)
            hi = min(capacity,v+max_rise,w+max_drop)
            worst = max(worst,high-lo)
            high = max(high,hi)
        worst = max(worst,high-w)
        high = max(high,w)
    return peak_drop(x for _,x in records), worst


def verify():
    checks = 0
    for C in range(1,5):
        for U,D in product(range(5),repeat=2):
            by_observations = {}
            for path in product(range(C+1),repeat=5):
                if any(not -D<=b-a<=U for a,b in zip(path,path[1:])):
                    continue
                by_observations.setdefault(tuple(enumerate(path))[::2],set()).add(peak_drop(path))
            for records, expected in by_observations.items():
                if bounds(records,C,U,D)!=(min(expected),max(expected)):
                    raise ValueError('drawdown bound mismatch')
                checks+=1
    return checks


def replay(raw):
    if sha256(raw).hexdigest() != 'b3dc22551b5f2cf3fd63280bc763c9a5185159bac6bf6384c4e8d3c38748eb96':
        raise ValueError('expected Cambridge 3b_1.txt')
    records = []
    for row in raw.decode().splitlines()[1:]:
        stamp, count = row.split('\t')
        when = datetime.fromisoformat(stamp)
        if not records:
            origin = when
        records.append((int((when-origin).total_seconds()),int(count)))
    return {'data':'https://doi.org/10.17863/CAM.44524','file':'3b_1.txt',
            'readings':len(records),'span_s':records[-1][0],
            'unrecorded_integer_ticks':records[-1][0]+1-len(records),
            'unit':'global key count','assumptions':'integer second ticks, capacity and maximum rise both modeled at 1000',
            'drop_cap_to_drawdown_bounds':{d:bounds(records,1000,1000,d) for d in (1,2,5,10,100,1000)},
            'small_cases':verify()}


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True,type=Path)
    print(json.dumps(replay(parser.parse_args().input.read_bytes()),indent=2))
