# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Conditional reconstruction from public aggregate inventory and traffic, no keys.

Dynes et al., Data relating to Cambridge Quantum Network, Apollo (2023),
https://doi.org/10.17863/CAM.44524 (CC BY 4.0). Source 3b_1 is inventory,
3b_2 direct OTP traffic, 3b_3 and 3b_4 two relay traffic counters. See
https://doi.org/10.1038/s41534-019-0221-4 Fig. 3b for the refill policy.
"""
import argparse
from collections import Counter
from datetime import datetime
from decimal import Decimal
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

FILES = {
    "3b_1.txt": {
        "source": "https://api.repository.cam.ac.uk/server/api/core/bitstreams/9208c14b-6391-4129-af6c-0f6a866b5495/content",
        "sha256": "b3dc22551b5f2cf3fd63280bc763c9a5185159bac6bf6384c4e8d3c38748eb96",
        "md5": "93797c47754d460743c5f08df036b888"
    },
    "3b_2.txt": {
        "source": "https://api.repository.cam.ac.uk/server/api/core/bitstreams/20555aa3-a845-47e7-a214-bf8b98cf6899/content",
        "sha256": "324adbe8d550163a19194ab92ae3288dc92ffb1ea8197303c1be553fc94bbf14",
        "md5": "2df92bd7c8dcbd0589b063dbea939811"
    },
    "3b_3.txt": {
        "source": "https://api.repository.cam.ac.uk/server/api/core/bitstreams/365505a7-6875-4e70-ae4b-31752b9af4d3/content",
        "sha256": "970071df3bebc121039a2d28fbc2638c5f573bf9b4ec9a0f5583183d4a19b6ba",
        "md5": "13627b1f4ce2e720cfbb1c4b23005311"
    },
    "3b_4.txt": {
        "source": "https://api.repository.cam.ac.uk/server/api/core/bitstreams/2b7f2eef-3e36-4f9c-b0f2-c666d8ca2a01/content",
        "sha256": "3509f15b8b7a039a12b0f6c13502287edc53d1d7e5a317422e765191a58f123a",
        "md5": "7541e9fe9c877ce85e3c4b73d9507051"
    }
}


def _checked(folder, name, download):
    meta = FILES[name]
    path = Path(folder) / name
    fetch = download and not path.exists()
    if fetch:
        with urlopen(meta['source'], timeout=120) as resp:
            raw = resp.read(4_000_000)
    else:
        raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != meta['sha256']:
        raise ValueError('input digest mismatch: ' + name)
    if fetch:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as stream:
            stream.write(raw)
    return raw


def _records(raw):
    # Ignore the original, inconsistently quoted header. Timestamps have no
    # timezone field and all comparisons use the same source clock.
    origin = datetime(2018, 3, 28, 13, 47, 20)
    points, missing = [], 0
    for line in raw.decode('ascii').splitlines()[1:]:
        stamp, value = line.split('\t')
        if value == '--':
            missing += 1
            continue
        secs = (datetime.fromisoformat(stamp)-origin).total_seconds()
        v = Decimal(value)
        if secs != int(secs) or v != int(v) or v < 0:
            raise ValueError('invalid counter record')
        if points and secs <= points[-1][0]:
            raise ValueError('unordered timestamps')
        points.append((int(secs), int(v)))
    return points, missing


def _changes(rows):
    return [(t, t-s, b-a) for (s,a),(t,b) in zip(rows,rows[1:])]


def _match(inventory, traffic):
    # Rank-ordered one-to-one event match. Startup is excluded on each series.
    if len(inventory) != len(traffic):
        raise ValueError('different numbers of replenishment and traffic events')
    return Counter(b-a for a,b in zip(inventory,sorted(traffic)))


def reconstruct(folder, download=False):
    """Return dt, supply, served, audit. Supply and served are inferred counts.

    From the first 1,000-count fill onward, condition on one 200-count credit
    per positive inventory change. Assume no other credits, spill, expiration
    or loss. A successful withdrawal is the only allowed decrease. OTP counter
    bursts check event times independently, never the size of a refill.
    """
    records, missing = _records(_checked(folder,'3b_1.txt',download))
    if missing:
        raise ValueError('missing inventory values')
    start = next(j for j,(_,v) in enumerate(records) if v>0)
    stock = records[start:]
    delta = _changes(stock)
    if stock[0][1] != 1000:
        raise ValueError('unexpected initial count')
    dt = [gap for _,gap,_ in delta]
    supply = [200 if change>0 else 0 for _,_,change in delta]
    served = [s-change for s,(_,_,change) in zip(supply,delta)]
    tick = [t for t,_,change in delta if change>0]
    if any(d not in (0,1) for d in served):
        raise ValueError('served counts incompatible with the reconstruction')
    levels = [stock[0][1]]
    for i,(s,d) in enumerate(zip(supply,served)):
        levels.append(levels[-1]+s-d)
        if levels[-1] != stock[i+1][1]:
            raise ValueError('inventory balance mismatch')
    peak = drop = 0
    for x in levels:
        peak = max(peak,x)
        drop = max(drop,peak-x)
    bursts, traces = [], []
    for j in (2,3,4):
        name = '3b_%d.txt' % j
        traffic, absent = _records(_checked(folder,name,download))
        increments = _changes(traffic)
        # Differences across two '--' records span the neighboring valid values.
        changes = [(t,x) for t,_,x in increments if x>10_000]
        if min(x for _,x in changes) <= 30_000 or max(x for _,_,x in increments if x<=10_000) >= 2_000:
            raise ValueError('unclear separation between event scales')
        if abs(changes[0][0]-stock[0][0])>5 or changes[0][1]<100_000:
            raise ValueError('unexpected traffic initialization')
        bursts.append([t for t,x in changes[1:]])
        traces.append(dict(source=name,valid_rows=len(traffic),missing_values=absent,
                           startup_s=changes[0][0],post_startup_bursts=len(changes)-1,
                           max_small_bytes=max(x for _,_,x in increments if x<=10_000),
                           min_large_bytes=min(x for _,x in changes)))
    primary = _match(tick,bursts[0]+bursts[1])
    other = _match(tick,bursts[0]+bursts[2])
    if max(map(abs,primary))>1 or max(map(abs,other))>2:
        raise ValueError('traffic timing check failed')
    report = dict(source='10.17863/CAM.44524',inventory_samples=len(records),
                  initial_fill_s=stock[0][0],initial_count=stock[0][1],end_count=stock[-1][1],
                  intervals=len(delta),seconds=sum(dt),max_drawdown=drop,
                  interval_durations_s=dict(Counter(dt)),increment_counts=dict(Counter(x for _,_,x in delta)),
                  assumed_inflows=sum(supply),served_if_assumptions_hold=sum(served),
                  matching='ascending traffic timestamp minus inventory timestamp, seconds',
                  traffic_sources=traces,direct_plus_first_relay=dict(primary),
                  direct_plus_second_relay=dict(other))
    return dt,supply,served,report


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    print(json.dumps(reconstruct(args.folder,args.download)[3],indent=2))
