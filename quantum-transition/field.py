# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Field workloads from public rate and inventory totals. No key material."""
import argparse
import csv
from datetime import datetime
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen
from benchmark import workloads
from reserve import summary

BASE = 'characterisation_perturbation_baseline.csv'
HERE = Path(__file__).resolve().parent
MANIFEST = json.loads((HERE/'inputs.json').read_text())


def inputs(root, download=False):
    data = {}
    for name, spec in MANIFEST.items():
        path = root / name
        fetch = download and not path.exists()
        if fetch:
            with urlopen(spec['url'], timeout=90) as r:
                raw = r.read(4_000_000)
        else:
            raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != spec['sha256']:
            raise ValueError('source digest mismatch: ' + name)
        if fetch:
            root.mkdir(parents=True, exist_ok=True)
            with path.open('xb') as f:
                f.write(raw)
        data[name] = raw
    return data


def timed(raw, inventory=False):
    lines = raw.decode('ascii').splitlines()[int(inventory):]
    points = []
    for line in lines:
        stamp, value = line.split('\t')[:2]
        z = Decimal(value) * (1 if inventory else 10**9)
        if z < 0 or z != int(z):
            raise ValueError('unexpected value')
        points.append((datetime.fromisoformat(stamp), int(z)))
    dt = [(b[0]-a[0]).total_seconds() for a,b in zip(points,points[1:])]
    if any(s <= 0 or int(s) != s for s in dt):
        raise ValueError('invalid timestamp spacing')
    return [int(s) for s in dt], [p[1] for p in points]


def series(data):
    dt, counts = timed(data['3b_1.txt'], True)
    x = [a-b for a,b in zip(counts,counts[1:])]
    peak = drawdown = 0
    for value in counts:
        peak = max(peak, value)
        drawdown = max(drawdown, peak-value)
    if summary(x)[3] != drawdown or sum(dt) != 86400:
        raise ValueError('inventory replay mismatch')
    yield 'Cambridge', 'observed', x
    for channel in ['COW','T12']:
        gaps, rates = timed(data['data_'+channel+'.txt'])
        for pct in (95,99,100):
            yield channel, str(pct), [(pct*10**7-y)*s for y,s in zip(rates,gaps)]
    for channel in ['clavis3','clavisxgr','toshiba_production']:
        raw = data['characterisation_'+channel+'_full_sweep.csv']
        rates = [int(r['SecureKeyRate_bps']) for r in csv.DictReader(io.StringIO(raw.decode('ascii')))]
        for pct in (95,99):
            demand = sum(rates)*pct//(100*len(rates))
            yield channel, str(pct), [demand-v for v in rates]


def batches(data):
    _, lab, _ = next(workloads(data[BASE]))
    groups = {'baseline': [(i,job) for i,job in enumerate(lab)]}
    for channel, load, x in series(data):
        ordered = summary(x)[3]
        for width in (8,64,256):
            blocks = [x[i:i+width] for i in range(0,len(x),width)]
            for pct in (100,110):
                for rule, prices in [('unit',None),('vary',[(3*j+1)%7 for j in range(len(blocks))])]:
                    spec = [load, width, pct, rule]
                    job = (blocks, ordered*pct//100, prices)
                    groups.setdefault(channel,[]).append((spec,job))
    return groups


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--download',action='store_true')
    opts = p.parse_args()
    src = inputs(opts.folder,opts.download)
    print('Source rows',sum(d['rows'] for d in MANIFEST.values()))
    for channel, group in batches(src).items():
        print(channel,len(group),'jobs',max(len(j[0]) for _,j in group),'max blocks')
