# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reserve sizing under partial order information. Uses rates only, never keys."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen

URL = ('https://zenodo.org/records/21792844/files/'
       'characterisation_perturbation_baseline.csv?download=1')
SHA256_LF = 'f512eab1d7cac384c03cb29492061f2c40a942d8f1c7151299c07ea60a7b7b84'

def summary(seq):
    """Net deficit, maximum prefix, suffix and segment, allowing empty runs."""
    z = p = low = m = 0
    for value in seq:
        z += value
        low = min(low, z)
        p = max(p, z)
        m = max(m, z-low)
    return z, p, z-low, m

def coarse(seq):
    a = sum(max(v, 0) for v in seq)
    return sum(seq), a, a, a

def merge(left, right):
    z, p, s, m = left
    w, q, t, n = right
    return z+w, max(p,z+q), max(t,s+w), max(m,n,s+q)

def reserve(parts, exact=()):
    use = set(exact)
    total = (0,0,0,0)
    for j, part in enumerate(parts, 1):
        total = merge(total, (summary if j in use else coarse)(part))
    return total[3]

def choose(parts, budget, prices=None):
    """Lowest export cost with one-based exact-block indices. Return None if infeasible."""
    if budget < 0:
        return None
    if prices is None:
        prices = [1]*len(parts)
    if len(parts) != len(prices) or any(k < 0 for k in prices):
        raise ValueError('one nonnegative price per block required')
    costs = {0:0}
    parents = []
    for j, (part, price) in enumerate(zip(parts,prices),1):
        nxt = {}
        link = {}
        for mode, (z,p,s,m) in enumerate((coarse(part),summary(part))):
            for g,cost in costs.items():
                if max(m, g+p) > budget:
                    continue
                h = max(s, g+z)
                new = cost + mode*price
                if h not in nxt or new < nxt[h]:
                    nxt[h] = new
                    link[h] = (g,mode)
        if not nxt:
            return None
        costs = nxt
        parents.append(link)
    end = min(costs, key=costs.get)
    cost = costs[end]
    selected = []
    for j in range(len(parts),0,-1):
        end, mode = parents[j-1][end]
        if mode:
            selected.append(j)
    return cost, selected[::-1]

def read(raw):
    data = raw.replace(b'\r\n',b'\n')
    if hashlib.sha256(data).hexdigest()!=SHA256_LF:
        raise ValueError('input must match the pinned v2 baseline CSV')
    runs = {9:[],12:[],15:[]}
    for row in csv.DictReader(io.StringIO(data.decode('ascii'))):
        if row['System']!='Toshiba_LE_Research' or row['Condition']!='baseline':
            raise ValueError('unexpected series')
        runs[int(float(row['VOA_dB']))].append(int(row['SecureKeyRate_bps']))
    if any(len(v)!=105 for v in runs.values()):
        raise ValueError('expected 105 rate readings per setting')
    return runs

def replay(raw):
    out = []
    for db, rates in read(raw).items():
        units = [v//256 for v in rates]
        for percent in (90,95,99):
            demand = sum(units)*percent//(100*len(units))
            x = [demand-v for v in units]
            minimum = summary(x)[3]
            for width in (5,7,15,21,35,105):
                parts = [x[i:i+width] for i in range(0,len(x),width)]
                full = reserve(parts)
                cost, exact = choose(parts,minimum)
                if reserve(parts, exact)!=minimum:
                    raise ArithmeticError('selection does not certify the ordered threshold')
                out.append(dict(attenuation_db=db,percent=percent,width=width,
                                demand=demand,ordered=minimum,unordered=full,
                                count=cost,exact_blocks=exact,
                                count_at_110pct=choose(parts,11*minimum//10)[0]))
    return {'source':URL,'sha256_lf':SHA256_LF,'measurements':315,
            'units':'Modeled 256-bit units. One slot per file row. No measured slot times.',
            'scenarios':out}

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--csv',type=Path)
    source.add_argument('--download',action='store_true')
    options = parser.parse_args()
    if options.download:
        with urlopen(URL,timeout=45) as stream:
            body = stream.read(100000)
    else:
        body = options.csv.read_bytes()
    print(json.dumps(replay(body),indent=2))
