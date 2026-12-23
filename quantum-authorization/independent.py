# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent event-time enumeration and lexicographic dynamic program.

Run with python3 -B independent.py link.zip. Only client-side timestamp pairs
from the 4TU.ResearchData archive doi:10.4121/16912522.v1 are used.
"""
from bisect import bisect_left
from hashlib import sha256
from io import BytesIO
from itertools import product
from json import dumps
from pathlib import Path
from sys import argv
from zipfile import ZipFile


def dynamic(c, L):
    # Compare ALL possible last groups for each prefix. Prefix minima for long
    # groups and range minima for short groups keep the replay practical.
    n = len(c)
    starts = [a for a, b in c]
    opt = [(0, 0)]
    old = None
    p = 0
    for j, (_, e) in enumerate(c):
        while p <= j and starts[p] < e-L:
            val = (opt[p][0]-starts[p], opt[p][1])
            old = min(val, old) if old is not None else val
            p += 1
        candidates = []
        if old is not None:
            candidates.append((old[0]+e-L, old[1]))
        if p <= j:
            candidates.append(min(opt[p:]))
        excess, checks = min(candidates)
        opt.append((excess, checks+1))
    return opt[-1]


def longest(c, L):
    count = 0
    start = None
    for a, b in c:
        if start is None or b-start > L:
            count += 1
            start = a
    return count


def events(c, mask, L):
    # Sample every half-integer policy-change time. All endpoints and L are
    # integers so these cells exactly integrate the event over continuous time.
    at = 0
    mass = groups = 0
    for j, (_, e) in enumerate(c):
        if j == len(c)-1 or mask & (1 << j):
            mass += sum((2*e-(2*t+1)) > 2*L for t in range(c[at][0], e))
            groups += 1
            at = j+1
    return mass, groups


def tiny():
    instances = choices = 0
    for n in range(1, 6):
        for lengths in product((1, 2, 3), repeat=n):
            for gaps in product((1, 2), repeat=n-1):
                c = []
                a = 0
                for duration, gap in zip(lengths, gaps+(0,)):
                    c.append((a, a+duration))
                    a += duration+gap
                alive = set(range(1 << (n-1)))
                for L in range(a, -1, -1):
                    scores = [events(c, mask, L) for mask in range(1 << (n-1))]
                    best = min(scores)
                    if dynamic(c, L) != best:
                        raise ValueError('DP', c, L)
                    alive &= {i for i, z in enumerate(scores) if z[0] == best[0]}
                    if min(scores[i] for i in alive) != best:
                        raise ValueError('simultaneous threshold', c, L)
                    if best != (sum(max(0, e-s-L) for s, e in c), longest(c, L)):
                        raise ValueError('formula', c, L)
                    instances += 1
                    choices += len(scores)
    return dict(trace_threshold_pairs=instances, partition_threshold_triples=choices)


def read(path):
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != '381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba':
        raise ValueError('expected original 4TU archive')
    with ZipFile(BytesIO(raw)) as z:
        def pairs(suffix):
            file, = [f for f in z.namelist() if f.endswith('fidelity_vs_rate_client_link_layer_'+suffix+'_timestamps.csv')]
            return [tuple(map(int, row.rsplit(b',',2)[1:])) for row in z.read(file).splitlines()[1:]]
        requests = pairs('request')
        cmds = pairs('ent_cmd')
    if len(requests) != 10500 or len(cmds) != 402553:
        raise ValueError('unexpected record count')
    for data in requests, cmds:
        if any(s >= e for s,e in data) or any(b >= c for (a,b),(c,d) in zip(data,data[1:])):
            raise ValueError('order or duration')
    # Independent assignment by lower-bound search over request OK times.
    ok = [b for _, b in requests]
    groups = [[] for _ in requests]
    for s,e in cmds:
        j = bisect_left(ok, e)
        if not requests[j][0] <= s < e <= requests[j][1]:
            raise ValueError('no request contains command')
        groups[j].append((s,e))
    if not all(c and c[-1][1] == t for c,t in zip(groups,ok)):
        raise ValueError('last outcome mismatch')
    return groups


def measured(groups, L):
    total = worst = active = 0
    for c in groups:
        value, checks = dynamic(c, L)
        if checks != longest(c, L) or value != sum(max(0,e-s-L) for s,e in c):
            raise ValueError('dynamic check', c[0], L)
        total += checks
        worst += value
        active += max(0, c[-1][1]-c[0][0]-L)
    return dict(L_us=L, minimum_checks=total, minimum_mass_us=worst, one_check_per_request_us=active)


if __name__ == '__main__':
    groups = read(argv[1])
    gaps = [c-b for g in groups for (a,b),(c,d) in zip(g,g[1:])]
    print(dumps(dict(gap_us=sorted(set(gaps)), tiny=tiny(),
                     results=[measured(groups,L) for L in (10000,20000,100000,1000000,10000000)]), indent=2))
