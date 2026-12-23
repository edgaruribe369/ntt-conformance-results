# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Second Delft request clock and explicit-state check of the ticket budget."""
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile
from bisect import bisect_left

A,D = 1_000_000,50_000
ARCHIVE = '381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba'
META = {
    'sweep': ('160444_fidelity_vs_rate',10500,'6511b40d9505fc371e700aeae0932eb1f27b2989514a2889b59347f5d4e7ed32'),
    'tomography': ('172629_full_state_tomography',4500,'6973f8d5bc3d5a44689966450767508148ec3a2562f20bfb6724b58dbe028df1'),
}


def clock(archive, name):
    prefix, n, digest = META[name]
    raw = archive.read('charlie_data/20210930/20210930_'+prefix+'_client_link_layer_request_timestamps.csv')
    if sha256(raw).hexdigest() != digest:
        raise ValueError('source file mismatch')
    rows = list(csv.DictReader(io.StringIO(raw.decode('ascii'))))
    times = [int(row['egp_create']) for row in rows]
    if len(times) != n or any(i >= j for i, j in zip(times, times[1:])):
        raise ValueError('unexpected release stream')
    return [t-times[0] for t in times]


def reference(t, size, b, c, stall=0):
    """No merged states except expired stamps. Latest feasible input by age and budget."""
    f, r, h = [8000*x + stall*c for x in size]
    infinity = (t[-1]+D+1)*c
    later = [{-1:infinity} for _ in range(b+1)]
    for j in range(len(t)-1, -1, -1):
        end = (t[j]+D)*c
        start = t[j]*c
        curr = []
        first = bisect_left(t, t[j]-A, 0, j)
        for k, old in enumerate(later):
            direct = min(end,old.get(j,old[-1]))-f
            fail = infinity
            if k:
                other = later[k-1]
                fail = min(end,other.get(j,other[-1]))-h
            bounds = {-1:direct if direct >= start else -1}
            for stamp in range(first, j):
                accept = min(end,old.get(stamp,old[-1]))-r
                new = max(direct,min(accept,fail))
                bounds[stamp] = new if new >= start else -1
            curr.append(bounds)
        later = curr
    return later[b][-1] >= 0

def run(path):
    import reserve
    from replay import profiles
    from pace import earliest_expiry
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest()!=ARCHIVE:
        raise ValueError('unexpected archive')
    result = []
    with ZipFile(io.BytesIO(raw)) as z:
        for name in META:
            t = clock(z, name)
            flags = earliest_expiry(t,A)
            for profile,size in profiles():
                full = reserve.threshold(t,A,D,size,0,flags=[1]*len(t))
                cut = next(k for k in range(101) if not reserve.feasible(t,A,D,size,k,full-1))
                if (reference(t,size,cut,full-1) or
                    (cut and not reference(t,size,cut-1,full-1))):
                    raise ArithmeticError('decline count')
                for b in range(3):
                    c = reserve.threshold(t,A,D,size,b)
                    if not reference(t,size,b,c) or reference(t,size,b,c-1):
                        raise ArithmeticError('direct rate check')
                    baseline = reserve.threshold(t,A,D,size,b,flags=flags)
                    lo,hi = c-1,baseline
                    while hi-lo>1:
                        mid = (lo+hi)//2
                        if reserve.nominal(t,A,D,size,b,mid,0):
                            hi = mid
                        else:
                            lo = mid
                    if not reserve.nominal(t,A,D,size,b,hi,0):
                        raise ArithmeticError('count bound')
                    result.append(dict(clock=name,releases=len(t),profile=profile,
                                       declines=b,minimum_fulls=sum(flags),expiry=baseline,
                                       rate_at_minimum_fulls=hi,optimal=c,
                                       always_full=full,saturation=cut))
    return dict(unit='kbit/s',age_us=A,deadline_us=D,rows=result)


if __name__=='__main__':
    print(json.dumps(run(sys.argv[1]),indent=2))
