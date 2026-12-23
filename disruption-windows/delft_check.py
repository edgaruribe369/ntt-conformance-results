# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent timing audit. Arguments are original Delft ZIP, offer.csv and optional study output."""
from collections import Counter
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np

ARCHIVE = '381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba'


def min_sums(idle):
    q = np.r_[0,np.cumsum(idle)]
    return np.array([min((q[i:]-q[:-i]).min(),10**12) for i in range(1,len(q))])


def gate(label,idle,batches):
    full = min_sums(idle)
    reset = np.minimum.reduce([min_sums(gaps) for gaps in batches])
    for delay in (250,2000,5000,10000):
        rows = []
        for k,w in [(2,5),(3,8),(2,10),(3,10),(4,10),(2,20),(3,20),(4,20)]:
            for g in (2,3,4,5):
                if g*k>=w:
                    continue
                # An interval of m rows spans m-1 gaps. Full windows admit k
                # events and the remainder is bounded by spacing and quota.
                y = np.arange(len(full))
                rank = (y//w)*k+np.minimum(1+(y%w)//g,k)
                peak = max(0,int((rank*delay-full).max()))
                sliced = max(0,int((rank[:len(reset)]*delay-reset).max()))
                rows.append(dict(gap=g,k=k,width=w,joint=peak,reset=sliced))
        yield dict(label=label+'-gate-'+str(delay),n=len(idle),nominal=0,
                   single=max(0,delay-min(idle)),scale=1000,rows=rows)


def tls(name,clock,trust,sizes,rate):
    full,resumed,declined = sizes
    next_expiry = -1
    groups = []
    work = 0
    offered = 0
    for u in clock:
        x = u<=next_expiry
        if not x:
            next_expiry=u+10**6
        offered+=x
        if work<=rate*u:
            groups.append([])
            work=rate*u
        groups[-1].append((u,x))
        work+=(declined if x else full)*8000
    # All-declined work dominates every other path. A time at which it clears
    # starts a new independent segment. Outside choices can always be dropped.
    intervals = {}
    for group in groups:
        for i,(left,_) in enumerate(group):
            candidates = ()
            base = 0
            for u,x in group[i:]:
                base += 8000*(resumed if x else full)
                candidates += (u,) if x else ()
                value = base - rate*(u-left)
                # Equal relative candidate timestamps give identical rule constraints.
                times = tuple(t-candidates[0] for t in candidates)
                intervals[times] = max(intervals.get(times,value),value)
    d = (declined-resumed)*8000
    nominal = max(intervals.values())
    single = max(score+bool(times)*d for times,score in intervals.items())
    rows = []
    for k in (2,3):
        for w in (40000,50000,60000,80000,100000,150000):
            for g in range(5000,30001,5000):
                if k*g>=w:
                    continue
                best = 0
                for points,cost in intervals.items():
                    chosen = []
                    for t in points:
                        if (not chosen or t-chosen[-1]>=g) and sum(t-a<w for a in chosen)<k:
                            chosen.append(t)
                    best=max(best,cost+d*len(chosen))
                rows.append(dict(gap=g,k=k,width=w,joint=best))
    return dict(label=name+'-'+trust+'-'+str(rate),n=offered,scale=rate*1000,rows=rows,
                nominal=nominal,single=single,full=len(clock)-offered,profile=sizes,
                blocks=len(groups),max_block=max(map(len,groups)))


def work(archive,costfile):
    raw = Path(archive).read_bytes()
    if sha256(raw).hexdigest()!=ARCHIVE:
        raise ValueError('archive')
    with Path(costfile).open() as f:
        sizes = Counter((r['trust'],r['mode'],int(r['up'])+int(r['down'])) for r in csv.DictReader(f))
    with ZipFile(io.BytesIO(raw)) as z:
        for name,stamp,rates in [('sweep','160444',(3567,5195)),('tomography','172629',(3468,5051))]:
            file, = [p for p in z.namelist() if stamp in p and p.endswith('client_link_layer_request_timestamps.csv')]
            rows = list(csv.DictReader(io.StringIO(z.read(file).decode('ascii'))))
            clock = [int(r['egp_create']) for r in rows]
            idle = [u-int(r['egp_ok']) for u,r in zip(clock[1:],rows)]
            if min(idle)<0 or any(int(r['egp_ok'])<int(r['egp_create']) for r in rows):
                raise ValueError('timing')
            groups = [[u for i,u in enumerate(idle) if rows[i]['run']==rows[i+1]['run']==key]
                      for key in sorted(set(r['run'] for r in rows))]
            print(name,len(clock),len(groups),np.quantile(idle,[0,.5,1]),file=sys.stderr)
            yield from gate(name,idle,groups)
            for trust,rate in zip(['direct','chain'],rates):
                profile = []
                for mode,n in [('full',11),('resumed',22),('declined',11)]:
                    size, = [q for (a,b,q),m in sizes.items() if (a,b,m)==(trust,mode,n)]
                    profile.append(size)
                yield tls(name,clock,trust,profile,rate)


def verify(repl,actual):
    for y in repl:
        x, = [rec for rec in actual if rec['label']==y['label']]
        if any(x[k]!=y[k] for k in ('n','nominal','single','scale')):
            raise AssertionError(y['label'])
        def keyed(rec):
            return {(r['gap'],r['k'],r['width']):r['joint'] for r in rec['rows']}
        if keyed(x)!=keyed(y):
            raise AssertionError(y['label'])


if __name__=='__main__':
    result=list(work(*sys.argv[1:3]))
    if len(sys.argv)>3:
        verify(result,json.loads(Path(sys.argv[3]).read_text()))
    print(json.dumps(result))
