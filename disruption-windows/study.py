# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Local finite-record replays. Run from a checkout of the public collection."""
import csv
from hashlib import sha256
import io
import itertools
import json
from pathlib import Path
import sys
from zipfile import ZipFile
from envelope import solve, separation, pair_bounds

ROOT = Path(__file__).resolve().parents[1]
for project in ('relay-handoff', 'quantum-authorization', 'refresh-capacity'):
    sys.path.insert(0, str(ROOT / project / 'extension'))
from rolling import H, TABLES
from repeat import read, instance
from field import forward
from replay import profiles


def clocks(path):
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() != H:
        raise ValueError('expected original link archive')
    with ZipFile(io.BytesIO(data)) as z:
        for name, (prefix, n, sig) in TABLES.items():
            raw = z.read('charlie_data/20210930/20210930_'+prefix+
                         '_client_link_layer_request_timestamps.csv')
            if sha256(raw).hexdigest() != sig:
                raise ValueError('timestamp digest')
            jobs = [(int(x['egp_create']), int(x['egp_ok'])) for x in
                    csv.DictReader(io.StringIO(raw.decode('ascii')))]
            if len(jobs) != n or any(b < a for a, b in jobs) or any(
                    c < b for (a, b), (c, d) in zip(jobs,jobs[1:])):
                raise ValueError('expected serial requests')
            yield name, [a-jobs[0][0] for a, b in jobs], [
                c-b for (a, b), (c, d) in zip(jobs,jobs[1:])]


def points(q, offset, targets, price, empty):
    """Score interval [l,r] as offset[l] - offset[r] plus inclusive costs."""
    prefix = list(itertools.accumulate(q, initial=0))
    left = list(itertools.accumulate(
        (u-p for u,p in zip(offset,prefix)), max))
    end = [p-u for p,u in zip(prefix[1:],offset)]
    right = list(itertools.accumulate(reversed(end),max))[::-1]
    nominal = max(x+y for x,y in zip(left,end))
    if empty:
        nominal = max(0,nominal)
    single = max([nominal]+[left[i]+right[i]+price for i in targets])
    j = max(range(len(targets)),key=lambda j:left[targets[j]]+right[targets[j]])
    return ([left[i]+price for i in targets], [right[i]+price for i in targets],
            price, single), j, nominal

def compare(label, t, data, replay, top, nominal, scale, base, gaps, quotas):
    single = data[-1]
    if replay([]) != nominal or replay([top]) != single:
        raise ArithmeticError('single-event replay')
    rows = []
    short = {g:separation(t,*data,g) for g in gaps}
    for k,w in quotas:
        long = solve(t,*data,[(1,base),(k,w)])[0]
        for gap in gaps:
            if k*gap >= w:
                continue
            rules = [(1,gap),(k,w)]
            joint, path, depth = solve(t,*data,rules)
            relaxed, x, y = pair_bounds(t,*data,base,gap,k,w)
            mixed = joint if relaxed==joint else pair_bounds(
                t,*data,base,gap,k,w,continuous=True)[0]
            path = path or [top]
            if (joint > mixed or mixed > relaxed or relaxed > min(short[gap],long) or
                    replay(path) != joint or
                    any(t[i]-t[j] < h for l,h in rules for i,j in zip(path[l:],path))):
                raise ArithmeticError('joint certificate')
            rows.append(dict(gap=gap,k=k,width=w,short=short[gap],long=long,
                             separate=relaxed,mixed=mixed,joint=joint,depth=depth,
                             witness=path))
    print(label, len(t), len(rows), file=sys.stderr, flush=True)
    return dict(label=label,n=len(t),scale=scale,base=base,nominal=nominal,
                single=single,rows=rows)


def railway(folder, name, hold):
    src = read(folder,name,hold)
    _,_,_,nominal,ev = instance(*src,600,True)
    t = [x.start for x in ev]
    top = max(range(len(ev)),key=lambda i:ev[i].alone)
    if t != src[0][:len(t)] or {x.extra for x in ev}!={570*10**9}:
        raise ValueError('expected exact 600s charge on the original grid')
    data = [x.leaving for x in ev],[x.entering for x in ev],ev[0].extra,ev[top].alone
    def replay(indices):
        return forward(*src,600,indices,True,0)
    return compare(name+'-'+hold,t,data,replay,top,nominal,10**9,600,
                   [x*3600 for x in (1,2,3,4,5,6,8)],
                   [(k,h*3600) for k in (2,3,4) for h in (6,8,12,16,20,24,36)])

def controller(name, idle, delay):
    t = list(range(len(idle)))
    data,top,nominal = points([-i for i in idle],[0]*len(t),t,delay,True)
    def replay(indices):
        held = set(indices)
        wait = peak = 0
        for i,s in enumerate(idle):
            wait = max(0,wait+delay*(i in held)-s)
            peak = max(peak,wait)
        return peak
    return compare(name+'-gate-'+str(delay),t,data,replay,top,nominal,1000,1,
                   [2,3,4,5],[(2,5),(3,8),(2,10),(3,10),(4,10),(2,20),(3,20),(4,20)])


def tls(name, clock, trust, sizes, rate):
    full,resumed,declined = sizes
    targets = []
    cost = []
    for i,r in enumerate(clock):
        if i==0 or r-stamp > 1_000_000:
            stamp = r
            cost.append(full*8000)
        else:
            targets.append(i)
            cost.append(resumed*8000)
    d = (declined-resumed)*8000
    data,top,nominal = points(cost,[r*rate for r in clock],targets,d,False)
    def replay(indices):
        lose = {targets[j] for j in indices}
        work = peak = 0
        for i,r in enumerate(clock):
            work = max(work,r*rate)+cost[i]+d*(i in lose)
            peak = max(peak,work-r*rate)
        return peak
    return compare(name+'-'+trust+'-'+str(rate),[clock[j] for j in targets],
                   data,replay,top,nominal,rate*1000,0,
                   [5000,10000,15000,20000,25000,30000],
                   [(k,w*1000) for k in (2,3) for w in (40,50,60,80,100,150)])

def delft(path):
    for name,clock,idle in clocks(path):
        for delay in (250,2000,5000,10000):
            yield controller(name,idle,delay)
        for (trust,sizes), rate in zip(profiles(),(3567,5195) if name=='sweep' else (3468,5051)):
            yield tls(name,clock,trust,sizes,rate)


if __name__=='__main__':
    folder,archive = sys.argv[1:]
    cases = [railway(folder,n,h) for n in ('COW','T12') for h in ('earlier','later')]
    cases.extend(delft(archive))
    print(json.dumps(cases, separators=(',',':')).replace('},{','},\n{'))
